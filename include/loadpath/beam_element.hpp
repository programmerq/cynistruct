#ifndef LOADPATH_BEAM_ELEMENT_HPP
#define LOADPATH_BEAM_ELEMENT_HPP

// beam_element.hpp — the 3D 2-node Euler-Bernoulli / Timoshenko beam-column
// element: local 12x12 stiffness, the global<->local direction-cosine triad and
// 12x12 transform, the congruence to global stiffness, and member-end force
// recovery.
//
// EVERY sign and index here follows the locked formulation contract
//   docs/formulation.md
// verbatim. Section anchors below (§1-§6) refer to that document. Do not "fix" the
// math against intuition — the By sign flip (§2.2), the Gram-Schmidt triad
// (§4.2), and the T^T k T congruence (§4.4) are all deliberate and tested.
//
// @design 2026-07-20 — references: Przemieniecki §5.6-5.8 Eq.(5.34);
// McGuire-Gallagher-Ziemian §4.5-4.6 Eq.(4.34), §5.1-5.2 Eq.(5.4)-(5.7);
// Cook et al. §2.3-2.4, §2.10, §7; Logan Ch.5.

#include <array>
#include <cmath>
#include <stdexcept>

#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<std::array<double, 3>, 3>;

// ---- tiny vec3 helpers -----------------------------------------------------
inline Vec3 vsub(const Vec3& a, const Vec3& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline double vdot(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline double vnorm(const Vec3& a) { return std::sqrt(vdot(a, a)); }
inline Vec3 vscale(const Vec3& a, double s) {
  return {a[0] * s, a[1] * s, a[2] * s};
}
inline Vec3 vcross(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

// ---------------------------------------------------------------------------
// The 12-DOF local order (spec §1.3, 0-indexed):
//   [ u1x u1y u1z t1x t1y t1z  u2x u2y u2z t2x t2y t2z ]
//      0   1   2   3   4   5    6   7   8   9  10  11
// ---------------------------------------------------------------------------

// Properties needed to build one element's local stiffness. Pulled from a
// Section + Material + geometric length by the caller.
struct ElementProps {
  double E;    // MPa
  double G;    // MPa
  double L;    // mm  (member length)
  double A;    // mm^2
  double Iy;   // mm^4  (about local y; x-z bending)
  double Iz;   // mm^4  (about local z; x-y bending)
  double J;    // mm^4  (torsion)
  double Asy;  // effective shear area along local y; <=0 => no shear (EB)
  double Asz;  // effective shear area along local z; <=0 => no shear (EB)
};

// Timoshenko shear parameters (spec §3). As<=0 is the "shear off" sentinel
// => phi=0 => Euler-Bernoulli recovered exactly.
//   phi_y uses Iz and As_y (x-y plane); phi_z uses Iy and As_z (x-z plane).
// span_load.hpp reads the same two numbers, so the load vector and the
// stiffness can never disagree about which plane is shear-flexible.
inline double shearPhiY(const ElementProps& p) {
  return p.Asy > 0.0 ? 12.0 * p.E * p.Iz / (p.G * p.Asy * p.L * p.L) : 0.0;
}
inline double shearPhiZ(const ElementProps& p) {
  return p.Asz > 0.0 ? 12.0 * p.E * p.Iy / (p.G * p.Asz * p.L * p.L) : 0.0;
}

// Build the 12x12 local elastic stiffness (spec §2.1 assignment list, with the
// optional Timoshenko scaling of §3 applied only to the bending blocks).
inline Matrix localStiffness(const ElementProps& p) {
  if (p.L <= 0.0) throw std::runtime_error("localStiffness: L must be > 0");
  const double E = p.E, G = p.G, L = p.L;
  const double L2 = L * L, L3 = L2 * L;

  const double EA_L = E * p.A / L;
  const double GJ_L = G * p.J / L;

  const double phi_y = shearPhiY(p);
  const double phi_z = shearPhiZ(p);

  // x-y plane bending groups (Iz), scaled by (1+phi_y).
  const double dy = (1.0 + phi_y);
  const double Az = 12.0 * E * p.Iz / (dy * L3);
  const double Bz = 6.0 * E * p.Iz / (dy * L2);
  const double Cz = (4.0 + phi_y) * E * p.Iz / (dy * L);
  const double Dz = (2.0 - phi_y) * E * p.Iz / (dy * L);

  // x-z plane bending groups (Iy), scaled by (1+phi_z).
  const double dz = (1.0 + phi_z);
  const double Ay = 12.0 * E * p.Iy / (dz * L3);
  const double By = 6.0 * E * p.Iy / (dz * L2);
  const double Cy = (4.0 + phi_z) * E * p.Iy / (dz * L);
  const double Dy = (2.0 - phi_z) * E * p.Iy / (dz * L);

  Matrix k(12, 12, 0.0);

  // --- Axial (idx 0, 6) ---
  k(0, 0) = EA_L;   k(0, 6) = -EA_L;
  k(6, 0) = -EA_L;  k(6, 6) = EA_L;

  // --- Torsion (idx 3, 9) ---
  k(3, 3) = GJ_L;   k(3, 9) = -GJ_L;
  k(9, 3) = -GJ_L;  k(9, 9) = GJ_L;

  // --- Bending x-y plane, Iz, DOFs u_y(1,7)/theta_z(5,11) ---
  k(1, 1) = Az;   k(1, 5) = Bz;   k(1, 7) = -Az;   k(1, 11) = Bz;
  k(5, 1) = Bz;   k(5, 5) = Cz;   k(5, 7) = -Bz;   k(5, 11) = Dz;
  k(7, 1) = -Az;  k(7, 5) = -Bz;  k(7, 7) = Az;    k(7, 11) = -Bz;
  k(11, 1) = Bz;  k(11, 5) = Dz;  k(11, 7) = -Bz;  k(11, 11) = Cz;

  // --- Bending x-z plane, Iy, DOFs u_z(2,8)/theta_y(4,10) --- By sign FLIPPED.
  k(2, 2) = Ay;   k(2, 4) = -By;  k(2, 8) = -Ay;   k(2, 10) = -By;
  k(4, 2) = -By;  k(4, 4) = Cy;   k(4, 8) = By;    k(4, 10) = Dy;
  k(8, 2) = -Ay;  k(8, 4) = By;   k(8, 8) = Ay;    k(8, 10) = By;
  k(10, 2) = -By; k(10, 4) = Dy;  k(10, 8) = By;   k(10, 10) = Cy;

  return k;
}

// Build ElementProps from model structs + node coords.
inline ElementProps makeProps(const Section& s, const Material& m, double L) {
  ElementProps p;
  p.E = m.E;
  p.G = m.shearModulus();
  p.L = L;
  p.A = s.A;
  p.Iy = s.Iy;
  p.Iz = s.Iz;
  p.J = s.J;
  p.Asy = s.Asy.has_value() ? *s.Asy : 0.0;
  p.Asz = s.Asz.has_value() ? *s.Asz : 0.0;
  return p;
}

// ---------------------------------------------------------------------------
// Direction cosines R (spec §4). Rows of R are the local basis vectors in
// global coords: R maps global -> local (v_local = R v_global).
//
//   ni, nj  — global coords of node i, node j
//   refVector — optional roll/orientation reference (global coords). If unset,
//               the default up-reference +Z (with +X fallback) is used.
//   roll      — optional additional roll angle beta about the axis [rad].
// ---------------------------------------------------------------------------
inline Mat3 directionCosines(const Vec3& ni, const Vec3& nj,
                             const double* refVector = nullptr,
                             const double* roll = nullptr) {
  Vec3 dx = vsub(nj, ni);
  const double L = vnorm(dx);
  if (L <= 0.0)
    throw std::runtime_error("directionCosines: zero-length member");
  Vec3 e_x = vscale(dx, 1.0 / L);

  // Reference vector (spec §4.2 step 2). Default = global +Z.
  Vec3 v_ref = {0.0, 0.0, 1.0};
  if (refVector != nullptr) {
    v_ref = {refVector[0], refVector[1], refVector[2]};
    const double rn = vnorm(v_ref);
    if (rn <= 0.0)
      throw std::runtime_error("directionCosines: zero-length refVector");
    v_ref = vscale(v_ref, 1.0 / rn);
  }

  // Vertical-member degeneracy guard (spec §4.3): if e_x is ~parallel to v_ref,
  // switch to a fallback reference axis. eps = 1e-6.
  // @design 2026-07-20: pick the GLOBAL BASIS AXIS LEAST ALIGNED with e_x
  // (argmin over {+X,+Y,+Z} of |e_x·axis|) rather than a hardcoded +X, so the
  // fallback stays well-conditioned even when e_x itself is ~parallel to +X
  // (e.g. an X-axis member under a caller-supplied X-parallel refVector).
  // Tie-break by first index keeps the common case (vertical member, default
  // +Z ref) identical: e_x=±Z picks +X exactly as before.
  const double eps = 1e-6;
  if (std::fabs(vdot(e_x, v_ref)) > 1.0 - eps) {
    const double ax = std::fabs(e_x[0]);
    const double ay = std::fabs(e_x[1]);
    const double az = std::fabs(e_x[2]);
    if (ax <= ay && ax <= az) {
      v_ref = {1.0, 0.0, 0.0};
    } else if (ay <= az) {
      v_ref = {0.0, 1.0, 0.0};
    } else {
      v_ref = {0.0, 0.0, 1.0};
    }
  }

  // Gram-Schmidt: local-y = v_ref projected perpendicular to e_x, normalized.
  Vec3 y_tmp = vsub(v_ref, vscale(e_x, vdot(v_ref, e_x)));
  const double yn = vnorm(y_tmp);
  if (yn <= 0.0)
    throw std::runtime_error("directionCosines: degenerate triad (norm ~0)");
  Vec3 e_y = vscale(y_tmp, 1.0 / yn);
  Vec3 e_z = vcross(e_x, e_y);  // right-handed by construction

  // Optional roll beta about the beam axis (spec §4.2 step 4).
  if (roll != nullptr && *roll != 0.0) {
    const double c = std::cos(*roll), s = std::sin(*roll);
    Vec3 ey2 = {c * e_y[0] + s * e_z[0], c * e_y[1] + s * e_z[1],
                c * e_y[2] + s * e_z[2]};
    Vec3 ez2 = {-s * e_y[0] + c * e_z[0], -s * e_y[1] + c * e_z[1],
                -s * e_y[2] + c * e_z[2]};
    e_y = ey2;
    e_z = ez2;
  }

  Mat3 R;
  R[0] = e_x;
  R[1] = e_y;
  R[2] = e_z;
  return R;
}

// Expand a 3x3 R into the 12x12 block-diagonal T = diag(R,R,R,R) (spec §4.4).
inline Matrix transform12(const Mat3& R) {
  Matrix T(12, 12, 0.0);
  for (int blk = 0; blk < 4; ++blk) {
    const std::size_t o = static_cast<std::size_t>(blk) * 3;
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j) T(o + i, o + j) = R[i][j];
  }
  return T;
}

// Congruence transform to global stiffness: k_global = T^T k_local T (spec §4.4).
inline Matrix globalStiffness(const Matrix& kLocal, const Matrix& T) {
  return T.transpose() * (kLocal * T);
}

// Member-end force recovery (spec §5). Given the element's 12 GLOBAL nodal
// displacements, returns the 12 LOCAL end forces f_local = k_local T d_global,
// ordered exactly as §1.3. Interpretation: f_local are the forces the joints
// exert ON the element. Internal axial N = -f_local[0] (tension positive).
inline Vector memberEndForces(const Matrix& kLocal, const Matrix& T,
                              const Vector& dGlobal) {
  Vector dLocal = T * dGlobal;      // d_local = T d_global
  return kLocal * dLocal;           // f_local = k_local d_local
}

// Convenience wrapper: internal axial force (tension positive) from f_local.
inline double axialTension(const Vector& fLocal) { return -fLocal[0]; }

}  // namespace loadpath

#endif  // LOADPATH_BEAM_ELEMENT_HPP
