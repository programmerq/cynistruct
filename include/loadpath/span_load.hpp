#ifndef LOADPATH_SPAN_LOAD_HPP
#define LOADPATH_SPAN_LOAD_HPP

// span_load.hpp — the element consistent nodal load vector for a load
// distributed along a member's span (model.hpp MemberLoad): uniform or linearly
// varying, over the whole member or any stretch of it.
//
// What this computes is f = INTEGRAL(N^T q dx) over the loaded stretch: the
// nodal forces that do the same work as the distributed load through the
// element's own displacement field. The structure is loaded with +f; the
// member's end forces are recovered as k*d - f (solver.hpp), which is the usual
// "fixed-end force" bookkeeping written with the opposite sign.
//
// What it deliberately does NOT do: distributed torque (no m_x field), loads
// that vary other than linearly over one stretch (pose several MemberLoads),
// and thermal or initial-strain loads, which live in member_strain.hpp.
//
// WHY THIS IS EXACT, NOT AN APPROXIMATION, FOR A PRISMATIC MEMBER
// ---------------------------------------------------------------
// The shape functions N used here are the element's OWN exact homogeneous
// solutions: for an Euler-Bernoulli member the cubic Hermite polynomials, and
// for a Timoshenko member the "interdependent interpolation" set that carries
// the shear parameter phi (Friedman & Kosmatka 1993; Reddy 1997), which reduce
// to the Hermite set at phi = 0. Both papers are paywalled and the equation
// numbers could not be determined from here; the functions below were
// re-derived as the homogeneous Timoshenko solutions and are checked by the
// closed forms in test_span_loads.cpp rather than by trusting the transcription. For an element whose
// stiffness is exact, f built from its exact homogeneous solutions equals the
// exact clamped-clamped reactions for ANY load (Tong 1969), so the
// direct-stiffness nodal answer is the exact answer at the nodes for any mesh,
// one element included, under any load this file can express.
//
// The uniform full-span case is worth writing down because the shear term
// looks like it should appear and does not. With
//   dtheta/dx = M/EI,  dv/dx = theta + V/(kGA),  dM/dx = V,  dV/dx = -q,
// clamping v and theta at both ends gives V(0) = qL/2 and M(0) = -qL^2/12,
// and every shear-flexibility term cancels because the shear force is
// antisymmetric about mid-span. Integrating the phi-dependent shape functions
// against a constant q reproduces exactly that: phi drops out. It does NOT drop
// out for a load that is unsymmetric about mid-span, which is why the general
// path below reads phi from the element (test_span_loads.cpp case K asserts a
// Timoshenko cantilever and a Timoshenko clamped-clamped member, one element,
// against closed forms derived without any shape function).
//
// The integrand is a cubic shape function times a linear intensity, a quartic,
// and three-point Gauss-Legendre is exact to degree five, so the quadrature
// below is exact arithmetic, not an approximation either.
//
// SIGN OF THE MOMENT TERMS
// ------------------------
// In the x-y plane theta_z = +dv/dx, so the end-moment entries are
// +qL^2/12 at node i and -qL^2/12 at node j. In the x-z plane the beam spec
// uses theta_y = -dw/dx (the "By sign flip" of beam_formulation_spec §2.2), so
// the two moment entries swap sign. Getting this backwards is invisible in a
// symmetric structure and obvious in an unsymmetric one, which is why
// test_span_loads.cpp runs the same beam in both principal planes.
//
// @design 2026-07-29 — distributed span loads. References: Cook et al. §4.1
// (work-equivalent loads); McGuire-Gallagher-Ziemian §4.4 and Table 4.1
// (fixed-end forces); Przemieniecki §6.
// @design 2026-10-13 — partial-span and linearly varying loads, and the
// shear-consistent shape functions. References: Z. Friedman and J. B. Kosmatka,
// "An improved two-node Timoshenko beam finite element", Computers & Structures
// 47(3) 473-481 (1993), doi:10.1016/0045-7949(93)90243-7; J. N. Reddy, "On
// locking-free shear deformable beam finite elements", Computer Methods in
// Applied Mechanics and Engineering 149 113-132 (1997),
// doi:10.1016/S0045-7825(97)00075-3; P. Tong, "Exact solution of certain
// problems by finite-element method", AIAA Journal 7(1) 178-180 (1969),
// doi:10.2514/3.5067. DOIs verified against the CrossRef API.

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

// Consistent nodal load vector for a uniform FULL-SPAN load whose components are
// already expressed in the member's LOCAL frame, in the 12-DOF local order of
// beam_formulation_spec §1.3. `L` is the member length.
inline Vector uniformSpanLoadLocal(double L, double qx, double qy, double qz) {
  if (L <= 0.0) throw std::runtime_error("uniformSpanLoadLocal: L must be > 0");
  const double L2 = L * L;
  Vector f(12, 0.0);

  // Axial: half the total to each end.
  f[0] = qx * L / 2.0;
  f[6] = qx * L / 2.0;

  // x-y plane (u_y, theta_z): theta_z = +dv/dx.
  f[1] = qy * L / 2.0;
  f[5] = qy * L2 / 12.0;
  f[7] = qy * L / 2.0;
  f[11] = -qy * L2 / 12.0;

  // x-z plane (u_z, theta_y): theta_y = -dw/dx, so the moment signs flip.
  f[2] = qz * L / 2.0;
  f[4] = -qz * L2 / 12.0;
  f[8] = qz * L / 2.0;
  f[10] = qz * L2 / 12.0;

  // A transverse load through the shear centre adds no twist, and a uniform
  // axial load adds no torque: DOFs 3 and 9 stay zero.
  return f;
}

// Consistent nodal load vector, LOCAL frame, for an intensity varying linearly
// from q1 (at x = a) to q2 (at x = b) along a member of properties `p`. All
// three components of q are local (x, y, z). The bending shape functions carry
// the element's own shear parameters, so a Timoshenko member gets its exact
// fixed-end forces and an Euler-Bernoulli one (phi = 0) the Hermite set.
inline Vector linearSpanLoadLocal(const ElementProps& p, double a, double b,
                                  const std::array<double, 3>& q1,
                                  const std::array<double, 3>& q2) {
  const double L = p.L;
  if (L <= 0.0) throw std::runtime_error("linearSpanLoadLocal: L must be > 0");
  if (!(a >= 0.0 && b > a && b <= L))
    throw std::runtime_error(
        "linearSpanLoadLocal: need 0 <= a < b <= L for the loaded stretch");

  const double py = shearPhiY(p);  // x-y plane (v, theta_z)
  const double pz = shearPhiZ(p);  // x-z plane (w, theta_y)

  // Three-point Gauss-Legendre on [a, b]: exact for the quartic integrand.
  const double g = std::sqrt(0.6);
  const double gx[3] = {-g, 0.0, g};
  const double gw[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
  const double half = 0.5 * (b - a), mid = 0.5 * (a + b);

  Vector f(12, 0.0);
  for (int k = 0; k < 3; ++k) {
    const double x = mid + half * gx[k];
    const double wgt = gw[k] * half;
    const double s = (x - a) / (b - a);  // 0 at a, 1 at b
    const double xi = x / L;
    double q[3];
    for (int c = 0; c < 3; ++c) q[c] = q1[c] + (q2[c] - q1[c]) * s;

    // Axial: linear shape functions, exact for a bar.
    f[0] += wgt * q[0] * (1.0 - xi);
    f[6] += wgt * q[0] * xi;

    // Transverse: interdependent-interpolation shape functions for one plane.
    // Returns {N_v1, N_theta1, N_v2, N_theta2} with theta = +dv/dx.
    auto shape = [&](double phi, double out[4]) {
      const double d = 1.0 + phi;
      const double x2 = xi * xi, x3 = x2 * xi;
      out[0] = (1.0 - 3.0 * x2 + 2.0 * x3 + phi * (1.0 - xi)) / d;
      out[1] = L * (xi - 2.0 * x2 + x3 + 0.5 * phi * (xi - x2)) / d;
      out[2] = (3.0 * x2 - 2.0 * x3 + phi * xi) / d;
      out[3] = L * (-x2 + x3 + 0.5 * phi * (x2 - xi)) / d;
    };
    double ny[4], nz[4];
    shape(py, ny);
    shape(pz, nz);

    // x-y plane: theta_z = +dv/dx.
    f[1] += wgt * q[1] * ny[0];
    f[5] += wgt * q[1] * ny[1];
    f[7] += wgt * q[1] * ny[2];
    f[11] += wgt * q[1] * ny[3];

    // x-z plane: theta_y = -dw/dx, so the rotation entries change sign.
    f[2] += wgt * q[2] * nz[0];
    f[4] -= wgt * q[2] * nz[1];
    f[8] += wgt * q[2] * nz[2];
    f[10] -= wgt * q[2] * nz[3];
  }
  return f;
}

// The summed consistent vector, LOCAL frame, of every MemberLoad on member `id`.
// `R` is the direction-cosine matrix from beam_element.hpp (rows are the local
// basis vectors in global coordinates, so R maps global -> local); a
// global-frame intensity is rotated by it. A uniform full-span load takes the
// closed form above, so a model that uses nothing else is unchanged to the bit.
inline Vector memberSpanLoadLocal(const std::vector<MemberLoad>& loads,
                                  MemberId id, const Mat3& R,
                                  const ElementProps& p) {
  Vector f(12, 0.0);
  double ux = 0.0, uy = 0.0, uz = 0.0;  // summed uniform full-span intensity
  bool anyUniform = false;
  auto toLocal = [&](const MemberLoad& ml, double wx, double wy, double wz) {
    if (ml.localFrame) return std::array<double, 3>{wx, wy, wz};
    const Vec3 w = {wx, wy, wz};
    return std::array<double, 3>{vdot(R[0], w), vdot(R[1], w), vdot(R[2], w)};
  };
  for (const MemberLoad& ml : loads) {
    if (ml.member != id) continue;
    const double a = ml.a;
    double b = ml.b.has_value() ? *ml.b : p.L;
    // A b given as the member length computed elsewhere can sit an ulp past L.
    if (b > p.L && b <= p.L * (1.0 + 1e-12)) b = p.L;
    const std::array<double, 3> q1 = toLocal(ml, ml.wx, ml.wy, ml.wz);
    if (a == 0.0 && b == p.L && !ml.w2.has_value()) {
      ux += q1[0];
      uy += q1[1];
      uz += q1[2];
      anyUniform = true;
      continue;
    }
    const std::array<double, 3> q2 =
        ml.w2.has_value() ? toLocal(ml, (*ml.w2)[0], (*ml.w2)[1], (*ml.w2)[2])
                          : q1;
    const Vector fk = linearSpanLoadLocal(p, a, b, q1, q2);
    for (std::size_t d = 0; d < 12; ++d) f[d] += fk[d];
  }
  if (anyUniform) {
    const Vector fu = uniformSpanLoadLocal(p.L, ux, uy, uz);
    for (std::size_t d = 0; d < 12; ++d) f[d] += fu[d];
  }
  return f;
}

// True if any MemberLoad in `loads` targets member `id`.
inline bool hasSpanLoad(const std::vector<MemberLoad>& loads, MemberId id) {
  for (const MemberLoad& ml : loads)
    if (ml.member == id) return true;
  return false;
}

}  // namespace loadpath

#endif  // LOADPATH_SPAN_LOAD_HPP
