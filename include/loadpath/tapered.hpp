#ifndef LOADPATH_TAPERED_HPP
#define LOADPATH_TAPERED_HPP

// tapered.hpp — the stiffness, span-load and initial-strain vectors of a
// TAPERED member: one whose section changes from `section` at node i to
// `sectionEnd` at node j (model.hpp Member).
//
// THE SECTION ALONG THE MEMBER. A, J and the shear areas vary linearly. Iy and
// Iz follow the variation named for each: I^(1/n) linear in x, n = 1 (linear),
// 2 (parabolic) or 3 (cubic). That is the convention of the CSI Analysis
// Reference Manual's non-prismatic frame sections, where the exponent is the
// one that makes the moment of inertia come out exactly for a rectangle of
// linearly varying width (1), an I-section of linearly varying depth whose
// flanges carry the bending, I ~ d^2 (2), or a rectangle of linearly varying
// depth (3). The manual's page number could not be determined; the convention
// is described there, not reproduced here.
//
// THE METHOD. Flexibility, then equilibrium: the exact route for a member
// whose rigidity varies along it. Checked rather than cited: on a prismatic
// member it reproduces the closed-form element of beam_element.hpp, and on a
// tapered cantilever the closed-form tip deflections, in
// tests/test_tapered_members.cpp. With node i fixed, a force
// P = [N, Vy, Vz, T, My, Mz] at node j produces section resultants
//   N, Vy, Vz, T,   My(x) = My - Vz (L - x),   Mz(x) = Mz + Vy (L - x),
// and the tip flexibility is F = int B^T C B dx with
// C = diag(1/EA, 1/GAsy, 1/GAsz, 1/GJ, 1/EIy, 1/EIz). Then K_jj = F^-1, and
// with f_i = E f_j from the member's equilibrium (E below) the 12x12 is
//   [[E K E^T, E K], [K E^T, K]].
// A span load is the same: the tip displacement it causes on the cantilever,
// d_q, is cancelled by the end force R = -K d_q, and equilibrium gives node
// i. An initial strain needs no integral at all: its free tip displacement is
// geometry (eps L, kappa L, kappa L^2/2), whatever the section. The integrals
// are composite five-point Gauss-Legendre, 32 panels per stretch, with panel
// edges at the ends of every loaded stretch; on a prismatic member every
// integrand is a polynomial of degree 4 or less and the result is exact.
//
// What this deliberately does NOT do: shear deformation unless BOTH end
// sections give a shear area (otherwise Euler-Bernoulli, as for a prismatic
// member); a shear-centre or centroid offset that moves along the member (the
// axis is the straight line between the nodes); warping; or a stepped
// section, which is two members.
//
// @design 2026-10-18 — tapered members (docs/TODO.md §2), for the CSI 1-006
// class of case.

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

// The two end sections and the variation exponents of a tapered member.
struct TaperedProps {
  ElementProps i;  // section at node i (and E, G, L)
  ElementProps j;  // section at node j
  int nIy = 1;     // I^(1/n) linear: 1 linear, 2 parabolic, 3 cubic
  int nIz = 1;
};

namespace detail_taper {

// The six compliances of C at x.
inline std::array<double, 6> compliance(const TaperedProps& p, double x) {
  const double t = x / p.i.L;
  auto lin = [&](double a, double b) { return a + (b - a) * t; };
  auto pow1n = [&](double a, double b, int n) {
    const double r = lin(std::pow(a, 1.0 / n), std::pow(b, 1.0 / n));
    return std::pow(r, static_cast<double>(n));
  };
  const double E = p.i.E, G = p.i.G;
  const bool shearY = p.i.Asy > 0.0 && p.j.Asy > 0.0;
  const bool shearZ = p.i.Asz > 0.0 && p.j.Asz > 0.0;
  return {1.0 / (E * lin(p.i.A, p.j.A)),
          shearY ? 1.0 / (G * lin(p.i.Asy, p.j.Asy)) : 0.0,
          shearZ ? 1.0 / (G * lin(p.i.Asz, p.j.Asz)) : 0.0,
          1.0 / (G * lin(p.i.J, p.j.J)),
          1.0 / (E * pow1n(p.i.Iy, p.j.Iy, p.nIy)),
          1.0 / (E * pow1n(p.i.Iz, p.j.Iz, p.nIz))};
}

// B(x): tip forces [N, Vy, Vz, T, My, Mz] at node j -> section resultants at x.
inline Matrix resultantMap(double L, double x) {
  Matrix B = Matrix::identity(6);
  B(4, 2) = -(L - x);
  B(5, 1) = L - x;
  return B;
}

// Composite five-point Gauss-Legendre over [lo, hi]: calls f(x, weight).
template <typename F>
void integrate(double lo, double hi, F f, int panels = 32) {
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0.0,
                               0.5384693101056831, 0.9061798459386640};
  static const double gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                               0.4786286704993665, 0.2369268850561891};
  if (!(hi > lo)) return;
  const double h = (hi - lo) / panels;
  for (int k = 0; k < panels; ++k) {
    const double mid = lo + (k + 0.5) * h;
    for (int g = 0; g < 5; ++g) f(mid + 0.5 * h * gx[g], 0.5 * h * gw[g]);
  }
}

// E: end forces at i from end forces at j on an unloaded member, f_i = E f_j.
inline Matrix equilibrium(double L) {
  Matrix E(6, 6, 0.0);
  for (std::size_t d = 0; d < 6; ++d) E(d, d) = -1.0;
  E(4, 2) = L;   // m_iy = -(m_jy + (r x F)_y), (r x F)_y = -L Fz
  E(5, 1) = -L;  // m_iz = -(m_jz + (r x F)_z), (r x F)_z = +L Fy
  return E;
}

// K_jj = F^-1 for the cantilever fixed at i.
inline Matrix tipStiffness(const TaperedProps& p) {
  const double L = p.i.L;
  Matrix F(6, 6, 0.0);
  integrate(0.0, L, [&](double x, double w) {
    const auto c = compliance(p, x);
    const Matrix B = resultantMap(L, x);
    for (std::size_t r = 0; r < 6; ++r)
      for (std::size_t s = 0; s < 6; ++s) {
        double v = 0.0;
        for (std::size_t k = 0; k < 6; ++k) v += B(k, r) * c[k] * B(k, s);
        F(r, s) += w * v;
      }
  });
  LDLT fac(F);
  Matrix K(6, 6, 0.0);
  for (std::size_t col = 0; col < 6; ++col) {
    Vector e(6, 0.0);
    e[col] = 1.0;
    const Vector k = fac.solve(e);
    for (std::size_t r = 0; r < 6; ++r) K(r, col) = k[r];
  }
  return K;
}

// The 12-vector fixed-end forces ON the member, given the force R its j end
// takes and the load's resultant [Q; M about i].
inline Vector fixedEnd(const Matrix& E, const Vector& R, const Vector& QM) {
  const Vector fi = E * R;
  Vector fe(12, 0.0);
  for (std::size_t d = 0; d < 6; ++d) {
    fe[d] = fi[d] - QM[d];
    fe[6 + d] = R[d];
  }
  return fe;
}

}  // namespace detail_taper

// The 12x12 local stiffness of a tapered member (spec §1.3 DOF order).
inline Matrix taperedLocalStiffness(const TaperedProps& p) {
  const Matrix K = detail_taper::tipStiffness(p);
  const Matrix E = detail_taper::equilibrium(p.i.L);
  const Matrix EK = E * K;
  const Matrix EKEt = EK * E.transpose();
  const Matrix KEt = K * E.transpose();
  Matrix k(12, 12, 0.0);
  for (std::size_t r = 0; r < 6; ++r)
    for (std::size_t c = 0; c < 6; ++c) {
      k(r, c) = EKEt(r, c);
      k(r, 6 + c) = EK(r, c);
      k(6 + r, c) = KEt(r, c);
      k(6 + r, 6 + c) = K(r, c);
    }
  return k;
}

// Consistent nodal load vector, LOCAL frame, for an intensity varying linearly
// from q1 (at x = a) to q2 (at x = b); the tapered twin of span_load.hpp's
// linearSpanLoadLocal, with the same sign convention (the negative of the
// fixed-end forces on the member).
inline Vector taperedSpanLoadLocal(const TaperedProps& p, double a, double b,
                                   const std::array<double, 3>& q1,
                                   const std::array<double, 3>& q2) {
  const double L = p.i.L;
  if (!(a >= 0.0 && b > a && b <= L))
    throw std::runtime_error("taperedSpanLoadLocal: need 0 <= a < b <= L for the loaded stretch");
  auto q = [&](double xi, int c) { return q1[c] + (q2[c] - q1[c]) * (xi - a) / (b - a); };
  // Section resultants at x of the load on [max(x, a), b]: two-point Gauss is
  // exact for the linear-times-linear integrand.
  auto sq = [&](double x) {
    std::array<double, 6> s{};
    const double lo = std::max(x, a);
    if (lo >= b) return s;
    const double h = 0.5 * (b - lo), m = 0.5 * (b + lo), g = 1.0 / std::sqrt(3.0);
    for (double gp : {-g, g}) {
      const double xi = m + h * gp;
      s[0] += h * q(xi, 0);
      s[1] += h * q(xi, 1);
      s[2] += h * q(xi, 2);
      s[4] -= h * q(xi, 2) * (xi - x);
      s[5] += h * q(xi, 1) * (xi - x);
    }
    return s;
  };
  Vector dq(6, 0.0);
  const double edges[4] = {0.0, a, b, L};
  for (int seg = 0; seg < 3; ++seg)
    detail_taper::integrate(edges[seg], edges[seg + 1], [&](double x, double w) {
      const auto c = detail_taper::compliance(p, x);
      const Matrix B = detail_taper::resultantMap(L, x);
      const auto s = sq(x);
      for (std::size_t r = 0; r < 6; ++r) {
        double v = 0.0;
        for (std::size_t k = 0; k < 6; ++k) v += B(k, r) * c[k] * s[k];
        dq[r] += w * v;
      }
    });
  const Matrix K = detail_taper::tipStiffness(p);
  Vector R = K * dq;
  for (double& v : R) v = -v;
  // Load resultant: total force and moment about node i (r = (x, 0, 0)).
  const auto whole = sq(0.0);
  Vector QM(6, 0.0);
  QM[0] = whole[0];
  QM[1] = whole[1];
  QM[2] = whole[2];
  QM[4] = whole[4];  // -int qz x dx
  QM[5] = whole[5];  // +int qy x dx
  Vector fe = detail_taper::fixedEnd(detail_taper::equilibrium(L), R, QM);
  for (double& v : fe) v = -v;
  return fe;
}

// Equivalent nodal load vector, LOCAL frame, for a uniform axial strain and
// uniform initial curvatures: the tapered twin of member_strain.hpp's
// initialStrainLocal.
inline Vector taperedStrainLocal(const TaperedProps& p, double eps, double kappaY,
                                 double kappaZ) {
  const double L = p.i.L;
  // Free tip displacement of the cantilever: theta_y = -dw/dx.
  const Vector d = {eps * L, 0.5 * kappaZ * L * L, -0.5 * kappaY * L * L,
                    0.0,     kappaY * L,           kappaZ * L};
  Vector R = detail_taper::tipStiffness(p) * d;
  for (double& v : R) v = -v;
  Vector fe = detail_taper::fixedEnd(detail_taper::equilibrium(L), R, Vector(6, 0.0));
  for (double& v : fe) v = -v;
  return fe;
}

// The summed vector, LOCAL frame, of every MemberLoad on tapered member `id`;
// the twin of span_load.hpp's memberSpanLoadLocal (same frame handling).
inline Vector taperedMemberSpanLoadLocal(const std::vector<MemberLoad>& loads, MemberId id,
                                         const Mat3& R, const TaperedProps& p) {
  Vector f(12, 0.0);
  auto toLocal = [&](const MemberLoad& ml, double wx, double wy, double wz) {
    if (ml.localFrame) return std::array<double, 3>{wx, wy, wz};
    const Vec3 w = {wx, wy, wz};
    return std::array<double, 3>{vdot(R[0], w), vdot(R[1], w), vdot(R[2], w)};
  };
  for (const MemberLoad& ml : loads) {
    if (ml.member != id) continue;
    double b = ml.b.has_value() ? *ml.b : p.i.L;
    if (b > p.i.L && b <= p.i.L * (1.0 + 1e-12)) b = p.i.L;
    const std::array<double, 3> q1 = toLocal(ml, ml.wx, ml.wy, ml.wz);
    const std::array<double, 3> q2 =
        ml.w2.has_value() ? toLocal(ml, (*ml.w2)[0], (*ml.w2)[1], (*ml.w2)[2]) : q1;
    const Vector fk = taperedSpanLoadLocal(p, ml.a, b, q1, q2);
    for (std::size_t d = 0; d < 12; ++d) f[d] += fk[d];
  }
  return f;
}

// The summed vector of every MemberStrain on tapered member `id`; the twin of
// member_strain.hpp's memberStrainLocal.
inline Vector taperedMemberStrainLocal(const std::vector<MemberStrain>& strains, MemberId id,
                                       const TaperedProps& p, const Material& mat) {
  double eps = 0.0, ky = 0.0, kz = 0.0;
  for (const MemberStrain& s : strains) {
    if (s.member != id) continue;
    eps += s.eps + mat.alpha * s.dT;
    ky += s.kappaY;
    kz += s.kappaZ;
  }
  return taperedStrainLocal(p, eps, ky, kz);
}

}  // namespace loadpath

#endif  // LOADPATH_TAPERED_HPP
