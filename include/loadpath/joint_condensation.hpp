#ifndef LOADPATH_JOINT_CONDENSATION_HPP
#define LOADPATH_JOINT_CONDENSATION_HPP

// joint_condensation.hpp — apply 6-DOF member-end joint springs to the base
// 12x12 LOCAL element stiffness and to the element's span-load vector, by exact
// static condensation of the spring extensions.
//
// THE MODEL. A sprung member end is node -- spring -- beam. Take the spring's
// own extension D (beam DOF minus node DOF) as the extra unknown, so the beam
// sees u_beam = u_node + S*D, where S scatters D into the sprung local DOFs.
// Making the element's potential energy stationary in D and eliminating it:
//
//   K_eff = k - k[:,P] (k[P,P] + R)^-1 k[P,:]      stiffness the nodes see
//   f_eff = f - k[:,P] (k[P,P] + R)^-1 f[P]        span load the nodes see
//
// with P the sprung local DOFs and R the spring stiffness over them: diagonal
// for the six scalar rates, a dense 6x6 per end for a coupled block
// (EndSprings::block; @design 2026-10-18). Nothing below depends on R being
// diagonal; the energy argument holds for any symmetric R. This is exact
// algebra, not an approximation: the same element with a different set of
// unknowns. `f_eff` answers "what does a distributed load on a semi-rigid
// member deliver to its nodes" — the modified fixed-end forces. The unmodified
// Euler-Bernoulli vector is wrong at the element level and converges only under
// mesh refinement; it was 6.4% low at one element on CSI 1-008.
//
// FIXED-END FORCES, AGAINST THE PUBLISHED TABLE. Release the rotation at end 1
// (rate 0) and put a uniform load q on the span: f_eff comes out
// [3qL/8, 0, 5qL/8, -qL^2/8], the textbook propped-cantilever row, with no
// special case for the release anywhere in this file.
//
// WHY THE SPRING EXTENSION AND NOT THE BEAM DOF. Both choices of unknown give
// the same answer in exact arithmetic; this one behaves as the rate grows. The
// whole spring correction is a term that SHRINKS towards zero, so a very stiff
// spring costs a small relative error. Carrying the beam DOF instead puts the
// large rate on the diagonal of the matrix being inverted and recovers the stiff
// answer by cancelling two nearly equal large numbers.
//
// Measured on a cantilever, sprung at both ends, at kr/(3EI/L) = 3.2e9. The
// physical residual there is 3EI/(L*kr) = 3.15e-10 relative — a finite spring
// must deflect MORE than rigid by exactly that. The form below returns 3.15e-10
// and keeps tracking that law to 3.15e-13 at kr/(3EI/L) = 3.2e12. The beam-DOF
// form returned a deflection 1.3e-9 BELOW rigid: four times the true residual,
// with the sign of the physical effect reversed. test_joint_springs asserts the
// law across three decades of rate, which is what makes this paragraph checkable.
//
// WHY THIS REPLACED THE PER-BLOCK CLOSED FORMS. The previous version applied the
// Monforton-Wu end-fixity-factor form block by block. That form is
// Euler-Bernoulli and has no translational-spring term, so it had to REFUSE two
// combinations: a rotational spring on a shear-flexible member, and any finite
// shear-translation spring. A bonded aluminium spaceframe needs both at once —
// short deep sections and compliant bonded flanges. The condensation above
// carries whatever the base element is, Timoshenko included, and treats a
// translation spring exactly like a rotation spring, so both refusals are gone.
// The Monforton-Wu closed form survives as the ORACLE in test_joint_springs.cpp:
// the two agree to 1e-12 across a sweep of end-fixity factors.
//
// RIGID IS THE ABSENCE OF A SPRING, NEVER A BIG NUMBER (docs/joint_springs.md §1.3). A rigid DOF
// has std::nullopt and contributes no unknown at all. An all-rigid joint returns
// the input matrix and the input load vector unchanged, byte for byte. A block
// with no finite spring is likewise byte-identical: it couples to nothing in P,
// so its correction is exactly 0.0, and `k(i,j) - 0.0` is `k(i,j)`.
//
// A spring rate of exactly 0 is a FULL RELEASE (a hinge) and needs no special
// case: the extension is simply unsprung. A release that turns the member into a
// mechanism on its own (the same DOF released at both ends) makes k[P,P]
// singular and throws from the LDL^T pivot guard rather than returning garbage.
//
// @design 2026-07-21 — joint springs (docs/joint_springs.md §1).
// @design 2026-07-29 — generalised to the spring-extension condensation: shear
// springs, Timoshenko + semi-rigid together, and modified span-load vectors.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/beam_element.hpp"  // ElementProps, Matrix (via linalg)
#include "loadpath/eigensolver.hpp"   // block definiteness check
#include "loadpath/linalg.hpp"        // LDLT
#include "loadpath/model.hpp"         // Member, MemberJoint, EndSprings

namespace loadpath {

namespace detail_joint_cond {

// Map each end's springs onto local DOF indices: end1 -> 0..5, end2 -> 6..11,
// in the beam spec §1.3 order [ux uy uz tx ty tz], as a 12x12 spring matrix.
//   absent (nullopt)  -> rigid: no unknown, the node DOF IS the beam DOF
//   value > 0         -> finite spring of that rate (a diagonal entry)
//   value <= 0        -> full release: an unknown with zero spring rate
//   block             -> all six DOFs sprung, the block as written
inline void collectSprings(const MemberJoint& j, std::array<bool, 12>& sprung,
                           Matrix& rate) {
  sprung.fill(false);
  rate = Matrix(12, 12, 0.0);
  auto put = [&](std::size_t base, const EndSprings& s, const char* which) {
    const std::optional<double>* six[6] = {&s.ka,  &s.ksy, &s.ksz,
                                           &s.krx, &s.kry, &s.krz};
    if (s.block.has_value()) {
      for (std::size_t d = 0; d < 6; ++d)
        if (six[d]->has_value())
          throw std::runtime_error(std::string("joint ") + which +
                                   ": a coupled block cannot sit beside scalar rates");
      const auto& B = *s.block;
      double scale = 0.0;
      for (const auto& row : B)
        for (double v : row) {
          if (!std::isfinite(v))
            throw std::runtime_error(std::string("joint ") + which + ": block entry not finite");
          scale = std::max(scale, std::fabs(v));
        }
      Matrix Bm(6, 6, 0.0);
      for (std::size_t r = 0; r < 6; ++r)
        for (std::size_t c = 0; c < 6; ++c) {
          if (std::fabs(B[r][c] - B[c][r]) > 1e-12 * scale)
            throw std::runtime_error(std::string("joint ") + which + ": block is not symmetric");
          Bm(r, c) = B[r][c];
        }
      for (std::size_t r = 0; r < 6; ++r)
        if (B[r][r] < 0.0)
          throw std::runtime_error(std::string("joint ") + which +
                                   ": block is not positive semi-definite");
      // Units differ by DOF (N/mm against N.mm/rad), so definiteness is judged
      // on the block scaled to a unit diagonal, D^-1/2 B D^-1/2.
      Matrix Bs(6, 6, 0.0);
      for (std::size_t r = 0; r < 6; ++r)
        for (std::size_t c = 0; c < 6; ++c) {
          const double d = std::sqrt(std::max(B[r][r], 0.0) * std::max(B[c][c], 0.0));
          Bs(r, c) = d > 0.0 ? B[r][c] / d : (r == c ? 0.0 : B[r][c]);
        }
      for (double ev : jacobiEigenSymmetric(Bs).values)
        if (ev < -1e-12)
          throw std::runtime_error(std::string("joint ") + which +
                                   ": block is not positive semi-definite");
      for (std::size_t r = 0; r < 6; ++r) {
        sprung[base + r] = true;
        for (std::size_t c = 0; c < 6; ++c) rate(base + r, base + c) = Bm(r, c);
      }
      return;
    }
    for (std::size_t d = 0; d < 6; ++d) {
      if (!six[d]->has_value()) continue;
      sprung[base + d] = true;
      rate(base + d, base + d) = (**six[d] > 0.0) ? **six[d] : 0.0;
    }
  };
  put(0, j.end1, "end1");
  put(6, j.end2, "end2");
}

}  // namespace detail_joint_cond

// The element as the structure's node DOFs see it.
struct CondensedElement {
  Matrix k;    // 12x12 condensed LOCAL stiffness, node DOFs
  Matrix toBeam;  // 12x12: the beam's own end motion for a given node motion
  Vector fEq;  // 12 modified consistent nodal load, node DOFs
};

// Apply the member-end springs to the base 12x12 LOCAL stiffness `kbb` and to
// the element's LOCAL consistent span-load vector `fEqBeam` (the vector acting
// on the BEAM, i.e. span_load.hpp's output). `kbb` must be the base
// localStiffness output; the result is what the structure's node DOFs see.
inline CondensedElement condenseEndSprings(const Matrix& kbb,
                                           const ElementProps& p,
                                           const MemberJoint& j,
                                           const Vector& fEqBeam) {
  using namespace detail_joint_cond;
  (void)p;  // the condensation needs only the assembled element matrix
  if (fEqBeam.size() != 12)
    throw std::runtime_error("condenseEndSprings: load vector must be 12 long");

  // Fast path + byte-identical guarantee (spec §1.3): no springs => base element
  // and base load vector, untouched.
  if (j.allRigid()) return CondensedElement{kbb, Matrix::identity(12), fEqBeam};

  std::array<bool, 12> sprung{};
  Matrix rate;
  collectSprings(j, sprung, rate);

  std::vector<std::size_t> P;  // sprung local DOF indices
  P.reserve(12);
  for (std::size_t d = 0; d < 12; ++d)
    if (sprung[d]) P.push_back(d);
  const std::size_t m = P.size();

  // k[P,P] + R[P,P]: diagonal for scalar rates, a dense end block for a
  // coupled joint. A release contributes rate 0, leaving the beam's own
  // sub-block, which is singular only if the releases alone make the member a
  // mechanism — reported by the LDL^T pivot guard.
  Matrix Kpp(m, m, 0.0);
  for (std::size_t a = 0; a < m; ++a)
    for (std::size_t b = 0; b < m; ++b) Kpp(a, b) = kbb(P[a], P[b]) + rate(P[a], P[b]);
  LDLT fac(Kpp);

  // X = K_PP^-1 k[P,:]  (m x 12);  y = K_PP^-1 f[P].
  Matrix X(m, 12, 0.0);
  for (std::size_t col = 0; col < 12; ++col) {
    Vector rhs(m, 0.0);
    for (std::size_t c = 0; c < m; ++c) rhs[c] = kbb(P[c], col);
    const Vector x = fac.solve(rhs);
    for (std::size_t c = 0; c < m; ++c) X(c, col) = x[c];
  }
  Vector fP(m, 0.0);
  for (std::size_t c = 0; c < m; ++c) fP[c] = fEqBeam[P[c]];
  const Vector y = fac.solve(fP);

  CondensedElement out;
  out.toBeam = Matrix::identity(12);  // node motion less what the springs take up
  for (std::size_t c = 0; c < m; ++c)
    for (std::size_t b = 0; b < 12; ++b) out.toBeam(P[c], b) -= X(c, b);
  out.k = Matrix(12, 12, 0.0);
  for (std::size_t a = 0; a < 12; ++a)
    for (std::size_t b = 0; b < 12; ++b) {
      double corr = 0.0;
      for (std::size_t c = 0; c < m; ++c) corr += kbb(a, P[c]) * X(c, b);
      out.k(a, b) = kbb(a, b) - corr;
    }
  out.fEq.assign(12, 0.0);
  for (std::size_t a = 0; a < 12; ++a) {
    double corr = 0.0;
    for (std::size_t c = 0; c < m; ++c) corr += kbb(a, P[c]) * y[c];
    out.fEq[a] = fEqBeam[a] - corr;
  }
  return out;
}

// Stiffness-only overload for callers with no span load on the member.
inline Matrix condenseEndSprings(const Matrix& kbb, const ElementProps& p,
                                 const MemberJoint& j) {
  return condenseEndSprings(kbb, p, j, Vector(12, 0.0)).k;
}

}  // namespace loadpath

#endif  // LOADPATH_JOINT_CONDENSATION_HPP
