#ifndef LOADPATH_MEMBER_STRAIN_HPP
#define LOADPATH_MEMBER_STRAIN_HPP

// member_strain.hpp — the equivalent nodal load vector of an initial
// (stress-free) strain imposed on a member (model.hpp MemberStrain): a uniform
// temperature change, a fit-up error, a prestrain, or an initial curvature.
//
// What this computes is the load f that, applied to the element's nodes, makes
// a free member take up exactly the imposed strain: f = k * d_free, where
// d_free is the displacement field of the unrestrained member. The structure is
// loaded with +f and member-end forces are recovered as k*d - f (solver.hpp),
// so a member that is free to expand reports zero force and a fully restrained
// one reports -EA*eps, the textbook restrained-bar answer.
//
// What it deliberately does NOT do: a strain that varies along the member (no
// shape is integrated here; split the member), an initial twist, or any
// temperature dependence of E. The temperature enters only as alpha * dT.
//
// WHY THE VECTOR IS THIS SIMPLE, AND WHY IT IS EXACT
// --------------------------------------------------
// A uniform axial strain eps: the free bar elongates by eps*L, so
//   f = EA*eps * [-1 at node i, +1 at node j] on the axial DOFs.
// A uniform initial curvature kappa (as d(theta)/dx): the free member's end
// rotations differ by kappa*L, carried by a uniform bending moment EI*kappa and
// no shear at all. A uniform moment satisfies the Timoshenko equations with
// V = 0, so the shear parameter never enters, and
//   f = EI*kappa * [-1 at theta_i, +1 at theta_j]
// for both bending planes, in the local theta sense of each plane (theta_z =
// +dv/dx; theta_y = -dw/dx, the By flip of beam_formulation_spec §2.2). Both are
// the exact clamped-clamped fixed-end forces with the sign reversed, for any
// prismatic member, Euler-Bernoulli or Timoshenko (McGuire-Gallagher-Ziemian
// §4.4 treats the axial case; the curvature case is the same argument applied
// to M = EI*kappa). test_member_strain.cpp asserts the free, the restrained and
// the propped answers against closed forms.
//
// @design 2026-10-13 — thermal and initial-strain loads (docs/TODO.md §2).

#include <cmath>
#include <stdexcept>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

// Equivalent nodal load vector, LOCAL frame, 12-DOF order of
// beam_formulation_spec §1.3, for a uniform axial strain `eps` and uniform
// initial curvatures `kappaY` (d theta_y / dx) and `kappaZ` (d theta_z / dx).
inline Vector initialStrainLocal(const ElementProps& p, double eps,
                                 double kappaY, double kappaZ) {
  if (p.L <= 0.0) throw std::runtime_error("initialStrainLocal: L must be > 0");
  Vector f(12, 0.0);
  const double N = p.E * p.A * eps;
  f[0] = -N;
  f[6] = N;
  const double My = p.E * p.Iy * kappaY;
  f[4] = -My;
  f[10] = My;
  const double Mz = p.E * p.Iz * kappaZ;
  f[5] = -Mz;
  f[11] = Mz;
  return f;
}

// The summed vector of every MemberStrain on member `id`. A temperature change
// becomes an axial strain through the member's own Material::alpha.
inline Vector memberStrainLocal(const std::vector<MemberStrain>& strains,
                                MemberId id, const ElementProps& p,
                                const Material& mat) {
  double eps = 0.0, ky = 0.0, kz = 0.0;
  for (const MemberStrain& s : strains) {
    if (s.member != id) continue;
    eps += s.eps + mat.alpha * s.dT;
    ky += s.kappaY;
    kz += s.kappaZ;
  }
  return initialStrainLocal(p, eps, ky, kz);
}

// True if any MemberStrain in `strains` targets member `id`.
inline bool hasMemberStrain(const std::vector<MemberStrain>& strains,
                            MemberId id) {
  for (const MemberStrain& s : strains)
    if (s.member == id) return true;
  return false;
}

}  // namespace loadpath

#endif  // LOADPATH_MEMBER_STRAIN_HPP
