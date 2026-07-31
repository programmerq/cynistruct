#ifndef LOADPATH_SPAN_LOAD_HPP
#define LOADPATH_SPAN_LOAD_HPP

// span_load.hpp — the element consistent nodal load vector for a UNIFORM load
// distributed along a member's span (model.hpp MemberLoad).
//
// What this computes is f = INTEGRAL(N^T q dx) over the element: the nodal
// forces that do the same work as the distributed load through the element's
// own displacement field. The structure is loaded with +f; the member's end
// forces are recovered as k*d - f (solver.hpp), which is the usual
// "fixed-end force" bookkeeping written with the opposite sign.
//
// WHY THIS IS EXACT, NOT AN APPROXIMATION, FOR A PRISMATIC MEMBER
// ---------------------------------------------------------------
// For a prismatic Euler-Bernoulli or Timoshenko element under a uniform load,
// f equals the exact clamped-clamped reactions, so the direct-stiffness nodal
// answer is the exact answer at the nodes for ANY mesh — one element included.
// The Timoshenko case is the one worth writing down, because the shear term
// looks like it should appear and does not. With
//   dtheta/dx = M/EI,  dv/dx = theta + V/(kGA),  dM/dx = V,  dV/dx = -q,
// clamping v and theta at both ends gives V(0) = qL/2 and M(0) = -qL^2/12,
// and every shear-flexibility term cancels because the shear force is
// antisymmetric about mid-span. So the SAME vector below serves both element
// formulations, and no phi factor enters. (test_span_loads.cpp asserts this
// against the closed-form Timoshenko fixed-fixed and cantilever answers.)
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

#include <cmath>
#include <stdexcept>

#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

// Consistent nodal load vector for a uniform span load whose components are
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

// Total uniform intensity acting on one member, resolved into LOCAL components.
// `R` is the direction-cosine matrix from beam_element.hpp (rows are the local
// basis vectors in global coordinates, so R maps global -> local). Global-frame
// and local-frame MemberLoads on the same member superpose.
inline void resolveSpanLoad(const std::vector<MemberLoad>& loads, MemberId id,
                            const Mat3& R, double& qx, double& qy, double& qz) {
  qx = qy = qz = 0.0;
  for (const MemberLoad& ml : loads) {
    if (ml.member != id) continue;
    if (ml.localFrame) {
      qx += ml.wx;
      qy += ml.wy;
      qz += ml.wz;
    } else {
      const Vec3 w = {ml.wx, ml.wy, ml.wz};
      qx += vdot(R[0], w);
      qy += vdot(R[1], w);
      qz += vdot(R[2], w);
    }
  }
}

// True if any MemberLoad in `loads` targets member `id`.
inline bool hasSpanLoad(const std::vector<MemberLoad>& loads, MemberId id) {
  for (const MemberLoad& ml : loads)
    if (ml.member == id) return true;
  return false;
}

}  // namespace loadpath

#endif  // LOADPATH_SPAN_LOAD_HPP
