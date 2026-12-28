#ifndef LOADPATH_MEMBER_STRESS_HPP
#define LOADPATH_MEMBER_STRESS_HPP

// member_stress.hpp — the peak stress in a member, from its solved end forces
// and the shape of its section (section_shape.hpp).
//
//   sigma(y, z) = N/A + My z / Iy - Mz y / Iz      axial and bending together
//   tau         = |T| * shearPerTorque             torsion
//   von Mises   = sqrt(sigma^2 + 3 tau^2)
//
// The largest sigma anywhere on the section is combined with the largest tau
// anywhere on it. In a round section both occur at the same point, so that is
// exact; in the others they do not, so it is high.
//
// Without span loads the moment is linear and the peak is at an end. With them
// the member is also sampled at 200 equal steps and at every load boundary,
// which puts the peak of a uniform load within 1 part in 10,000.
//
// What this deliberately does NOT do: buckling, of the member or its walls;
// shear from Vy and Vz; warping stress in open sections; stress concentration
// or loss of strength at welds and holes; tapered members, or sections given
// as bare numbers, for which it returns known = false. A low stress here is not
// evidence that a member is strong enough.
//
// @design 2026-12-25

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"
#include "loadpath/section_shape.hpp"

namespace loadpath {

struct PeakStress {
  bool known = false;
  double normal = 0.0;    // MPa, axial + bending, tension positive; largest |value|
  double torsion = 0.0;   // MPa, shear, >= 0
  double vonMises = 0.0;  // MPa
  double x = 0.0;         // mm from the `from` node, where it occurs
};

// Section resultants on the cut at x, seen from the `from` side: {N, My, Mz}.
// `f` is the 12-vector of local end forces the joints exert on the member.
inline std::array<double, 3> sectionForces(const Vector& f, const std::vector<MemberLoad>& loads,
                                           MemberId id, const Mat3& R, double L, double x) {
  double N = -f[0], My = -f[4] - x * f[2], Mz = -f[5] + x * f[1];
  for (const MemberLoad& ml : loads) {
    if (ml.member != id) continue;
    const double a = ml.a, b = ml.b.has_value() ? *ml.b : L, c = std::min(x, b);
    if (c <= a) continue;
    auto local = [&](double wx, double wy, double wz) {
      if (ml.localFrame) return Vec3{wx, wy, wz};
      const Vec3 w = {wx, wy, wz};
      return Vec3{vdot(R[0], w), vdot(R[1], w), vdot(R[2], w)};
    };
    const Vec3 q1 = local(ml.wx, ml.wy, ml.wz);
    const Vec3 q2 = ml.w2.has_value() ? local((*ml.w2)[0], (*ml.w2)[1], (*ml.w2)[2]) : q1;
    const double s = c - a;
    double force[3], moment[3];  // of the load on [a, c]; moment arm to x
    for (int k = 0; k < 3; ++k) {
      const double slope = (q2[k] - q1[k]) / (b - a);
      force[k] = q1[k] * s + slope * s * s / 2.0;
      const double first = q1[k] * s * s / 2.0 + slope * s * s * s / 3.0;  // about a
      moment[k] = force[k] * (x - a) - first;
    }
    N -= force[0];
    My -= moment[2];
    Mz += moment[1];
  }
  return {N, My, Mz};
}

inline PeakStress peakStress(const Model& m, const Member& mem, const Vector& f,
                             const SectionShape& shape) {
  PeakStress out;
  if (mem.sectionEnd.has_value()) return out;
  const Node& i = findNode(m, mem.fromNode);
  const Node& j = findNode(m, mem.toNode);
  const Vec3 pi = {i.x, i.y, i.z}, pj = {j.x, j.y, j.z};
  const double L = vnorm(vsub(pj, pi));
  const double* ref = mem.refVector.has_value() ? mem.refVector->data() : nullptr;
  const double* roll = mem.roll.has_value() ? &*mem.roll : nullptr;
  const Mat3 R = directionCosines(pi, pj, ref, roll);

  std::vector<double> stations = {0.0, L};
  bool spanLoad = false;
  for (const MemberLoad& ml : m.memberLoads) {
    if (ml.member != mem.id) continue;
    spanLoad = true;
    stations.push_back(ml.a);
    if (ml.b.has_value()) stations.push_back(std::min(*ml.b, L));
  }
  if (spanLoad)
    for (int k = 1; k < 200; ++k) stations.push_back(L * k / 200.0);

  out.known = true;
  out.torsion = std::fabs(f[9]) * shape.shearPerTorque;
  double worst = -1.0;
  for (const double x : stations) {
    const auto s = sectionForces(f, m.memberLoads, mem.id, R, L, x);
    const double axial = s[0] / shape.A, gy = -s[2] / shape.Iz, gz = s[1] / shape.Iy;
    const double high = axial + shape.support(gy, gz), low = axial - shape.support(-gy, -gz);
    const double sigma = std::fabs(high) >= std::fabs(low) ? high : low;
    if (std::fabs(sigma) > worst) {
      worst = std::fabs(sigma);
      out.normal = sigma;
      out.x = x;
    }
  }
  out.vonMises = std::sqrt(out.normal * out.normal + 3.0 * out.torsion * out.torsion);
  return out;
}

}  // namespace loadpath

#endif  // LOADPATH_MEMBER_STRESS_HPP
