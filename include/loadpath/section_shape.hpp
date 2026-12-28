#ifndef LOADPATH_SECTION_SHAPE_HPP
#define LOADPATH_SECTION_SHAPE_HPP

// section_shape.hpp — a cross-section's dimensions in, its stiffness properties
// and stress factors out.
//
// SHAPES (all mm). h runs along local y and b along local z. On a member that
// is not vertical, local y is the up side (beam_element.hpp directionCosines),
// so h is the height and b the width as installed.
//   round_tube  D, t            round_bar  D
//   rect_tube   h, b, t, r, r_in   r / r_in: outer / inner corner radius
//   rect_bar    h, b
//   thin_wall   points, t, closed  wall centreline as [y, z] points, constant
//               thickness; open (a channel, an angle) or one closed cell
//
// A, Iy and Iz are exact for the first four. thin_wall sums thin rectangles
// along the centreline, which is exact in area for mitred corners and good for
// walls thin against the section.
//
// TORSION. Round: exact. rect_bar: the exact series, Eqs. (2) and (4) of the
// open-access paper doi:10.1186/s10033-018-0214-9. Closed cells: the Annex A
// expressions of EN 10210-2 (hollow sections), J = p t^3 / 3 + 2 K Am with
// K = 2 Am t / p and peak shear T (t + K/t) / J, where p and Am are the length
// of and the area inside the wall centreline. Open thin walls:
// J = p t^3 / 3, peak shear T t / J.
//
// What this deliberately does NOT do:
//   - accept a section whose own axes are turned against y and z. The beam has
//     no product of inertia, so such a section is refused with the angle to
//     turn it by;
//   - shear areas. Members stay shear-rigid unless the deck gives Asy / Asz;
//   - warping, or the shear centre's offset from the centroid. An open section
//     loaded off its shear centre twists, and nothing here shows it;
//   - several cells, or flanges standing off a closed cell;
//   - local buckling of thin walls.
//
// @design 2026-12-25

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/model.hpp"
#include "loadpath/units.hpp"

namespace loadpath {

struct SectionShape {
  // The dimensions, as given.
  std::string kind;
  double D = 0.0, t = 0.0, h = 0.0, b = 0.0, r = 0.0, rIn = 0.0;
  std::vector<std::array<double, 2>> points;
  bool closed = false;

  // Filled by resolveShape().
  double A = 0.0, Iy = 0.0, Iz = 0.0, J = 0.0;
  // Outer boundary for stress recovery, about the centroid: the hull of circles
  // of radius `outlineRadius` centred on `outline`.
  std::vector<std::array<double, 2>> outline;
  double outlineRadius = 0.0;
  double shearPerTorque = 0.0;  // peak torsional shear / torque [1/mm^3]

  // Largest value over the section of gy*y + gz*z.
  double support(double gy, double gz) const {
    double best = -1e300;
    for (const auto& p : outline) best = std::max(best, gy * p[0] + gz * p[1]);
    return best + outlineRadius * std::hypot(gy, gz);
  }
};

namespace detail_shape {

[[noreturn]] inline void bad(const SectionShape& s, const std::string& why) {
  throw std::runtime_error("section shape " + s.kind + ": " + why);
}

inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

inline void rectOutline(SectionShape& s, double r) {
  const double y = s.h / 2.0 - r, z = s.b / 2.0 - r;
  s.outline = {{y, z}, {y, -z}, {-y, z}, {-y, -z}};
  s.outlineRadius = r;
}

// Filled h x b rectangle with corner radius r: {A, Iy, Iz}. Cut into a full-
// height core, two side strips and four quarter circles.
inline std::array<double, 3> roundedRect(double h, double b, double r) {
  const double pi = units::pi;
  // Quarter circle: area, centroid from its square sides, own inertia.
  const double q = pi * r * r / 4.0, c = 4.0 * r / (3.0 * pi);
  const double own = pi * std::pow(r, 4) / 16.0 - q * c * c;
  auto inertia = [&](double H, double B) {  // about the axis H is measured from
    const double H0 = H - 2.0 * r, B0 = B - 2.0 * r;
    const double d = H0 / 2.0 + c;
    return B0 * H * H * H / 12.0 + 2.0 * r * H0 * H0 * H0 / 12.0 + 4.0 * (own + q * d * d);
  };
  return {h * b - (4.0 - pi) * r * r, inertia(b, h), inertia(h, b)};
}

// p, Am, t of a closed thin wall -> J and shear per torque.
inline void closedTorsion(SectionShape& s, double p, double Am) {
  const double K = 2.0 * Am * s.t / p;
  s.J = p * s.t * s.t * s.t / 3.0 + 2.0 * K * Am;
  s.shearPerTorque = (s.t + K / s.t) / s.J;
}

inline double cross(const std::array<double, 2>& a, const std::array<double, 2>& b,
                    const std::array<double, 2>& c) {
  return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

inline void thinWall(SectionShape& s) {
  const auto& P = s.points;
  const std::size_t n = P.size();
  if (n < (s.closed ? 3u : 2u)) bad(s, "needs at least " + std::string(s.closed ? "3" : "2") + " points");
  const std::size_t nSeg = s.closed ? n : n - 1;
  auto at = [&](std::size_t i) { return P[i % n]; };
  std::vector<std::array<double, 2>> dir;  // unit vector of each segment
  std::vector<double> len;
  double p = 0.0, cy = 0.0, cz = 0.0, twiceArea = 0.0;
  for (std::size_t i = 0; i < nSeg; ++i) {
    const auto a = at(i), e = at(i + 1);
    const double l = std::hypot(e[0] - a[0], e[1] - a[1]);
    if (!positive(l)) bad(s, "has a repeated or non-finite point");
    dir.push_back({(e[0] - a[0]) / l, (e[1] - a[1]) / l});
    len.push_back(l);
    p += l;
    cy += l * (a[0] + e[0]) / 2.0;
    cz += l * (a[1] + e[1]) / 2.0;
    twiceArea += a[0] * e[1] - a[1] * e[0];
  }
  cy /= p;
  cz /= p;
  for (std::size_t i = 0; i < nSeg; ++i)  // walls that cross are not one cell
    for (std::size_t j = i + 2; j < nSeg; ++j) {
      if (s.closed && i == 0 && j == nSeg - 1) continue;
      const auto a = at(i), b = at(i + 1), c = at(j), d = at(j + 1);
      if (cross(a, b, c) * cross(a, b, d) < 0.0 && cross(c, d, a) * cross(c, d, b) < 0.0)
        bad(s, "has walls that cross");
    }

  const double t = s.t;
  s.A = p * t;
  double Iyz = 0.0;
  for (std::size_t i = 0; i < nSeg; ++i) {
    const auto a = at(i), e = at(i + 1);
    const double l = len[i], y = (a[0] + e[0]) / 2.0 - cy, z = (a[1] + e[1]) / 2.0 - cz;
    const double uy = dir[i][0], uz = dir[i][1], m = l * t;
    s.Iz += m * (y * y + (l * l * uy * uy + t * t * uz * uz) / 12.0);
    s.Iy += m * (z * z + (l * l * uz * uz + t * t * uy * uy) / 12.0);
    Iyz += m * (y * z + (l * l - t * t) * uy * uz / 12.0);
  }
  if (std::fabs(Iyz) > 1e-6 * (s.Iy + s.Iz)) {
    const double deg = 0.5 * std::atan2(2.0 * Iyz, s.Iz - s.Iy) * 180.0 / units::pi;
    bad(s, "is not aligned with its own principal axes. Turn the points by " +
               std::to_string(-deg) + " deg (from y towards z) and give each member that uses it "
               "roll_deg " + std::to_string(deg) + " more to put it back");
  }

  if (s.closed) {
    const double Am = std::fabs(twiceArea) / 2.0;
    if (!(Am > p * t / 2.0)) bad(s, "encloses less area than its own wall");
    closedTorsion(s, p, Am);
  } else {
    s.J = p * t * t * t / 3.0;
    s.shearPerTorque = t / s.J;
  }

  // Wall corners: both faces at each segment end, and the mitre where two meet.
  auto add = [&](const std::array<double, 2>& v, double oy, double oz) {
    s.outline.push_back({v[0] - cy + oy, v[1] - cz + oz});
    s.outline.push_back({v[0] - cy - oy, v[1] - cz - oz});
  };
  for (std::size_t i = 0; i < nSeg; ++i) {
    const double ny = -dir[i][1] * t / 2.0, nz = dir[i][0] * t / 2.0;
    add(at(i), ny, nz);
    add(at(i + 1), ny, nz);
    if (i + 1 == nSeg && !s.closed) continue;
    const auto& u = dir[(i + 1) % nSeg];
    const double k = 1.0 + dir[i][0] * u[0] + dir[i][1] * u[1];
    // Past a 120 degree turn a real corner is bent, not mitred to a spike.
    if (k > 0.5) add(at(i + 1), (ny - u[1] * t / 2.0) / k, (nz + u[0] * t / 2.0) / k);
  }
}

}  // namespace detail_shape

// Compute the properties of a shape from its dimensions. Throws on dimensions
// that do not describe a section.
inline SectionShape resolveShape(SectionShape s) {
  using namespace detail_shape;
  const double pi = units::pi;
  s.A = s.Iy = s.Iz = s.J = s.outlineRadius = s.shearPerTorque = 0.0;
  s.outline.clear();
  if (s.kind == "round_tube" || s.kind == "round_bar") {
    if (!positive(s.D)) bad(s, "needs D > 0");
    double d = 0.0;
    if (s.kind == "round_tube") {
      if (!positive(s.t) || !(2.0 * s.t < s.D)) bad(s, "needs 0 < t < D/2");
      d = s.D - 2.0 * s.t;
    }
    s.A = pi / 4.0 * (s.D * s.D - d * d);
    s.Iy = s.Iz = pi / 64.0 * (std::pow(s.D, 4) - std::pow(d, 4));
    s.J = 2.0 * s.Iy;
    s.outline = {{0.0, 0.0}};
    s.outlineRadius = s.D / 2.0;
    s.shearPerTorque = s.D / 2.0 / s.J;
  } else if (s.kind == "rect_tube") {
    if (!positive(s.h) || !positive(s.b)) bad(s, "needs h > 0 and b > 0");
    const double small = std::min(s.h, s.b);
    if (!positive(s.t) || !(2.0 * s.t < small)) bad(s, "needs 0 < t < half the smaller side");
    if (!(s.r >= 0.0 && 2.0 * s.r <= small)) bad(s, "needs 0 <= r <= half the smaller side");
    if (!(s.rIn >= 0.0 && 2.0 * s.rIn <= small - 2.0 * s.t))
      bad(s, "needs 0 <= r_in <= half the smaller inside dimension");
    const auto out = roundedRect(s.h, s.b, s.r);
    const auto in = roundedRect(s.h - 2.0 * s.t, s.b - 2.0 * s.t, s.rIn);
    s.A = out[0] - in[0];
    s.Iy = out[1] - in[1];
    s.Iz = out[2] - in[2];
    const double hm = s.h - s.t, bm = s.b - s.t, rc = (s.r + s.rIn) / 2.0;
    closedTorsion(s, 2.0 * (hm + bm) - 2.0 * rc * (4.0 - pi), hm * bm - rc * rc * (4.0 - pi));
    rectOutline(s, s.r);
  } else if (s.kind == "rect_bar") {
    if (!positive(s.h) || !positive(s.b)) bad(s, "needs h > 0 and b > 0");
    const auto p = roundedRect(s.h, s.b, 0.0);
    s.A = p[0];
    s.Iy = p[1];
    s.Iz = p[2];
    const double w = std::max(s.h, s.b), tt = std::min(s.h, s.b);
    double sJ = 0.0, sT = 0.0;
    for (int n = 1; n < 60; n += 2) {
      const double x = n * pi * w / (2.0 * tt);
      sJ += std::tanh(x) / std::pow(n, 5);
      if (x < 700.0) sT += 1.0 / (n * n * std::cosh(x));
    }
    s.J = w * tt * tt * tt / 3.0 * (1.0 - 192.0 * tt / (std::pow(pi, 5) * w) * sJ);
    s.shearPerTorque = tt * (1.0 - 8.0 / (pi * pi) * sT) / s.J;
    rectOutline(s, 0.0);
  } else if (s.kind == "thin_wall") {
    if (!positive(s.t)) bad(s, "needs t > 0");
    thinWall(s);
  } else {
    throw std::runtime_error("unknown section shape '" + s.kind +
                             "' (use round_tube, round_bar, rect_tube, rect_bar or thin_wall)");
  }
  return s;
}

// Put a resolved shape's properties into a solver Section.
inline void applyShape(const SectionShape& shape, Section& s) {
  s.A = shape.A;
  s.Iy = shape.Iy;
  s.Iz = shape.Iz;
  s.J = shape.J;
}

}  // namespace loadpath

#endif  // LOADPATH_SECTION_SHAPE_HPP
