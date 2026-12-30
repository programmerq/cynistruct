#ifndef LOADPATH_PANEL_BUCKLING_HPP
#define LOADPATH_PANEL_BUCKLING_HPP

// panel_buckling.hpp — a closed-form estimate of the load that buckles each
// `panels:` sheet, so a report can say when its own stiffness is too high.
//
// Each panel is taken as a flat rectangle, simply supported on all four edges:
//
//   compression     N_cr = k pi^2 D / b^2, least over all wave patterns, both
//                   directions together; tension one way helps the other way
//   shear           k = 5.34 + 4 (b/a)^2, b the short side
//   in-plane bending k = 23.9, or 15.87 + 1.87 (b/a)^2 + 8.6 (a/b)^2 for a/b < 2/3,
//                   a along the stress
//
// and they combine as  L/Lc + (L/Lbx)^1.75 + (L/Lby)^1.75 + (L/Ls)^2 = 1, where L
// is the factor on the whole applied load and Lc.. the factor for one stress
// alone. Compression with shear is NACA TN 3781 eq. (55), p. 38. The 1.75 is a
// choice, made against the energy solution in tests/test_panel_buckling.cpp:
// over random mixes the estimate is at most 4% high with two kinds of stress,
// and 17% high with every kind at once.
//
// What this deliberately does NOT do:
//   - find how the whole structure buckles, stiffeners included; a stiffener is
//     taken to hold its edge however slender it is;
//   - credit clamped edges, which raise the load by up to 74% in compression;
//   - follow the structure past the first buckle. The sheet then sheds load on to
//     its neighbours, so their factors here are too high;
//   - estimate a laminate. The closed forms here are for one isotropic sheet, and
//     leaving out a core's shear or a skew ply would err high;
//   - allow for yield, initial waviness, curvature or a transverse load.
// Where the stress varies along its own direction, the worst end is used for the
// whole panel, which errs low.
//
// @design 2026-12-27

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "loadpath/model_io.hpp"
#include "loadpath/shell_element.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

// In-plane force per length on a rectangle a (along x) by b, compression
// positive. Bending is +bend at one edge and -bend at the other.
struct PlateLoad {
  double x = 0, y = 0;            // uniform
  double bendX = 0, bendY = 0;    // x force varying across b; y force across a
  double shear = 0;
};

// Factor on `q` at which a simply supported plate buckles; infinity if never.
inline double plateBucklingFactor(double a, double b, double D, const PlateLoad& q) {
  constexpr double pi = 3.14159265358979323846;
  constexpr double inf = std::numeric_limits<double>::infinity();
  const double A = 1 / (a * a), B = 1 / (b * b);
  double lc = inf;
  const int M = 2 + static_cast<int>(4 * std::ceil(std::max(a / b, b / a)));
  for (int m = 1; m <= M; ++m)
    for (int n = 1; n <= M; ++n) {
      const double work = q.x * m * m * A + q.y * n * n * B, s = m * m * A + n * n * B;
      if (work > 0) lc = std::min(lc, pi * pi * D * s * s / work);
    }
  auto bending = [&](double length, double width, double f) {
    const double r = length / width, k = r >= 2.0 / 3.0 ? 23.9 : 15.87 + 1.87 / (r * r) + 8.6 * r * r;
    return f == 0 ? inf : k * pi * pi * D / (width * width) / std::fabs(f);
  };
  const double lbx = bending(a, b, q.bendX), lby = bending(b, a, q.bendY);
  const double lo = std::min(a, b), hi = std::max(a, b);
  const double ls = q.shear == 0 ? inf
                                 : (5.34 + 4 * lo * lo / (hi * hi)) * pi * pi * D / (lo * lo) / std::fabs(q.shear);
  double below = 0, above = std::min({lc, lbx, lby, ls});
  if (!(above < inf)) return inf;
  for (int i = 0; i < 60; ++i) {
    const double L = 0.5 * (below + above);
    const double use = L / lc + std::pow(L / lbx, 1.75) + std::pow(L / lby, 1.75) + (L / ls) * (L / ls);
    (use > 1 ? above : below) = L;
  }
  return below;
}

struct PanelCheck {
  std::string label;
  double a = 0, b = 0;       // size used, mm
  PlateLoad load;            // N/mm
  double across = 0;         // elements across the shorter side of that size
  double factor = 0;         // on the whole applied load; below 1 it has buckled
  std::string looseEdge;     // an edge nothing holds flat, or empty
  bool estimated = true;     // false for a laminate: factor means nothing
  bool buckled() const { return estimated && factor < 1.0; }
};

namespace detail_buckling {

inline Vec3 sum(const Vec3& a, const Vec3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }

inline Vec3 vunit(const Vec3& v) {
  const double n = vnorm(v);
  return {v[0] / n, v[1] / n, v[2] / n};
}

inline Vec3 at(const Model& m, NodeId n) {
  const Node& p = m.nodes[static_cast<std::size_t>(n)];
  return {p.x, p.y, p.z};
}

using Edge = std::pair<NodeId, NodeId>;
inline Edge edge(NodeId a, NodeId b) { return {std::min(a, b), std::max(a, b)}; }

}  // namespace detail_buckling

inline std::vector<PanelCheck> checkPanels(const ModelDoc& doc, const Result& res) {
  using namespace detail_buckling;
  const Model& m = doc.model;
  // What can hold an edge flat: a beam along it, a sheet at an angle, or supports.
  std::set<Edge> beams;
  for (const Member& mem : m.members) beams.insert(edge(mem.fromNode, mem.toNode));
  std::map<Edge, std::vector<Vec3>> sheets;
  std::vector<Vec3> normals;
  for (const Shell& s : m.shells) {
    const Vec3 n = vcross(vsub(at(m, s.nodes[2]), at(m, s.nodes[0])), vsub(at(m, s.nodes[3]), at(m, s.nodes[1])));
    normals.push_back(vunit(n));
    for (std::size_t k = 0; k < 4; ++k) sheets[edge(s.nodes[k], s.nodes[(k + 1) % 4])].push_back(normals.back());
  }
  std::set<NodeId> supported;
  for (const BoundaryCondition& bc : m.bcs)
    if (bc.fixed[0] || bc.fixed[1] || bc.fixed[2]) supported.insert(bc.node);
  auto held = [&](NodeId u, NodeId v, const Vec3& n) {
    if (beams.count(edge(u, v)) || (supported.count(u) && supported.count(v))) return true;
    for (const Vec3& other : sheets[edge(u, v)])
      if (std::fabs(vdot(n, other)) < 0.94) return true;  // more than 20 degrees
    return false;
  };

  std::vector<PanelCheck> out;
  for (const Panel& p : doc.panels) {
    PanelCheck c;
    c.label = p.label;
    std::array<Vec3, 4> q{};
    for (std::size_t k = 0; k < 4; ++k) q[k] = at(m, p.corners[k]);
    const Vec3 along = sum(vsub(q[1], q[0]), vsub(q[2], q[3])), up = sum(vsub(q[3], q[0]), vsub(q[2], q[1]));
    const Vec3 ez = vunit(vcross(vsub(q[2], q[0]), vsub(q[3], q[1])));
    const Vec3 ex = vunit(along);
    const double a = 0.5 * vnorm(along), b = 0.5 * vnorm(up);
    const std::size_t first = static_cast<std::size_t>(p.first), nx = static_cast<std::size_t>(p.nx),
                      ny = static_cast<std::size_t>(p.ny);

    // Fit each force as mean + slopes, xi and eta from -1 to 1 over the panel.
    double points = 0, xx = 0, ee = 0, mean[3] = {}, sx[3] = {}, sy[3] = {};
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i) {
        const std::size_t e = first + j * nx + i;
        const ShellForce& f = res.shellForces[e];
        const double cs = vdot(ex, Vec3{f.axes[0][0], f.axes[0][1], f.axes[0][2]});
        const double sn = vdot(ex, Vec3{f.axes[1][0], f.axes[1][1], f.axes[1][2]});
        for (std::size_t gp = 0; gp < 4; ++gp) {
          const double px = detail_shell::kGauss * detail_shell::kXi[gp], py = detail_shell::kGauss * detail_shell::kEta[gp];
          const double xi = (2.0 * static_cast<double>(i) + 1 + px) / static_cast<double>(nx) - 1;
          const double eta = (2.0 * static_cast<double>(j) + 1 + py) / static_cast<double>(ny) - 1;
          const auto& N = f.at[gp].N;
          const double v[3] = {N[0] * cs * cs + N[1] * sn * sn + 2 * N[2] * cs * sn,
                               N[0] * sn * sn + N[1] * cs * cs - 2 * N[2] * cs * sn,
                               (N[1] - N[0]) * cs * sn + N[2] * (cs * cs - sn * sn)};
          points += 1, xx += xi * xi, ee += eta * eta;
          for (int k = 0; k < 3; ++k) mean[k] += v[k], sx[k] += v[k] * xi, sy[k] += v[k] * eta;
        }
      }
    for (int k = 0; k < 3; ++k) mean[k] /= points, sx[k] = std::fabs(sx[k] / xx), sy[k] = std::fabs(sy[k] / ee);

    // The bay may be smaller than the panel: take the worst one, at an edge.
    c.a = p.bay[0] > 0 ? p.bay[0] : a;
    c.b = p.bay[1] > 0 ? p.bay[1] : b;
    c.across = c.a < c.b ? p.nx * c.a / a : p.ny * c.b / b;
    const double ra = std::min(1.0, c.a / a), rb = std::min(1.0, c.b / b);
    c.load = {-mean[0] + sx[0] + sy[0] * (1 - rb), -mean[1] + sy[1] + sx[1] * (1 - ra), sy[0] * rb, sx[1] * ra,
              std::fabs(mean[2]) + sx[2] + sy[2]};
    if (m.shells[first].laminate.has_value()) {
      c.estimated = false;
      c.factor = std::numeric_limits<double>::infinity();
      out.push_back(c);
      continue;
    }
    const Material& mat = m.materials[static_cast<std::size_t>(m.shells[first].material)];
    const double t = m.shells[first].t, D = mat.E * t * t * t / (12 * (1 - mat.nu * mat.nu));
    c.factor = plateBucklingFactor(c.a, c.b, D, c.load);

    if (!(p.bay[0] > 0)) {
      auto node = [&](std::size_t i, std::size_t j) {  // grid point (i, j)
        const Shell& s = m.shells[first + std::min(j, ny - 1) * nx + std::min(i, nx - 1)];
        return s.nodes[j == ny ? (i == nx ? 2 : 3) : (i == nx ? 1 : 0)];
      };
      for (std::size_t side = 0; side < 4 && c.looseEdge.empty(); ++side) {
        const std::size_t n = side % 2 ? ny : nx;
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t far = side == 1 ? nx : ny;
          const bool ok = side % 2 ? held(node(side == 1 ? far : 0, k), node(side == 1 ? far : 0, k + 1), ez)
                                   : held(node(k, side == 2 ? far : 0), node(k + 1, side == 2 ? far : 0), ez);
          if (!ok) {
            c.looseEdge = doc.nodeLabel[static_cast<std::size_t>(p.corners[side])] + "-" +
                          doc.nodeLabel[static_cast<std::size_t>(p.corners[(side + 1) % 4])];
            break;
          }
        }
      }
    }
    out.push_back(c);
  }
  return out;
}

// What a reader must know before using the stiffness, in one or more lines.
inline std::vector<std::string> bucklingSummary(const ModelDoc& doc, const std::vector<PanelCheck>& checks) {
  std::vector<std::string> out;
  char s[240];
  std::size_t meshed = 0, buckled = 0, loose = 0, layered = 0;
  const PanelCheck* w = nullptr;
  for (const Panel& p : doc.panels) meshed += static_cast<std::size_t>(p.nx * p.ny);
  for (const PanelCheck& c : checks) {
    if (!c.estimated) {
      ++layered;
      continue;
    }
    buckled += c.buckled();
    loose += !c.looseEdge.empty();
    if (!w || c.factor < w->factor) w = &c;
  }
  if (w && buckled) {
    std::snprintf(s, sizeof s, "SHEET BUCKLED: %zu of %zu panels are past their estimated buckling load.", buckled,
                  checks.size() - layered);
    out.push_back(s);
    out.push_back("The real structure is softer than this answer: treat its stiffness as an upper bound.");
  }
  if (w && std::isfinite(w->factor)) {
    out.push_back("first panel to buckle: " + w->label);
    std::snprintf(s, sizeof s, ", at about %.3g times this load (simply supported estimate)", w->factor);
    out.back() += s;
  } else if (w) {
    out.push_back("no panel is loaded in a way that buckles it");
  }
  if (loose) {
    std::snprintf(s, sizeof s,
                  "%zu panels have an edge nothing holds flat, so they buckle earlier than estimated; give the "
                  "distance between real supports as bay_mm",
                  loose);
    out.push_back(s);
  }
  if (layered)
    out.push_back(std::to_string(layered) +
                  " laminated panels have no estimate; --buckling works out their buckling load");
  if (doc.model.shells.size() > meshed)
    out.push_back(std::to_string(doc.model.shells.size() - meshed) +
                  " sheet elements belong to no panel and were not checked for buckling");
  return out;
}

}  // namespace loadpath

#endif  // LOADPATH_PANEL_BUCKLING_HPP
