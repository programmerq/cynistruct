#ifndef LOADPATH_BUCKLING_HPP
#define LOADPATH_BUCKLING_HPP

// buckling.hpp — the factors on the applied load at which the whole structure
// buckles, and the shape it buckles into: linear (eigenvalue) buckling.
//
// Solve the model once for its internal forces. Each member's axial force and
// each sheet's in-plane force then give a geometric stiffness Kg, and buckling is
// where K + f Kg first stops resisting some deflection:
//
//     K v = f G v,   G = -Kg,   f > 0
//
//   sheet   integral of slope^T N slope, for all three displacements
//   beam    the cubic beam's matrix for its axial force, both planes, and
//           the same force working through twist, P (Iy + Iz) / A
//
// A member not lying in a sheet's mesh is cut into four, so that it can bow
// between its ends. modes.hpp finds the factors and counts that none was missed.
//
// What this deliberately does NOT do:
//   - sideways buckling of a beam in bending: only axial force counts in a
//     beam. Deep open sections can fail that way first; model them as sheets;
//   - follow the structure after it buckles, or allow for yield, initial
//     crookedness or deflection before buckling. A real strut or panel is
//     never better than this and thin curved shells are much worse;
//   - cut up a tapered member, which stays one element;
//   - refine a sheet. A coarse mesh reads high, shear most: a supported square
//     plate in shear is 14% high with 8 elements across it and 3% with 16
//     (tests/test_buckling.cpp). Refine until the factor settles.
//
// Every load scales together, self-weight and prescribed movements included.
//
// @design 2026-12-27

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/model_io.hpp"
#include "loadpath/modes.hpp"
#include "loadpath/panel_buckling.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

struct BucklingMode {
  double factor = 0;   // on the applied load
  double residual = 0; // |K^-1 G v - v / f| f, in the norm of K
  Vector shape;        // global DOFs of Buckling::model, largest translation 1
};

struct Buckling : CutModel {
  std::vector<BucklingMode> modes;  // lowest factor first; empty if none exists
  std::size_t below = 0;            // factors counted below the last of `modes`
  std::size_t missed = 0;           // how many of those `modes` lacks
  bool converged = false;           // every residual below the tolerance
  bool trustworthy() const { return converged && missed == 0; }
};

// Geometric stiffness of a uniform beam whose axial tension runs from P1 to P2,
// local DOFs: the integral of P slope slope for the cubic beam's two deflections
// and for twist. Three Gauss points make it exact.
inline Matrix beamGeometricStiffness(double P1, double P2, double L, double polarRadiusSq) {
  Matrix k(12, 12, 0.0);
  const double r = std::sqrt(0.6), at[3] = {-r, 0, r}, weight[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
  for (int g = 0; g < 3; ++g) {
    const double x = 0.5 * (1 + at[g]), w = 0.5 * L * weight[g] * (P1 + (P2 - P1) * x);
    const double d = 6 * (x * x - x) / L, a = 1 - 4 * x + 3 * x * x, b = 3 * x * x - 2 * x;
    const Vector v = {0, d, 0, 0, 0, a, 0, -d, 0, 0, 0, b};   // slope of local y
    const Vector z = {0, 0, d, 0, -a, 0, 0, 0, -d, 0, -b, 0};  // slope of local z
    const Vector t = {0, 0, 0, -1 / L, 0, 0, 0, 0, 0, 1 / L, 0, 0};
    for (std::size_t i = 0; i < 12; ++i)
      for (std::size_t j = 0; j < 12; ++j)
        k(i, j) += w * (v[i] * v[j] + z[i] * z[j] + polarRadiusSq * t[i] * t[j]);
  }
  return k;
}

// Geometric stiffness of a sheet element from its in-plane forces, in the
// mean-plane DOFs of shell_element.hpp.
inline Matrix shellGeometricStiffness(const ShellGeometry& g, const std::array<ShellResultants, 4>& at) {
  using namespace detail_shell;
  Matrix k(kDof, kDof, 0.0);
  for (std::size_t gp = 0; gp < 4; ++gp) {
    const Shape s = shapeAt(g, kGauss * kXi[gp], kGauss * kEta[gp]);
    const auto& N = at[gp].N;
    for (std::size_t i = 0; i < 4; ++i)
      for (std::size_t j = 0; j < 4; ++j) {
        const double v = s.detJ * (s.dx[i] * (N[0] * s.dx[j] + N[2] * s.dy[j]) +
                                   s.dy[i] * (N[2] * s.dx[j] + N[1] * s.dy[j]));
        for (std::size_t c = 0; c < 3; ++c) k(6 * i + c, 6 * j + c) += v;
      }
  }
  return k;
}

namespace detail_buckling {

// In-plane or axial force smaller than this is rounding, and buckles nothing: a
// billionth of the largest force of any kind in any element, moments counted as
// the force they need across the sheet's thickness or along the member. Without
// it a floor that only bends "buckles" at 1e17 times its load.
inline double noForce(const Model& m, const Result& r, const std::vector<ShellCache>& shells) {
  double top = 0;
  for (const MemberForce& f : r.memberForces) {
    const Node &a = findNode(m, f.ni), &b = findNode(m, f.nj);
    const double L = vnorm({b.x - a.x, b.y - a.y, b.z - a.z});
    for (std::size_t i = 0; i < 12; ++i) top = std::max(top, std::fabs(f.fLocal[i]) / (i % 6 < 3 ? 1 : L));
  }
  for (std::size_t i = 0; i < shells.size(); ++i) {
    const double side = std::sqrt(shells[i].geometry.area), t = m.shells[i].t;
    for (const ShellResultants& p : r.shellForces[i].at)
      for (std::size_t k = 0; k < 3; ++k)
        top = std::max({top, std::fabs(p.N[k]) * side, std::fabs(p.M[k]) / t * side});
  }
  return 1e-9 * top;
}

}  // namespace detail_buckling

// The lowest `count` buckling factors of `m` under its own loads. `r` is
// solve(m). Throws where solve() would.
inline Buckling buckle(const Model& m, const Result& r, std::size_t count = 3, int pieces = 4) {
  using namespace detail_buckling;
  Buckling out;
  static_cast<CutModel&>(out) = cutMembers(m, pieces);
  const Model& c = out.model;
  const DofMap dm(c);
  const std::vector<ElementCache> cache = buildElements(c);
  std::vector<ShellCache> shells = buildShells(c, dm);

  const double none = noForce(m, r, shells);
  // Kg element by element, in the same DOFs as the stiffness.
  std::vector<Matrix> g;
  for (std::size_t i = 0; i < cache.size(); ++i) {
    const Member& mem = c.members[i];
    const Node &a = findNode(c, mem.fromNode), &b = findNode(c, mem.toNode);
    const Section& s = findSection(c, mem.section);
    const double L = vnorm({b.x - a.x, b.y - a.y, b.z - a.z});
    const Vector& f = r.memberForces[static_cast<std::size_t>(out.parent[i])].fLocal;
    const bool idle = std::max(std::fabs(f[0]), std::fabs(f[6])) <= none;
    auto tension = [&](double at) { return idle ? 0.0 : -f[0] * (1 - at) + f[6] * at; };
    const Matrix local = beamGeometricStiffness(tension(out.span[i][0]), tension(out.span[i][1]), L, (s.Iy + s.Iz) / s.A);
    g.push_back(globalStiffness(local, cache[i].toBeam * cache[i].T));
  }
  for (std::size_t i = 0; i < shells.size(); ++i) {
    std::array<ShellResultants, 4> at = r.shellForces[i].at;
    double most = 0;
    for (const ShellResultants& p : at)
      for (double n : p.N) most = std::max(most, std::fabs(n) * std::sqrt(shells[i].geometry.area));
    if (most <= none)
      for (ShellResultants& p : at) p.N = {};
    g.push_back(globalStiffness(shellGeometricStiffness(shells[i].geometry, at), shells[i].T));
  }
  const System sys = buildSystem(c, dm, cache, shells);
  for (std::size_t e = 0; e < g.size(); ++e) sys.toFrame(g[e], sys.maps[e]);

  for (Matrix& k : g)  // G = -Kg
    for (std::size_t i = 0; i < k.rows(); ++i)
      for (std::size_t j = 0; j < k.cols(); ++j) k(i, j) = -k(i, j);
  EigenModes found = lowestModes(sys, g, count);
  for (EigenMode& e : found.modes) out.modes.push_back({e.value, e.residual, std::move(e.shape)});
  out.below = found.below;
  out.missed = found.missed;
  out.converged = found.converged;
  return out;
}

// Where a mode moves most: a node, or the member that bows.
// Panels too coarsely meshed to show the buckle their own estimate
// (panel_buckling.hpp) puts below the first factor found. With one of these the
// factors can be many times too high.
inline std::vector<std::string> coarsePanels(const ModelDoc& doc, const Result& r, const Buckling& b) {
  constexpr double kAcross = 8;  // 14% high in shear, 2% in compression
  std::vector<std::string> out;
  for (const PanelCheck& c : checkPanels(doc, r))
    if (std::isfinite(c.factor) && c.across < kAcross * (1 - 1e-9) && (b.modes.empty() || c.factor < b.modes[0].factor))
      out.push_back(c.label);
  return out;
}

// Panels of a laminate, which have no estimate to hold the mesh against.
inline std::size_t uncheckedPanels(const ModelDoc& doc) {
  std::size_t n = 0;
  for (const Panel& p : doc.panels) n += doc.model.shells[static_cast<std::size_t>(p.first)].laminate.has_value();
  return n;
}

inline std::string bucklingText(const ModelDoc& doc, const Result& r, const Buckling& b) {
  std::ostringstream o;
  char s[200];
  if (b.modes.empty()) o << "no buckling: this load compresses nothing that can give way\n";
  else o << "buckling factors on this load, and where each shape moves most:\n";
  for (const BucklingMode& m : b.modes) {
    std::snprintf(s, sizeof s, "  %-12.5g %s\n", m.factor, modePlace(doc, b, m.shape).c_str());
    o << s;
  }
  if (!b.modes.empty() && b.modes[0].factor < 1.0)
    o << "BUCKLED: this load is past the first factor. The real structure is softer than a linear answer.\n";
  if (!b.converged) o << "NOT CONVERGED: do not use these factors.\n";
  if (b.missed) o << "INCOMPLETE: " << b.missed << " lower factors exist that are not listed.\n";
  if (b.trustworthy() && !b.modes.empty()) o << "checked by count: no lower factor was missed\n";
  const std::vector<std::string> coarse = coarsePanels(doc, r, b);
  if (!coarse.empty())
    o << "MESH TOO COARSE: " << coarse.size() << " panels, " << coarse[0]
      << " for one, have fewer than 8 elements across and should buckle before the first factor above\n";
  if (const std::size_t n = uncheckedPanels(doc))
    o << n << " laminated panels: whether their mesh is fine enough was not checked\n";
  if (b.taperedMembers) o << b.taperedMembers << " tapered members were not cut up, so may read high\n";
  if (!doc.model.shells.empty()) o << "sheets read high on a coarse mesh: refine until the factor settles\n";
  o << "linear and perfect: a real structure buckles at or below these factors\n";
  return o.str();
}

inline std::string bucklingJson(const ModelDoc& doc, const Result& r, const Buckling& b) {
  using detail_report::jnum;
  using detail_report::jesc;
  std::ostringstream o;
  o << "{\"schema\":\"loadpath-buckling/1\",\"trustworthy\":" << (b.trustworthy() ? "true" : "false")
    << ",\"coarse_panels\":" << coarsePanels(doc, r, b).size()
    << ",\"unchecked_panels\":" << uncheckedPanels(doc) << ",\"modes\":[";
  for (std::size_t k = 0; k < b.modes.size(); ++k) {
    const BucklingMode& m = b.modes[k];
    o << (k ? "," : "") << "{\"factor\":" << jnum(m.factor) << ",\"at\":\"" << jesc(modePlace(doc, b, m.shape))
      << "\",\"shape\":{";
    for (std::size_t n = 0; n < doc.model.nodes.size(); ++n) {
      o << (n ? "," : "") << "\"" << jesc(doc.nodeLabel[n]) << "\":[";
      for (std::size_t d = 0; d < 6; ++d) o << (d ? "," : "") << jnum(m.shape[6 * n + d]);
      o << "]";
    }
    o << "}}";
  }
  o << "]}";
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_BUCKLING_HPP
