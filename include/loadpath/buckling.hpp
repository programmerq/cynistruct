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
// between its ends. The factors come from a block Krylov (Lanczos) iteration on
// K^-1 G, and are then checked by counting: K - f G has as many negative pivots
// as there are factors below f, so a missed mode shows.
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
#include <optional>
#include <cstdio>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "loadpath/eigensolver.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/panel_buckling.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

struct BucklingMode {
  double factor = 0;   // on the applied load
  double residual = 0; // |K^-1 G v - v / f| f, in the norm of K
  Vector shape;        // global DOFs of Buckling::model, largest translation 1
};

struct Buckling {
  Model model;                      // the model with its members cut up
  std::vector<MemberId> parent;     // piece -> index in the original members
  std::vector<BucklingMode> modes;  // lowest factor first; empty if none exists
  std::size_t below = 0;            // factors counted below the last of `modes`
  std::size_t missed = 0;           // how many of those `modes` lacks
  bool converged = false;           // every residual below the tolerance
  std::size_t taperedMembers = 0;   // left as one element each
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

// The model without its loads, members cut into `pieces`. tension[i] is the axial
// force at each end of piece i.
inline void cutMembers(const Model& m, const Result& r, int pieces, Buckling& out,
                       std::vector<std::array<double, 2>>& tension) {
  Model& c = out.model;
  c = m;
  c.members.clear();
  c.loads.clear();
  c.memberLoads.clear();
  c.memberStrains.clear();
  c.shellLoads.clear();
  for (BoundaryCondition& bc : c.bcs) bc.prescribed = {};
  std::set<std::pair<NodeId, NodeId>> meshed;
  for (const Shell& s : m.shells)
    for (std::size_t k = 0; k < 4; ++k) {
      const NodeId a = s.nodes[k], b = s.nodes[(k + 1) % 4];
      meshed.insert({std::min(a, b), std::max(a, b)});
    }
  NodeId next = 0;
  for (const Node& n : m.nodes) next = std::max(next, n.id + 1);
  for (std::size_t i = 0; i < m.members.size(); ++i) {
    const Member& mem = m.members[i];
    const Vector& f = r.memberForces[i].fLocal;
    const bool tapered = mem.sectionEnd.has_value();
    out.taperedMembers += tapered;
    const bool whole = tapered || meshed.count({std::min(mem.fromNode, mem.toNode), std::max(mem.fromNode, mem.toNode)});
    const int n = whole ? 1 : pieces;
    const Node a = findNode(m, mem.fromNode), b = findNode(m, mem.toNode);
    NodeId from = mem.fromNode;
    for (int k = 0; k < n; ++k) {
      Member p = mem;
      p.id = static_cast<MemberId>(c.members.size());
      p.fromNode = from;
      if (k + 1 < n) {
        const double s = double(k + 1) / n;
        Node mid = a;
        mid.id = next++;
        mid.x = a.x + s * (b.x - a.x);
        mid.y = a.y + s * (b.y - a.y);
        mid.z = a.z + s * (b.z - a.z);
        c.nodes.push_back(mid);
        p.toNode = mid.id;
      }
      from = p.toNode;
      if (p.joint.has_value() && n > 1) {
        if (k > 0) p.joint->end1 = EndSprings{};
        if (k + 1 < n) p.joint->end2 = EndSprings{};
        if (p.joint->allRigid()) p.joint.reset();
      }
      c.members.push_back(p);
      out.parent.push_back(static_cast<MemberId>(i));
      auto force = [&](int e) { return -f[0] * (n - e) / n + f[6] * e / n; };
      tension.push_back({force(k), force(k + 1)});
    }
  }
}

inline void axpy(double s, const Vector& x, Vector& y) {
  for (std::size_t i = 0; i < y.size(); ++i) y[i] += s * x[i];
}

}  // namespace detail_buckling

// The lowest `count` buckling factors of `m` under its own loads. `r` is
// solve(m). Throws where solve() would.
inline Buckling buckle(const Model& m, const Result& r, std::size_t count = 3, int pieces = 4) {
  using namespace detail_buckling;
  constexpr double kTol = 1e-6;           // residual; the factor's error is its square
  constexpr std::size_t kBlock = 4, kMaxBasis = 240;
  if (count < 1 || count > 20) throw std::runtime_error("buckle: ask for 1 to 20 modes");
  Buckling out;
  std::vector<std::array<double, 2>> tension;
  cutMembers(m, r, pieces, out, tension);
  const Model& c = out.model;
  const DofMap dm(c);
  const std::vector<ElementCache> cache = buildElements(c);
  std::vector<ShellCache> shells = buildShells(c, dm);

  // Kg element by element, in the same DOFs as the stiffness.
  std::vector<Matrix> g;
  for (std::size_t i = 0; i < cache.size(); ++i) {
    const Member& mem = c.members[i];
    const Node &a = findNode(c, mem.fromNode), &b = findNode(c, mem.toNode);
    const Section& s = findSection(c, mem.section);
    const double L = vnorm({b.x - a.x, b.y - a.y, b.z - a.z});
    const Matrix local = beamGeometricStiffness(tension[i][0], tension[i][1], L, (s.Iy + s.Iz) / s.A);
    g.push_back(globalStiffness(local, cache[i].toBeam * cache[i].T));
  }
  for (std::size_t i = 0; i < shells.size(); ++i)
    g.push_back(globalStiffness(shellGeometricStiffness(shells[i].geometry, r.shellForces[i].at), shells[i].T));
  const System sys = buildSystem(c, dm, cache, shells);
  for (std::size_t e = 0; e < g.size(); ++e) sys.toFrame(g[e], sys.maps[e]);

  const std::size_t nf = sys.first.size();
  auto assemble = [&](double shift) {  // K - shift G = K + shift Kg
    Skyline A(sys.first);
    for (std::size_t e = 0; e < g.size(); ++e)
      for (std::size_t i = 0; i < sys.maps[e].size(); ++i)
        for (std::size_t j = 0; j < sys.maps[e].size(); ++j) {
          const std::size_t a = sys.eq[sys.maps[e][i]], b = sys.eq[sys.maps[e][j]];
          if (a != System::kNone && b != System::kNone && b <= a) A.add(a, b, sys.kElem[e](i, j) + shift * g[e](i, j));
        }
    return A;
  };
  auto timesG = [&](const Vector& v) {
    Vector y(nf, 0.0);
    for (std::size_t e = 0; e < g.size(); ++e) {
      const auto& map = sys.maps[e];
      for (std::size_t i = 0; i < map.size(); ++i) {
        const std::size_t a = sys.eq[map[i]];
        if (a == System::kNone) continue;
        double s = 0;
        for (std::size_t j = 0; j < map.size(); ++j)
          if (sys.eq[map[j]] != System::kNone) s += g[e](i, j) * v[sys.eq[map[j]]];
        y[a] -= s;
      }
    }
    return y;
  };
  Skyline K = assemble(0.0);
  K.factor();

  // V is orthonormal in K; KV and GV are carried along with it.
  std::vector<Vector> V, KV, GV;
  auto keep = [&](Vector w, Vector kw) {
    const double before = std::sqrt(std::max(0.0, dot(w, kw)));
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t i = 0; i < V.size(); ++i) {
        const double s = -dot(KV[i], w);
        axpy(s, V[i], w);
        axpy(s, KV[i], kw);
      }
    const double norm = std::sqrt(std::max(0.0, dot(w, kw)));
    if (!(norm > 1e-9 * before) || before == 0.0) return;
    for (double& x : w) x /= norm;
    for (double& x : kw) x /= norm;
    GV.push_back(timesG(w));
    V.push_back(std::move(w));
    KV.push_back(std::move(kw));
  };
  std::mt19937 rng(20261227);
  for (std::size_t b = 0; b < kBlock; ++b) {
    Vector f(nf);
    for (std::size_t i = 0; i < nf; ++i) f[i] = (double(rng()) / 4294967296.0 - 0.5);
    Vector start = timesG(K.solve(f));
    if (dot(start, start) == 0.0) continue;
    keep(K.solve(start), start);
  }
  std::vector<double> mu;                 // 1 / factor, largest first
  std::vector<Vector> ritz;               // their coefficients on V
  std::vector<double> residual;
  std::size_t done = 0;
  for (int step = 1; !V.empty(); ++step) {
    const std::size_t have = V.size();
    const bool grown = have > done && have < kMaxBasis;
    for (; done < have && grown; ++done) keep(K.solve(GV[done]), GV[done]);
    const bool full = V.size() == have || V.size() >= kMaxBasis;
    if (step % 4 && !full) continue;
    const std::size_t n = V.size();
    Matrix H(n, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) H(i, j) = H(j, i) = dot(V[i], GV[j]);
    const SymEig eig = jacobiEigenSymmetric(H, 1e-13);
    std::vector<std::size_t> order(n);
    double biggest = 0;
    for (std::size_t i = 0; i < n; ++i) order[i] = i, biggest = std::max(biggest, std::fabs(eig.values[i]));
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return eig.values[a] > eig.values[b]; });
    mu.clear(), ritz.clear(), residual.clear();
    out.converged = true;
    for (std::size_t k = 0; k < std::min(count, n); ++k) {
      const double v = eig.values[order[k]];
      if (!(v > 1e-9 * biggest)) break;  // the rest never buckle
      Vector x(nf, 0.0), gx(nf, 0.0), y(n);
      for (std::size_t i = 0; i < n; ++i) {
        y[i] = eig.vectors(i, order[k]);
        axpy(y[i], V[i], x);
        axpy(y[i], GV[i], gx);
      }
      Vector kr = gx;  // K times the residual
      for (std::size_t i = 0; i < n; ++i) axpy(-v * y[i], KV[i], kr);
      const double e = std::sqrt(std::max(0.0, dot(kr, K.solve(kr)))) / v;
      out.converged = out.converged && e < kTol;
      mu.push_back(v);
      residual.push_back(e);
      ritz.push_back(std::move(x));
    }
    if (full || (out.converged && mu.size() == count)) break;
  }
  if (V.empty()) out.converged = true;  // nothing carries force

  for (std::size_t k = 0; k < mu.size(); ++k) {
    BucklingMode mode;
    mode.factor = 1 / mu[k];
    mode.residual = residual[k];
    mode.shape.assign(dm.nDof(), 0.0);
    for (std::size_t d = 0; d < dm.nDof(); ++d)
      if (sys.eq[d] != System::kNone) mode.shape[d] = ritz[k][sys.eq[d]];
    double top = 0;
    for (std::size_t n = 0; n < dm.nNodes(); ++n) {
      sys.toGlobal(n, &mode.shape[6 * n]);
      for (std::size_t d = 0; d < 3; ++d)
        if (std::fabs(mode.shape[6 * n + d]) > std::fabs(top)) top = mode.shape[6 * n + d];
    }
    if (top != 0)
      for (double& x : mode.shape) x /= top;
    out.modes.push_back(std::move(mode));
  }

  // Count what lies below the last factor found, less a hair.
  if (!out.modes.empty()) {
    const double below = out.modes.back().factor * (1 - 1e-5);
    std::size_t found = 0;
    for (const BucklingMode& mode : out.modes) found += mode.factor < below;
    out.below = assemble(below).countNegative();
    out.missed = out.below > found ? out.below - found : 0;
  }
  return out;
}

// Where a mode moves most: a node, or the member that bows.
inline std::string bucklingPlace(const ModelDoc& doc, const Buckling& b, const BucklingMode& mode) {
  std::size_t where = 0;
  double top = -1;
  for (std::size_t n = 0; n < b.model.nodes.size(); ++n) {
    double q = 0;
    for (std::size_t d = 0; d < 3; ++d) q += mode.shape[6 * n + d] * mode.shape[6 * n + d];
    if (q > top * (1 + 1e-9)) top = q, where = n;
  }
  if (where < doc.nodeLabel.size()) return "node " + doc.nodeLabel[where];
  for (std::size_t i = 0; i < b.model.members.size(); ++i)
    if (b.model.members[i].toNode == b.model.nodes[where].id)
      return "member " + doc.memberLabel[static_cast<std::size_t>(b.parent[i])];
  return "?";
}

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

inline std::string bucklingText(const ModelDoc& doc, const Result& r, const Buckling& b) {
  std::ostringstream o;
  char s[200];
  if (b.modes.empty()) o << "no buckling: this load compresses nothing that can give way\n";
  else o << "buckling factors on this load, and where each shape moves most:\n";
  for (const BucklingMode& m : b.modes) {
    std::snprintf(s, sizeof s, "  %-12.5g %s\n", m.factor, bucklingPlace(doc, b, m).c_str());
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
    << ",\"coarse_panels\":" << coarsePanels(doc, r, b).size() << ",\"modes\":[";
  for (std::size_t k = 0; k < b.modes.size(); ++k) {
    const BucklingMode& m = b.modes[k];
    o << (k ? "," : "") << "{\"factor\":" << jnum(m.factor) << ",\"at\":\"" << jesc(bucklingPlace(doc, b, m))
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
