#ifndef LOADPATH_MODES_HPP
#define LOADPATH_MODES_HPP

// modes.hpp — the lowest solutions of K v = x G v above a chosen origin, for a
// model's stiffness K and any symmetric G given element by element. buckling.hpp
// passes the geometric stiffness and frequencies.hpp the mass.
//
// A block Krylov (Lanczos) iteration on K^-1 G, orthogonalised in full, then an
// independent count: K - x G has as many negative pivots as there are solutions
// between the origin and x (Sylvester's law of inertia), so a missed one shows.
//
// Also here, because both callers need it: cutting members into pieces, and naming
// where a shape moves most.
//
// What this deliberately does NOT do: find solutions below the origin, work out of
// core, or restart. It keeps at most 240 vectors, enough for 26 modes; past that
// it returns what it has with `converged` false.
//
// @design 2026-12-27

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "loadpath/eigensolver.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

struct EigenMode {
  double value = 0;
  double residual = 0;  // relative, in the norm of K; the value's error is its square
  Vector shape;         // global DOFs, largest translation 1
};

struct EigenModes {
  std::vector<EigenMode> modes;  // lowest first; fewer than asked if no more exist
  std::size_t below = 0;         // solutions counted below the last of `modes`
  std::size_t missed = 0;        // how many of those `modes` lacks
  bool converged = false;
  double pivotRatio = 0;         // Skyline::maxPivotRatio of K - origin G
};

namespace detail_modes {

inline void axpy(double s, const Vector& x, Vector& y) {
  for (std::size_t i = 0; i < y.size(); ++i) y[i] += s * x[i];
}

}  // namespace detail_modes

// `g` holds one matrix per element of `sys`, in its support-frame DOFs. K minus
// origin times G must be positive definite.
// `block` must be at least the largest number of solutions that share one value.
inline EigenModes lowestModes(const System& sys, const std::vector<Matrix>& g, std::size_t count,
                              double origin = 0.0, std::size_t block = 4) {
  using detail_modes::axpy;
  constexpr double kTol = 1e-6;
  constexpr std::size_t kMaxBasis = 240;
  if (count < 1 || count > 26) throw std::runtime_error("ask for 1 to 26 modes");
  EigenModes out;
  const std::size_t nf = sys.first.size();
  auto assemble = [&](double shift) {  // K - shift G
    Skyline A(sys.first);
    for (std::size_t e = 0; e < g.size(); ++e)
      for (std::size_t i = 0; i < sys.maps[e].size(); ++i)
        for (std::size_t j = 0; j < sys.maps[e].size(); ++j) {
          const std::size_t a = sys.eq[sys.maps[e][i]], b = sys.eq[sys.maps[e][j]];
          if (a != System::kNone && b != System::kNone && b <= a) A.add(a, b, sys.kElem[e](i, j) - shift * g[e](i, j));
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
        y[a] += s;
      }
    }
    return y;
  };
  Skyline K = assemble(origin);
  K.factor();
  out.pivotRatio = K.maxPivotRatio();

  // K stands for K - origin G from here on. V is orthonormal in it; KV and GV are
  // carried along with it.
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
  for (std::size_t b = 0; b < block; ++b) {
    Vector f(nf);
    for (std::size_t i = 0; i < nf; ++i) f[i] = (double(rng()) / 4294967296.0 - 0.5);
    Vector start = timesG(K.solve(f));
    if (dot(start, start) == 0.0) continue;
    keep(K.solve(start), start);
  }
  std::vector<double> mu;                 // 1 / (value - origin), largest first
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
      if (!(v > 1e-9 * biggest)) break;  // the rest have no positive factor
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
  if (V.empty()) out.converged = true;  // G is zero

  const std::size_t ndof = sys.eq.size();
  for (std::size_t k = 0; k < mu.size(); ++k) {
    EigenMode mode;
    mode.value = origin + 1 / mu[k];
    mode.residual = residual[k];
    mode.shape.assign(ndof, 0.0);
    for (std::size_t d = 0; d < ndof; ++d)
      if (sys.eq[d] != System::kNone) mode.shape[d] = ritz[k][sys.eq[d]];
    double top = 0;
    for (std::size_t n = 0; n < ndof / 6; ++n) {
      sys.toGlobal(n, &mode.shape[6 * n]);
      for (std::size_t d = 0; d < 3; ++d)
        if (std::fabs(mode.shape[6 * n + d]) > std::fabs(top)) top = mode.shape[6 * n + d];
    }
    if (top != 0)
      for (double& x : mode.shape) x /= top;
    out.modes.push_back(std::move(mode));
  }

  // Count what lies below the last one found, less a hair. The first factor goes
  // first, as a second one beside it can be too much for memory.
  K = Skyline(std::vector<std::size_t>{});
  if (!out.modes.empty()) {
    const double span = (1 / mu.back()) * (1 - 1e-5);
    std::size_t found = 0;
    for (double v : mu) found += 1 / v < span;
    out.below = assemble(origin + span).countNegative();
    out.missed = out.below > found ? out.below - found : 0;
  }
  return out;
}

// A model without its loads, its members cut up so that they can bow between
// their ends. A member in a sheet's mesh, or a tapered one, stays whole. So does a
// stub: pinned at both ends, one shorter than ten radii of gyration bows at
// pi^2 E / (L/r)^2, a tenth of E or more, and every structural metal yields far
// below that. Joints between sheets are thousands of stubs.
// @design 2026-12-30
struct CutModel {
  Model model;
  std::vector<MemberId> parent;             // piece -> index in the original members
  std::vector<std::array<double, 2>> span;  // where each piece starts and stops, 0 to 1
  std::size_t taperedMembers = 0;           // left as one element each
};

inline CutModel cutMembers(const Model& m, int pieces) {
  CutModel out;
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
    const bool tapered = mem.sectionEnd.has_value();
    out.taperedMembers += tapered;
    const Node a = findNode(m, mem.fromNode), b = findNode(m, mem.toNode);
    const Section& sec = findSection(m, mem.section);
    constexpr double kStub = 10;
    const double L2 = (b.x - a.x) * (b.x - a.x) + (b.y - a.y) * (b.y - a.y) + (b.z - a.z) * (b.z - a.z);
    const bool stub = L2 * sec.A < kStub * kStub * std::min(sec.Iy, sec.Iz);
    const bool whole = tapered || stub || meshed.count({std::min(mem.fromNode, mem.toNode), std::max(mem.fromNode, mem.toNode)});
    const int n = whole ? 1 : pieces;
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
      out.span.push_back({double(k) / n, double(k + 1) / n});
    }
  }
  return out;
}

// Where a shape moves most, in the deck's own names.
inline std::string modePlace(const ModelDoc& doc, const CutModel& c, const Vector& shape) {
  std::size_t where = 0;
  double top = -1;
  for (std::size_t n = 0; n < c.model.nodes.size(); ++n) {
    double q = 0;
    for (std::size_t d = 0; d < 3; ++d) q += shape[6 * n + d] * shape[6 * n + d];
    if (q > top * (1 + 1e-9)) top = q, where = n;
  }
  if (where < doc.nodeLabel.size()) return "node " + doc.nodeLabel[where];
  for (std::size_t i = 0; i < c.model.members.size(); ++i)
    if (c.model.members[i].toNode == c.model.nodes[where].id)
      return "member " + doc.memberLabel[static_cast<std::size_t>(c.parent[i])];
  return "?";
}

}  // namespace loadpath

#endif  // LOADPATH_MODES_HPP
