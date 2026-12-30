#ifndef LOADPATH_SOLVER_HPP
#define LOADPATH_SOLVER_HPP

// solver.hpp — the direct-stiffness driver: assemble, apply boundary conditions
// by partitioning free vs constrained DOFs, solve K_ff u_f = f_f (accounting for
// any prescribed support displacements), back out reactions at the constrained
// DOFs, and recover per-member local end forces.
//
// @design 2026-07-20 — partitioning ("elimination") support handling rather than
// the penalty method, so a fully-fixed DOF is exact and support settlements are
// representable. References: Cook et al. §2.9-2.11; McGuire-Gallagher-Ziemian §3,
// §13 (recovery).
//
// @design 2026-07-29 — uniform span loads (model.hpp MemberLoad) enter through
// the same per-element cache: the load vector carries their consistent nodal
// loads, and member-end force recovery subtracts them back off, so a member's
// reported end forces are the forces at its ends and not the nodal statics of
// the equivalent load. End releases are a joint spring of rate 0 (joint.hpp).
//
// @design 2026-10-13 — partial-span and trapezoidal span loads and initial
// strains (member_strain.hpp) ride the same cache. A skew support
// (BoundaryCondition::frame) is solved by exact elimination in rotated nodal
// coordinates (support_frame.hpp); without one, the path below is unchanged.

#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"
#include "loadpath/skyline.hpp"
#include "loadpath/support_frame.hpp"

namespace loadpath {

// Per-member recovered local end forces (12-vector, spec §1.3 order) plus the
// convenience internal axial force (tension positive, N = -f_local[0]).
struct MemberForce {
  MemberId id;
  NodeId ni, nj;
  Vector fLocal;         // 12 local end forces (joints-on-element sense, §5)
  double axialTension;   // -fLocal[0], tension positive
};

// One shell's solved state, in its own frame (shell_element.hpp).
struct ShellForce {
  ShellId id = 0;
  Mat3 axes{};                           // rows: local x, y, normal, in global axes
  std::array<ShellResultants, 4> at{};   // at the four integration points

  ShellResultants mean() const {
    ShellResultants r;
    for (const ShellResultants& p : at) {
      for (std::size_t k = 0; k < 3; ++k) {
        r.N[k] += p.N[k] / 4.0;
        r.M[k] += p.M[k] / 4.0;
      }
      for (std::size_t k = 0; k < 2; ++k) r.Q[k] += p.Q[k] / 4.0;
    }
    return r;
  }
  // Largest von Mises stress on either face of a uniform sheet, thickness t.
  double peakVonMises(double t) const {
    double worst = 0.0;
    for (const ShellResultants& p : at)
      for (int face = -1; face <= 1; face += 2) {
        double s[3];
        for (std::size_t k = 0; k < 3; ++k) s[k] = p.N[k] / t + face * 6.0 * p.M[k] / (t * t);
        worst = std::max(worst, planeVonMises(s[0], s[1], s[2]));
      }
    return worst;
  }
};

struct Result {
  Vector displacements;             // size 6*nNodes, global coords per DOF
  Vector reactions;                 // size 6*nNodes, nonzero at constrained DOF
  std::vector<MemberForce> memberForces;
  // Conditioning record: the worst |K_ii| / D_i of the factorisation (Nastran's
  // MAXRATIO) and the global DOF it belongs to (support-frame axes on a skew
  // support). solve() only records it; case_checks.hpp decides what to refuse.
  double maxPivotRatio = 0.0;
  std::size_t worstPivotDof = 0;
  std::vector<ShellForce> shellForces;  // in Model::shells order
};

// The free equations of a model and its elements, before anything is solved.
// solve() and buckling.hpp both start here. "Support-frame DOFs" are the global
// ones, except at a skew support, where they lie along its axes.
struct System {
  static constexpr std::size_t kNone = static_cast<std::size_t>(-1);
  std::vector<std::optional<std::array<std::array<double, 3>, 3>>> frames;  // per node
  std::vector<char> constrained;           // per DOF
  Vector prescribed;                       // per DOF
  std::vector<std::size_t> eq;             // DOF -> free equation, or kNone
  std::vector<std::size_t> first;          // envelope of the free equations
  std::vector<std::vector<std::size_t>> maps;  // members, then shells: element -> DOFs
  std::vector<Matrix> kElem;               // their stiffness, support-frame DOFs

  void toFrame(std::size_t nIx, double* v) const {  // v' = F v, one node's six
    if (!frames[nIx].has_value()) return;
    const auto& F = *frames[nIx];
    for (int b = 0; b < 2; ++b) {
      double t[3];
      for (int r = 0; r < 3; ++r)
        t[r] = F[r][0] * v[3 * b] + F[r][1] * v[3 * b + 1] + F[r][2] * v[3 * b + 2];
      for (int r = 0; r < 3; ++r) v[3 * b + r] = t[r];
    }
  }
  void toGlobal(std::size_t nIx, double* v) const {  // v = F^T v'
    if (!frames[nIx].has_value()) return;
    const auto& F = *frames[nIx];
    for (int b = 0; b < 2; ++b) {
      double t[3];
      for (int c = 0; c < 3; ++c)
        t[c] = F[0][c] * v[3 * b] + F[1][c] * v[3 * b + 1] + F[2][c] * v[3 * b + 2];
      for (int c = 0; c < 3; ++c) v[3 * b + c] = t[c];
    }
  }
  // k <- P k P^T, with P the identity except F on a framed node's two blocks.
  void toFrame(Matrix& k, const std::vector<std::size_t>& map) const {
    const std::size_t nd = map.size();
    for (std::size_t o = 0; o < nd; o += 6) {
      const std::size_t nIx = map[o] / 6;
      if (!frames[nIx].has_value()) continue;
      for (std::size_t c = 0; c < nd; ++c) {
        double v[6];
        for (std::size_t r = 0; r < 6; ++r) v[r] = k(o + r, c);
        toFrame(nIx, v);
        for (std::size_t r = 0; r < 6; ++r) k(o + r, c) = v[r];
      }
      for (std::size_t r = 0; r < nd; ++r) {
        double v[6];
        for (std::size_t c = 0; c < 6; ++c) v[c] = k(r, o + c);
        toFrame(nIx, v);
        for (std::size_t c = 0; c < 6; ++c) k(r, o + c) = v[c];
      }
    }
  }
};

// `tied` adds elements of four nodes after the shells, with no stiffness: room for a
// caller's own matrix that joins nodes no element does.
inline System buildSystem(const Model& m, const DofMap& dm, const std::vector<ElementCache>& cache,
                          std::vector<ShellCache>& shells, const std::vector<std::array<NodeId, 4>>& tied = {}) {
  const std::size_t ndof = dm.nDof(), nNodes = dm.nNodes();
  constexpr std::size_t kNone = System::kNone;
  System sys;
  sys.frames = supportFrames(m, dm);

  // Constrained-DOF flags and prescribed values, indexed by global DOF.
  sys.constrained.assign(ndof, 0);
  sys.prescribed.assign(ndof, 0.0);
  for (const BoundaryCondition& bc : m.bcs) {
    for (int d = 0; d < 6; ++d) {
      if (bc.fixed[d]) {
        const std::size_t g = dm.dof(bc.node, d);
        sys.constrained[g] = 1;
        sys.prescribed[g] = bc.prescribed[d];
      }
    }
  }

  // Free-DOF numbering: nodes in reverse Cuthill-McKee order over the member
  // graph, supported nodes anchored so they are eliminated last
  // (skyline.hpp), a node's free DOFs consecutive.
  std::vector<std::vector<std::size_t>> adj(nNodes);
  for (const ElementCache& ec : cache) {
    const std::size_t a = dm.nodeIndex(ec.ni), b = dm.nodeIndex(ec.nj);
    if (a == b) continue;
    adj[a].push_back(b);
    adj[b].push_back(a);
  }
  for (const ShellCache& sc : shells)
    for (NodeId na : sc.nodes)
      for (NodeId nb : sc.nodes)
        if (na != nb) adj[dm.nodeIndex(na)].push_back(dm.nodeIndex(nb));
  for (const std::array<NodeId, 4>& t : tied)
    for (NodeId na : t)
      for (NodeId nb : t)
        if (na != nb) adj[dm.nodeIndex(na)].push_back(dm.nodeIndex(nb));
  for (auto& l : adj) {
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
  }
  sys.eq.assign(ndof, kNone);
  std::size_t nf = 0;
  std::vector<char> supported(nNodes, 0);
  for (const BoundaryCondition& bc : m.bcs) supported[dm.nodeIndex(bc.node)] = 1;
  for (std::size_t nIx : reverseCuthillMcKee(adj, supported))
    for (std::size_t d = 0; d < 6; ++d)
      if (!sys.constrained[6 * nIx + d]) sys.eq[6 * nIx + d] = nf++;

  if (nf == 0)
    throw std::runtime_error("solve: no free DOFs (structure fully fixed)");

  auto addElement = [&](Matrix k, std::vector<std::size_t> map) {
    sys.toFrame(k, map);
    sys.kElem.push_back(std::move(k));
    sys.maps.push_back(std::move(map));
  };
  for (const ElementCache& ec : cache) {
    const std::array<std::size_t, 12> map = elementDofMap(dm, ec.ni, ec.nj);
    addElement(globalStiffness(ec.kLocal, ec.T), {map.begin(), map.end()});
  }
  for (ShellCache& sc : shells) addElement(std::move(sc.k), shellDofMap(dm, sc.nodes));
  for (const std::array<NodeId, 4>& t : tied) addElement(Matrix(24, 24, 0.0), shellDofMap(dm, t));

  // Envelope: row i starts at the lowest equation any element shares with it.
  sys.first.resize(nf);
  for (std::size_t i = 0; i < nf; ++i) sys.first[i] = i;
  for (const auto& map : sys.maps) {
    std::size_t lo = kNone;
    for (std::size_t g : map)
      if (sys.eq[g] != kNone) lo = std::min(lo, sys.eq[g]);
    for (std::size_t g : map)
      if (sys.eq[g] != kNone) sys.first[sys.eq[g]] = std::min(sys.first[sys.eq[g]], lo);
  }

  return sys;
}

// Solve the model. Throws std::runtime_error on an unconstrained/singular
// system (a non-positive pivot in the skyline LDL^T) or malformed input.
//
// @design 2026-10-18 — K is never formed as a dense ndof x ndof matrix. Free
// DOFs are numbered node by node in reverse Cuthill-McKee order, each element
// adds its free-free block into a skyline (skyline.hpp), and the free-
// constrained blocks feed the prescribed-displacement right-hand side and the
// reactions directly. Memory and time follow the envelope, not ndof^2 and
// ndof^3; the dense path this replaced survives as the reference in
// tests/test_skyline.cpp.
inline Result solve(const Model& m) {
  DofMap dm(m);
  const std::size_t ndof = dm.nDof();
  const std::size_t nNodes = dm.nNodes();

  std::vector<ElementCache> cache = buildElements(m);
  std::vector<ShellCache> shells = buildShells(m, dm);
  Vector fApplied = assembleLoads(m, dm, &cache, &shells);

  // Skew supports: each framed node's DOFs are rotated into its support frame
  // (u = T u', T block-diagonal with F^T per translation and rotation block).
  // Everything from here to the back-substitution works on u'.
  const System sys = buildSystem(m, dm, cache, shells);
  const auto &eq = sys.eq, &first = sys.first;
  const auto &constrained = sys.constrained;
  const auto &prescribed = sys.prescribed;
  const auto &kElem = sys.kElem;
  const auto &maps = sys.maps;
  constexpr std::size_t kNone = System::kNone;
  const std::size_t nf = first.size();
  for (std::size_t n = 0; n < nNodes; ++n) sys.toFrame(n, &fApplied[6 * n]);

  // Reduced system: K_ff u_f = f_f - K_fc u_c, assembled element by element.
  Skyline Kff(first);
  Vector rhs(nf, 0.0);
  for (std::size_t g = 0; g < ndof; ++g)
    if (eq[g] != kNone) rhs[eq[g]] = fApplied[g];
  for (std::size_t e = 0; e < kElem.size(); ++e) {
    const Matrix& k = kElem[e];
    const auto& map = maps[e];
    for (std::size_t a = 0; a < map.size(); ++a) {
      const std::size_t ia = eq[map[a]];
      if (ia == kNone) continue;
      for (std::size_t b = 0; b < map.size(); ++b) {
        const std::size_t ib = eq[map[b]];
        if (ib == kNone) {
          if (prescribed[map[b]] != 0.0) rhs[ia] -= k(a, b) * prescribed[map[b]];
        } else if (ib <= ia) {
          Kff.add(ia, ib, k(a, b));
        }
      }
    }
  }

  // Solve the SPD reduced system (throws if singular / non-SPD).
  Kff.factor();
  const Vector uf = Kff.solve(rhs);

  // Assemble full displacement vector.
  Vector u(ndof, 0.0);
  for (std::size_t g = 0; g < ndof; ++g) u[g] = (eq[g] == kNone) ? prescribed[g] : uf[eq[g]];

  // Reactions at constrained DOFs: R = K u - f_applied (nonzero only there).
  Vector reactions(ndof, 0.0);
  for (std::size_t e = 0; e < kElem.size(); ++e) {
    const auto& map = maps[e];
    for (std::size_t a = 0; a < map.size(); ++a) {
      if (!constrained[map[a]]) continue;
      double s = 0.0;
      for (std::size_t b = 0; b < map.size(); ++b) s += kElem[e](a, b) * u[map[b]];
      reactions[map[a]] += s;
    }
  }
  for (std::size_t g = 0; g < ndof; ++g)
    if (constrained[g]) reactions[g] -= fApplied[g];

  // Back to global: displacements and reactions both transform with T.
  for (std::size_t n = 0; n < nNodes; ++n) {
    sys.toGlobal(n, &u[6 * n]);
    sys.toGlobal(n, &reactions[6 * n]);
  }

  // Recover member-end forces from the cached per-element k_local, T.
  std::vector<MemberForce> mf;
  mf.reserve(cache.size());
  for (const ElementCache& ec : cache) {
    Vector dGlobal(12, 0.0);
    for (int d = 0; d < 6; ++d) dGlobal[d] = u[dm.dof(ec.ni, d)];
    for (int d = 0; d < 6; ++d) dGlobal[6 + d] = u[dm.dof(ec.nj, d)];
    // f_local = k_local d_local - f_eq_local. The second term is what the
    // span load already delivered to the nodes; without it the recovered end
    // forces would double-count it and a loaded member would violate its own
    // free-body equilibrium. f_eq_local is all zeros on an unloaded member, so
    // this is byte-identical to k*d there.
    Vector fLoc = memberEndForces(ec.kLocal, ec.T, dGlobal);
    for (std::size_t d = 0; d < 12; ++d) fLoc[d] -= ec.fEqLocal[d];
    mf.push_back(MemberForce{ec.id, ec.ni, ec.nj, fLoc, -fLoc[0]});
  }

  std::vector<ShellForce> sf;
  sf.reserve(shells.size());
  for (const ShellCache& sc : shells) {
    const std::vector<std::size_t> map = shellDofMap(dm, sc.nodes);
    Vector d(24);
    for (std::size_t a = 0; a < 24; ++a) d[a] = u[map[a]];
    sf.push_back({sc.id, sc.geometry.R, shellResultants(sc.geometry, sc.stiffness, sc.modes, sc.T * d)});
  }

  Result res;
  res.shellForces = std::move(sf);
  res.displacements = std::move(u);
  res.reactions = std::move(reactions);
  res.memberForces = std::move(mf);
  res.maxPivotRatio = Kff.maxPivotRatio();
  for (std::size_t g = 0; g < ndof; ++g)
    if (eq[g] == Kff.maxPivotRatioRow()) res.worstPivotDof = g;
  return res;
}

}  // namespace loadpath

#endif  // LOADPATH_SOLVER_HPP
