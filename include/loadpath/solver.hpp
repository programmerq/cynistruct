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

struct Result {
  Vector displacements;             // size 6*nNodes, global coords per DOF
  Vector reactions;                 // size 6*nNodes, nonzero at constrained DOF
  std::vector<MemberForce> memberForces;
  // Conditioning record: the worst |K_ii| / D_i of the factorisation (Nastran's
  // MAXRATIO) and the global DOF it belongs to (support-frame axes on a skew
  // support). solve() only records it; case_checks.hpp decides what to refuse.
  double maxPivotRatio = 0.0;
  std::size_t worstPivotDof = 0;
};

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
  Vector fApplied = assembleLoads(m, dm, &cache);

  // Skew supports: each framed node's DOFs are rotated into its support frame
  // (u = T u', T block-diagonal with F^T per translation and rotation block).
  // Everything from here to the back-substitution works on u'.
  const auto frames = supportFrames(m, dm);
  auto toFrame = [&](std::size_t nIx, double* v) {  // v' = F v, one 6-block
    if (!frames[nIx].has_value()) return;
    const auto& F = *frames[nIx];
    for (int b = 0; b < 2; ++b) {
      double t[3];
      for (int r = 0; r < 3; ++r)
        t[r] = F[r][0] * v[3 * b] + F[r][1] * v[3 * b + 1] + F[r][2] * v[3 * b + 2];
      for (int r = 0; r < 3; ++r) v[3 * b + r] = t[r];
    }
  };
  auto toGlobal = [&](std::size_t nIx, double* v) {  // v = F^T v'
    if (!frames[nIx].has_value()) return;
    const auto& F = *frames[nIx];
    for (int b = 0; b < 2; ++b) {
      double t[3];
      for (int c = 0; c < 3; ++c)
        t[c] = F[0][c] * v[3 * b] + F[1][c] * v[3 * b + 1] + F[2][c] * v[3 * b + 2];
      for (int c = 0; c < 3; ++c) v[3 * b + c] = t[c];
    }
  };
  for (std::size_t n = 0; n < nNodes; ++n) toFrame(n, &fApplied[6 * n]);

  // Constrained-DOF flags and prescribed values, indexed by global DOF.
  std::vector<char> constrained(ndof, 0);
  Vector prescribed(ndof, 0.0);
  for (const BoundaryCondition& bc : m.bcs) {
    for (int d = 0; d < 6; ++d) {
      if (bc.fixed[d]) {
        const std::size_t g = dm.dof(bc.node, d);
        constrained[g] = 1;
        prescribed[g] = bc.prescribed[d];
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
  for (auto& l : adj) {
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
  }
  const std::size_t kNone = static_cast<std::size_t>(-1);
  std::vector<std::size_t> eq(ndof, kNone);  // global DOF -> free equation
  std::size_t nf = 0;
  std::vector<char> supported(nNodes, 0);
  for (const BoundaryCondition& bc : m.bcs) supported[dm.nodeIndex(bc.node)] = 1;
  for (std::size_t nIx : reverseCuthillMcKee(adj, supported))
    for (std::size_t d = 0; d < 6; ++d)
      if (!constrained[6 * nIx + d]) eq[6 * nIx + d] = nf++;

  if (nf == 0)
    throw std::runtime_error("solve: no free DOFs (structure fully fixed)");

  // Each element's stiffness in global (support-frame) DOFs, kept for the
  // reactions.
  std::vector<Matrix> kElem;
  kElem.reserve(cache.size());
  std::vector<std::array<std::size_t, 12>> maps;
  maps.reserve(cache.size());
  for (const ElementCache& ec : cache) {
    Matrix k = globalStiffness(ec.kLocal, ec.T);
    const std::array<std::size_t, 12> map = elementDofMap(dm, ec.ni, ec.nj);
    for (int side = 0; side < 2; ++side) {
      const std::size_t nIx = map[6 * static_cast<std::size_t>(side)] / 6;
      if (!frames[nIx].has_value()) continue;
      const std::size_t o = 6 * static_cast<std::size_t>(side);
      // k <- P k P^T with P the identity except F on this node's two blocks:
      // rows first, then columns.
      for (std::size_t c = 0; c < 12; ++c) {
        double v[6];
        for (std::size_t r = 0; r < 6; ++r) v[r] = k(o + r, c);
        toFrame(nIx, v);
        for (std::size_t r = 0; r < 6; ++r) k(o + r, c) = v[r];
      }
      for (std::size_t r = 0; r < 12; ++r) {
        double v[6];
        for (std::size_t c = 0; c < 6; ++c) v[c] = k(r, o + c);
        toFrame(nIx, v);
        for (std::size_t c = 0; c < 6; ++c) k(r, o + c) = v[c];
      }
    }
    kElem.push_back(std::move(k));
    maps.push_back(map);
  }

  // Envelope: row i starts at the lowest equation any element shares with it.
  std::vector<std::size_t> first(nf);
  for (std::size_t i = 0; i < nf; ++i) first[i] = i;
  for (const auto& map : maps) {
    std::size_t lo = kNone;
    for (std::size_t g : map)
      if (eq[g] != kNone) lo = std::min(lo, eq[g]);
    for (std::size_t g : map)
      if (eq[g] != kNone) first[eq[g]] = std::min(first[eq[g]], lo);
  }

  // Reduced system: K_ff u_f = f_f - K_fc u_c, assembled element by element.
  Skyline Kff(first);
  Vector rhs(nf, 0.0);
  for (std::size_t g = 0; g < ndof; ++g)
    if (eq[g] != kNone) rhs[eq[g]] = fApplied[g];
  for (std::size_t e = 0; e < kElem.size(); ++e) {
    const Matrix& k = kElem[e];
    const auto& map = maps[e];
    for (std::size_t a = 0; a < 12; ++a) {
      const std::size_t ia = eq[map[a]];
      if (ia == kNone) continue;
      for (std::size_t b = 0; b < 12; ++b) {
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
    for (std::size_t a = 0; a < 12; ++a) {
      if (!constrained[map[a]]) continue;
      double s = 0.0;
      for (std::size_t b = 0; b < 12; ++b) s += kElem[e](a, b) * u[map[b]];
      reactions[map[a]] += s;
    }
  }
  for (std::size_t g = 0; g < ndof; ++g)
    if (constrained[g]) reactions[g] -= fApplied[g];

  // Back to global: displacements and reactions both transform with T.
  for (std::size_t n = 0; n < nNodes; ++n) {
    toGlobal(n, &u[6 * n]);
    toGlobal(n, &reactions[6 * n]);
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

  Result res;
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
