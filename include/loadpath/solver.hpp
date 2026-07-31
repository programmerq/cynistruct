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
// STILL NOT REPRESENTABLE: a partial-span or trapezoidal load (split the member
// at the load's ends), a thermal or prestrain load, and prescribed displacement
// as a load-case convenience (BoundaryCondition::prescribed is the seam).

#include <array>
#include <stdexcept>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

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
};

// Solve the model. Throws std::runtime_error on an unconstrained/singular
// system (via the LDL^T non-SPD guard) or malformed input.
inline Result solve(const Model& m) {
  DofMap dm(m);
  const std::size_t ndof = dm.nDof();

  std::vector<ElementCache> cache;
  Matrix K = assembleStiffness(m, dm, &cache);
  Vector fApplied = assembleLoads(m, dm, &cache);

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

  // Build the free-DOF list.
  std::vector<std::size_t> freeDofs;
  freeDofs.reserve(ndof);
  for (std::size_t i = 0; i < ndof; ++i)
    if (!constrained[i]) freeDofs.push_back(i);

  if (freeDofs.empty())
    throw std::runtime_error("solve: no free DOFs (structure fully fixed)");

  const std::size_t nf = freeDofs.size();

  // Reduced system: K_ff u_f = f_f - K_fc u_c.
  Matrix Kff(nf, nf, 0.0);
  Vector rhs(nf, 0.0);
  for (std::size_t a = 0; a < nf; ++a) {
    const std::size_t ga = freeDofs[a];
    double r = fApplied[ga];
    // Subtract contribution of prescribed (constrained) displacements.
    for (std::size_t gc = 0; gc < ndof; ++gc) {
      if (constrained[gc] && prescribed[gc] != 0.0)
        r -= K(ga, gc) * prescribed[gc];
    }
    rhs[a] = r;
    for (std::size_t b = 0; b < nf; ++b) Kff(a, b) = K(ga, freeDofs[b]);
  }

  // Solve the SPD reduced system (throws if singular / non-SPD).
  Vector uf = solve_spd(Kff, rhs);

  // Assemble full displacement vector.
  Vector u(ndof, 0.0);
  for (std::size_t i = 0; i < ndof; ++i) u[i] = prescribed[i];  // constrained
  for (std::size_t a = 0; a < nf; ++a) u[freeDofs[a]] = uf[a];

  // Reactions at constrained DOFs: R = K u - f_applied (nonzero only there).
  Vector Ku = K * u;
  Vector reactions(ndof, 0.0);
  for (std::size_t i = 0; i < ndof; ++i)
    if (constrained[i]) reactions[i] = Ku[i] - fApplied[i];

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
  return res;
}

}  // namespace loadpath

#endif  // LOADPATH_SOLVER_HPP
