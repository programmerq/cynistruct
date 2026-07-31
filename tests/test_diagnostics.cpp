// test_diagnostics — drives the REAL lp::diag::diagnose() (never a
// reimplementation) on constructed models with EXACT expected completeness
// outcomes. Covers the non-eigen tiers B1 (factorization singularity), B3
// (zero-stiffness DOF), B4 (load on a floppy DOF), and B5 (post-solve epsilon),
// AND the B2 rigid-body/mechanism eigen-classification (cases E-H below), which
// has landed for support-free decks: modes/counts are computed when B2 runs and
// carry the -1 sentinel only when B2 is deliberately skipped (grounded/indefinite
// decks, e.g. cases A-D). Case I asserts the near-singular non-fatal contract.
//
// @design 2026-07-21 — each case routes its assertion through the production
// symbol diagnose() on a real Model, whose assembleStiffness() is the same seam
// the solver factors. Thresholds are the spec's (Nastran/Femap) defaults.

#include <string>

#include "loadpath/diagnostics.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;
using lp::diag::DofKind;
using lp::diag::Verdict;

namespace {

// A generic structural-aluminium section+material (round demonstration values).
Section beamSection() { return Section{0, 684.0, 2.0e5, 3.2e5, 3.8e5, std::nullopt, std::nullopt}; }
Material alloy(double E = 68000.0) {
  Material m; m.id = 0; m.E = E; m.nu = 0.33; return m;
}

// Count zero-pivot findings mapped to a given node label.
int zeroPivotsAt(const lp::diag::DiagnosticsReport& r, const std::string& node) {
  int n = 0;
  for (const auto& p : r.pivots)
    if (p.zero && p.dof.node == node) ++n;
  return n;
}

}  // namespace

int main() {
  // ---- Case A: a well-supported cantilever -> WellPosed, epsilon ~ 0 --------
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition bc; bc.node = 0; bc.fixed = {true, true, true, true, true, true};
    m.bcs = {bc};
    NodalLoad ld; ld.node = 1; ld.Fz = -500.0;  // load on a stiffened DOF
    m.loads = {ld};

    Result res = solve(m);
    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, &res);

    check_true(r.verdict == Verdict::WellPosed, "A: well-supported cantilever is WellPosed");
    check_true(r.n_zero_pivots == 0, "A: no zero pivots");
    check_true(r.n_negative_pivots == 0, "A: no negative pivots");
    check_true(r.zero_stiffness_dofs.empty(), "A: no zero-stiffness DOFs");
    check_true(r.validation.empty(), "A: no validation findings (load on a stiff DOF)");
    check_true(!std::isnan(r.epsilon) && r.epsilon < lp::diag::kEpsilonWarn,
               "A: B5 epsilon below warn threshold for a good solve");
    // B2 (spectral tier) is entered ONLY for a support-free deck; this GROUNDED
    // healthy model stays at the B1 level, so the mode counts keep the -1
    // "not-computed" sentinel and no modes are listed.
    check_true(r.zero_energy_modes.empty(), "A: B2 not entered for a grounded deck");
    check_true(r.n_rigid_body_modes == -1 && r.n_mechanisms == -1,
               "A: B2 counts are the -1 not-computed sentinel (grounded deck)");
    // GROUNDCHECK runs on every call: rigid-body motion stores ~0 strain energy.
    check_true(r.grounding_energy < 1e-9, "A: GROUNDCHECK passes (dTKd/scale ~ 0)");
  }

  // ---- Case B: a supported frame + one UNSUPPORTED, disconnected node -------
  // The dangling node has zero stiffness in all 6 DOF -> B1 flags 6 zero pivots
  // AT that node, B3a flags its 6 zero-stiffness DOFs, and because the model DOES
  // carry a support the verdict is UnderConstrained (not FloatingOk). A load on
  // that node is a B4 load-on-floppy finding (silent-load-loss guard).
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 5000, 5000, 5000}};  // node 2 orphan
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition bc; bc.node = 0; bc.fixed = {true, true, true, true, true, true};
    m.bcs = {bc};
    NodalLoad ld; ld.node = 2; ld.Fz = -750.0;  // load on the floppy node
    m.loads = {ld};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);

    check_true(r.verdict == Verdict::UnderConstrained,
               "B: unsupported node with supports present -> UnderConstrained");
    check_true(r.n_zero_pivots == 6, "B: exactly 6 zero pivots (the orphan node's 6 DOF)");
    check_true(r.n_negative_pivots == 0, "B: no negative pivots");
    check_true(zeroPivotsAt(r, "2") == 6, "B: all 6 zero pivots localize to node 2");
    // B3a zero-stiffness scan: 6 dead DOFs, all node 2.
    check_true(r.zero_stiffness_dofs.size() == 6, "B: B3a flags 6 zero-stiffness DOFs");
    bool allNode2 = true;
    for (const auto& d : r.zero_stiffness_dofs) if (d.node != "2") allNode2 = false;
    check_true(allNode2, "B: every zero-stiffness DOF is on node 2");
    // B4 matrix row: the Fz load on node 2 lands on a floppy DOF.
    int floppy = 0;
    for (const auto& v : r.validation)
      if (v.kind == "load_on_floppy_dof" && v.where.has_value() &&
          v.where->node == "2" && v.where->dof == DofKind::Uz && v.severity == "error")
        ++floppy;
    check_true(floppy == 1, "B: B4 flags load_on_floppy_dof at node 2 Uz (severity error)");
    // epsilon skipped (no solved result supplied).
    check_true(std::isnan(r.epsilon), "B: epsilon is NaN when no Result is passed");
  }

  // ---- Case C: a genuinely zero-stiffness ROTATIONAL DOF isolated (B3a) -----
  // A second orphan node in an OTHERWISE well-supported+stable model, with NO
  // load on it: proves B3a reports zero-stiffness DOFs independently of B4.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {9, -2000, -2000, 0}};  // node 9 orphan
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition bc; bc.node = 0; bc.fixed = {true, true, true, true, true, true};
    m.bcs = {bc};
    // no loads at all

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.zero_stiffness_dofs.size() == 6, "C: B3a finds the 6 dead DOFs of node 9");
    bool sawRz = false;
    for (const auto& d : r.zero_stiffness_dofs)
      if (d.node == "9" && d.dof == DofKind::Rz) sawRz = true;
    check_true(sawRz, "C: node 9 Rz is reported as a zero-stiffness DOF");
    check_true(r.validation.empty(), "C: no B4 finding without a load on the dead node");
  }

  // ---- Case D: a negative-stiffness member -> Indefinite (negative pivot) ---
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy(-68000.0)};  // negative modulus => negative-definite Kff
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition bc; bc.node = 0; bc.fixed = {true, true, true, true, true, true};
    m.bcs = {bc};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_negative_pivots > 0, "D: negative stiffness yields >=1 negative pivot");
    check_true(r.verdict == Verdict::Indefinite, "D: negative pivot -> Indefinite verdict");
  }

  // ==========================================================================
  // B2 — rigid-body & zero-energy-mode eigen-analysis (spectral tier).
  // Each case is support-FREE (no BCs), so B2 runs on the full unconstrained K.
  // ==========================================================================

  // ---- Case E: FREE-FREE single 3-D beam -> exactly 6 RBM, 0 mechanisms -----
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    // NO boundary conditions.

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_zero_pivots == 6, "E: free-free beam has 6 zero pivots");
    check_true(r.n_rigid_body_modes == 6, "E: 6 rigid-body modes");
    check_true(r.n_mechanisms == 0, "E: 0 mechanisms");
    check_true(r.verdict == Verdict::FloatingOk, "E: verdict floating_ok (clean free body)");
    check_true(static_cast<int>(r.zero_energy_modes.size()) == 6, "E: 6 zero-energy modes listed");
    // CROSS-CHECK surfaced: near-zero eigen count == B1 zero-pivot count.
    check_true(r.n_rigid_body_modes + r.n_mechanisms == r.n_zero_pivots,
               "E: eigen null-count == pivot-inertia count (Sturm cross-check)");
    check_true(r.grounding_energy < 1e-9, "E: GROUNDCHECK passes on the free beam");
    bool allRbm = true;
    for (const auto& md : r.zero_energy_modes) if (!md.is_rigid_body) allRbm = false;
    check_true(allRbm, "E: every zero-energy mode classifies as rigid-body");
  }

  // ---- Case F: FREE-FREE well-connected triangle -> 6 RBM, 0 mechanisms -----
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 500, 900, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    auto mk = [&](int id, int a, int b) {
      Member mm; mm.id = id; mm.fromNode = a; mm.toNode = b; mm.section = 0; mm.material = 0; return mm;
    };
    m.members = {mk(0, 0, 1), mk(1, 1, 2), mk(2, 2, 0)};  // closed loop

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_zero_pivots == 6, "F: triangle has 6 zero pivots");
    check_true(r.n_rigid_body_modes == 6, "F: 6 rigid-body modes");
    check_true(r.n_mechanisms == 0, "F: 0 mechanisms (fully connected)");
    check_true(r.verdict == Verdict::FloatingOk, "F: verdict floating_ok");
    check_true(r.n_rigid_body_modes + r.n_mechanisms == r.n_zero_pivots,
               "F: eigen null-count == pivot-inertia count");
    check_true(r.grounding_energy < 1e-9, "F: GROUNDCHECK passes on the triangle");
  }

  // ---- Case G: FREE-FREE chain A-B-C with an UNINTENDED HINGE ---------------
  // Two collinear beams; the z-bending moment of member BC is RELEASED at its
  // B-end (a joint rate of 0 = full release), so part BC can swing about B.
  // Expected: 6 RBM + exactly 1 mechanism, verdict Mechanism, participation
  // localizing to the released hinge node B.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 2000, 0, 0}};  // A, B, C collinear
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member ab; ab.id = 0; ab.fromNode = 0; ab.toNode = 1; ab.section = 0; ab.material = 0;
    Member bc; bc.id = 1; bc.fromNode = 1; bc.toNode = 2; bc.section = 0; bc.material = 0;
    MemberJoint j; j.end1.krz = 0.0;  // release z-bending moment at BC's B-end
    bc.joint = j;
    m.members = {ab, bc};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_zero_pivots == 7, "G: hinge chain has 7 zero pivots (6 RBM + 1 hinge)");
    check_true(r.n_rigid_body_modes == 6, "G: still 6 rigid-body modes");
    check_true(r.n_mechanisms == 1, "G: exactly 1 mechanism (the unintended hinge)");
    check_true(r.verdict == Verdict::Mechanism, "G: verdict Mechanism (internal defect)");
    check_true(r.n_rigid_body_modes + r.n_mechanisms == r.n_zero_pivots,
               "G: eigen null-count == pivot-inertia count");
    check_true(r.grounding_energy < 1e-9, "G: GROUNDCHECK still passes (assembly sound)");
    // The mechanism mode's participation must peak at the released hinge node B.
    const lp::diag::Mode* mech = nullptr;
    for (const auto& md : r.zero_energy_modes) if (!md.is_rigid_body) mech = &md;
    check_true(mech != nullptr, "G: a mechanism mode is present");
    if (mech != nullptr) {
      // participation is sorted descending; the top node is the floppy one.
      check_true(!mech->participation.empty() && mech->participation.front().first == "1",
                 "G: mechanism localizes to the hinge node B (id 1)");
    }
  }

  // ---- Case H: expected_rbm override does not false-flag extra free modes ---
  // The free beam has 6 zero-energy modes. With expected_rbm=6 it is a clean
  // floating body; the advisory verdict must NOT escalate to Mechanism just
  // because zero-energy modes exist. (Regression guard for the analyzer contract:
  // a legitimately multi-free-mode model is the analyzer's to interpret.)
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr, /*expected_rbm=*/6);
    check_true(r.verdict == Verdict::FloatingOk && r.n_mechanisms == 0,
               "H: 6 free modes with expected_rbm=6 stays floating_ok, no mechanism");
  }

  // ---- Case I: NEAR-SINGULAR near-mechanism -> classify, never throw ---------
  // Regression guard for the spectral/inertia cross-check contract. The hinge of
  // Case G is given a TINY-but-nonzero rotational stiffness (krz = 1000 N.mm/rad,
  // ~1e-7 of the member's own EIz/L), a soft-but-real near-mechanism. Its mode
  // has a near-zero EIGENVALUE (counted by the |lambda| < kZeroEigRel*lamMax test)
  // while its LDL^T PIVOT is NOT correspondingly small — so the near-zero eigen
  // count (7) and the zero-pivot count (6) legitimately disagree. Under the OLD
  // code that disagreement threw an unguarded std::runtime_error straight out of
  // diagnose(), aborting the read-only diagnostic on exactly the near-mechanism
  // deck B2 exists to report. The contract (file header) is "classify rather than
  // fail": diagnose() must RETURN, record the disagreement as a finding, and
  // proceed on the authoritative eigen-based modal count. (Audit major fix,
  // 2026-07-21.)
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 2000, 0, 0}};  // A, B, C collinear
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member ab; ab.id = 0; ab.fromNode = 0; ab.toNode = 1; ab.section = 0; ab.material = 0;
    Member bc; bc.id = 1; bc.fromNode = 1; bc.toNode = 2; bc.section = 0; bc.material = 0;
    MemberJoint j; j.end1.krz = 1000.0;  // soft (not released) z-bending at BC's B-end
    bc.joint = j;
    m.members = {ab, bc};

    bool threw = false;
    lp::diag::DiagnosticsReport r;
    try {
      r = lp::diag::diagnose(m, nullptr, nullptr);  // must NOT throw (OLD code did)
    } catch (...) {
      threw = true;
    }
    check_true(!threw, "I: diagnose() classifies a near-singular deck WITHOUT throwing");

    // The disagreement is recorded as a non-fatal validation finding, not hidden.
    int disagree = 0;
    for (const auto& v : r.validation)
      if (v.kind == "spectral_inertia_disagreement" && v.severity == "error") ++disagree;
    check_true(disagree == 1, "I: near-zero modal-count vs pivot-inertia disagreement is recorded");

    // Classification still proceeds on the authoritative eigen count (not the -1
    // sentinel): 6 rigid-body modes + the 1 soft near-mechanism.
    check_true(r.n_rigid_body_modes == 6, "I: 6 rigid-body modes (eigen-based, computed)");
    check_true(r.n_mechanisms == 1, "I: 1 near-mechanism classified");
    check_true(r.n_rigid_body_modes + r.n_mechanisms == 7,
               "I: proceeds on the eigen null count (7), the authoritative modal count");
    check_true(r.verdict == Verdict::Mechanism, "I: verdict Mechanism (soft internal defect)");
  }

  return finish("test_diagnostics");
}
