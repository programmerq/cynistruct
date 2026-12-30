// test_diagnostics — drives the REAL lp::diag::diagnose() (never a
// reimplementation) on constructed models with EXACT expected completeness
// outcomes. Covers the non-eigen tiers B1 (factorization singularity), B3
// (zero-stiffness DOF), B4 (load on a floppy DOF), and B5 (post-solve epsilon),
// AND the B2 rigid-body/mechanism eigen-classification: support-free decks
// (E-H), the near-singular non-fatal contract (I), grounded decks (J hinge on a
// fixed base, K and M a beam on a pin, M's pin in a skew frame) and separate
// bodies (C, L). The -1 count sentinel means B2 was not entered (A, D).
//
// DEMONSTRATED FAILING (2026-10-18): with B2 restricted to support-free decks
// (the code before that date), 7 failures across C, J, K and M; with a single
// generator set about the whole structure's centroid instead of one per body,
// 5 across B, C and L; with the free-block null vectors left in support-frame
// coordinates, M's 2; with the grounded verdict ignoring mechanisms, J's 1.
//
// @design 2026-07-21 — each case routes its assertion through the production
// symbol diagnose() on a real Model, whose assembleStiffness() is the same seam
// the solver factors. Thresholds are the spec's (Nastran/Femap) defaults.

#include <array>
#include <cmath>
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
    // B2 is entered only when B1 finds a zero pivot; a well-posed deck has no
    // null space, so the mode counts keep the -1 "not entered" sentinel.
    check_true(r.zero_energy_modes.empty(), "A: B2 not entered for a well-posed deck");
    check_true(r.n_rigid_body_modes == -1 && r.n_mechanisms == -1,
               "A: B2 counts are the -1 not-entered sentinel");
    check_true(r.n_bodies == 1, "A: one body");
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
    bool b4 = false;
    for (const auto& v : r.validation) if (v.kind == "load_on_floppy_dof") b4 = true;
    check_true(!b4, "C: no B4 finding without a load on the dead node");
    // The orphan is a second body: six rigid-body modes the supports leave
    // free, not mechanisms, and named as such.
    check_true(r.n_bodies == 2 && r.n_rigid_body_modes == 6 && r.n_mechanisms == 0,
               "C: orphan node = a second body with 6 free rigid-body modes");
    check_true(r.verdict == Verdict::UnderConstrained, "C: verdict under_constrained");
    bool named = false;
    for (const auto& v : r.validation)
      if (v.kind == "disconnected_bodies" && v.severity == "info" &&
          v.detail.find("1 node from 9") != std::string::npos)
        named = true;
    check_true(named, "C: disconnected_bodies names the orphan's body");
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
  // Case G is given a TINY-but-nonzero rotational stiffness (krz = 0.2 N.mm/rad,
  // 1e-8 of the member's own EIz/L; it was 1000, 5e-5, until 2026-12-30), a soft-but-real near-mechanism. Its mode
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
    MemberJoint j; j.end1.krz = 0.2;  // soft (not released) z-bending at BC's B-end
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

    // Classification still proceeds on the authoritative eigen count (not the -1
    // sentinel): 6 rigid-body modes + the 1 soft near-mechanism.
    check_true(r.n_rigid_body_modes == 6, "I: 6 rigid-body modes (eigen-based, computed)");
    check_true(r.n_mechanisms == 1, "I: 1 near-mechanism classified");
    check_true(r.n_rigid_body_modes + r.n_mechanisms == 7,
               "I: proceeds on the eigen null count (7), the authoritative modal count");
    check_true(r.verdict == Verdict::Mechanism, "I: verdict Mechanism (soft internal defect)");

    // Ten times stiffer, it has a pivot the solver would refuse and an eigenvalue above
    // the zero line. The disagreement is recorded as a non-fatal finding, not hidden.
    m.members[1].joint->end1.krz = 2.0;
    r = lp::diag::diagnose(m, nullptr, nullptr);
    int disagree = 0;
    for (const auto& v : r.validation)
      if (v.kind == "spectral_inertia_disagreement" && v.severity == "error") ++disagree;
    check_true(disagree == 1, "I: near-zero modal-count vs pivot-inertia disagreement is recorded");
    check_true(r.n_zero_pivots == 7 && r.n_rigid_body_modes == 6, "I: by seven pivots and six modes");
    // Held, it is no support problem: nothing rigid is free.
    Model held = m;
    BoundaryCondition fix; fix.node = 0; fix.fixed = {true, true, true, true, true, true};
    held.bcs = {fix};
    r = lp::diag::diagnose(held, nullptr, nullptr);
    check_true(r.verdict == Verdict::Mechanism, "I: held, verdict mechanism");

    // The same hinge at 0.5% of the member's stiffness is a soft joint, not a
    // missing one. Judged against the largest raw stiffness it read as a mechanism.
    m.members[1].joint->end1.krz = 1.0e5;
    r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_rigid_body_modes == 6 && r.n_mechanisms == 0, "I: a soft joint is not a mechanism");
    check_true(r.verdict == Verdict::FloatingOk, "I: soft joint, verdict floating_ok");
  }

  // ---- Case J: STIFF STUB on a slender frame -> not a mechanism --------------
  // A short thick stub turns with a stiffness of 4 EI / L, 1e10 times what it takes to
  // bend the long thin members it joins. Those bend; nothing here is loose. Free,
  // then held at one end, then with a real hinge, which must still be found.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 60, 0, 0}, {2, 2060, 0, 0}, {3, 4060, 0, 0}};
    Section stub = beamSection(), thin = beamSection();
    stub.A = 5000, stub.Iy = stub.Iz = 5e5, stub.J = 1e6;
    thin.id = 1, thin.A = 300, thin.Iy = 1e5, thin.Iz = 1e4, thin.J = 1e4;
    m.sections = {stub, thin};
    m.materials = {alloy()};
    for (int k = 0; k < 3; ++k) {
      Member mem; mem.id = k; mem.fromNode = k; mem.toNode = k + 1; mem.section = k ? 1 : 0; mem.material = 0;
      m.members.push_back(mem);
    }
    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_rigid_body_modes == 6 && r.n_mechanisms == 0, "J: free, six rigid motions and nothing loose");
    check_true(r.verdict == Verdict::FloatingOk, "J: free, verdict floating_ok");
    check_true(r.n_zero_pivots == 6 && r.zero_stiffness_dofs.empty(), "J: free, six zero pivots, no dead DOF");

    Model held = m;
    BoundaryCondition bc; bc.node = 0; bc.fixed = {true, true, true, true, true, true};
    held.bcs = {bc};
    NodalLoad ld; ld.node = 3; ld.Fz = -1.0;
    held.loads = {ld};
    r = lp::diag::diagnose(held, nullptr, nullptr);
    check_true(r.verdict == Verdict::WellPosed && r.n_zero_pivots == 0, "J: held at one end, well posed");
    check_true(r.validation.empty(), "J: and its tip load is not lost");
    // The first DOF has nothing before it, so its pivot is its stiffness in K, N/mm.
    check_rel(r.pivots.at(0).value, 68000.0 * (5000.0 / 60 + 300.0 / 2000), 1e-9, "J: pivots are in the units of K");

    // A wire pinned at both ends pulls with 1 N/mm: little, but not a dead direction.
    Model wired = m;
    wired.nodes.push_back({4, 6060, 0, 0});
    Section wire = thin; wire.id = 2, wire.A = 0.03;
    wired.sections.push_back(wire);
    Member w; w.id = 3; w.fromNode = 3; w.toNode = 4; w.section = 2; w.material = 0;
    MemberJoint pins;
    pins.end1.kry = pins.end1.krz = pins.end2.krx = pins.end2.kry = pins.end2.krz = 0.0;
    w.joint = pins;
    wired.members.push_back(w);
    r = lp::diag::diagnose(wired, nullptr, nullptr);
    bool along = false, across = false;
    for (const auto& d : r.zero_stiffness_dofs)
      if (d.node == "4") along = along || d.dof == lp::diag::DofKind::Ux, across = across || d.dof == lp::diag::DofKind::Uy;
    check_true(across && !along, "J: a pinned wire is dead across, not along");

    Model hinged = m;
    MemberJoint j; j.end1.krz = 0.0;
    hinged.members[2].joint = j;
    r = lp::diag::diagnose(hinged, nullptr, nullptr);
    check_true(r.n_rigid_body_modes == 6 && r.n_mechanisms == 1, "J: a real hinge is still found beside the stub");
    check_true(r.verdict == Verdict::Mechanism, "J: hinged, verdict mechanism");
    check_true(!r.zero_energy_modes.empty() && !r.zero_energy_modes[0].is_rigid_body &&
                   std::fabs(r.zero_energy_modes[0].eigenvalue) < 1e-6, "J: and its shape stores no energy");
  }

  // ==========================================================================
  // B2 on GROUNDED decks and multi-body decks (@design 2026-10-18).
  // ==========================================================================

  // ---- Case J: Case G's hinge chain standing on a fully fixed base at A -----
  // The flagship grounded mechanism: supports remove every rigid motion, and
  // the hinge at B still lets BC swing. 1 mechanism, 0 rigid-body modes.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 2000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member ab; ab.id = 0; ab.fromNode = 0; ab.toNode = 1; ab.section = 0; ab.material = 0;
    Member bc; bc.id = 1; bc.fromNode = 1; bc.toNode = 2; bc.section = 0; bc.material = 0;
    MemberJoint j; j.end1.krz = 0.0;
    bc.joint = j;
    m.members = {ab, bc};
    BoundaryCondition base; base.node = 0; base.fixed = {true, true, true, true, true, true};
    m.bcs = {base};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_zero_pivots == 1, "J: grounded hinge chain has 1 zero pivot");
    check_true(r.n_rigid_body_modes == 0, "J: no rigid motion survives the fixed base");
    check_true(r.n_mechanisms == 1, "J: exactly 1 mechanism (the hinge)");
    check_true(r.verdict == Verdict::Mechanism, "J: verdict mechanism on supports");
    const lp::diag::Mode* mech = nullptr;
    for (const auto& md : r.zero_energy_modes) if (!md.is_rigid_body) mech = &md;
    check_true(mech != nullptr && mech->participation.front().first != "0",
               "J: the mechanism does not localize to the fixed base");
  }

  // ---- Case K: one beam on a pin (translations fixed, rotations free) -------
  // A support problem, not a mechanism: three rigid rotations about the pin.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition pin; pin.node = 0; pin.fixed = {true, true, true, false, false, false};
    m.bcs = {pin};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_zero_pivots == 3, "K: pinned beam has 3 zero pivots");
    check_true(r.n_rigid_body_modes == 3 && r.n_mechanisms == 0,
               "K: 3 rigid rotations about the pin, no mechanism");
    check_true(r.verdict == Verdict::UnderConstrained, "K: verdict under_constrained");
  }

  // ---- Case L: two disconnected free beams -> 12 rigid-body modes ------------
  // Before per-body generators this read as 6 rigid + 6 "mechanisms" and the
  // verdict was mechanism unless the caller declared expected_rbm = 12.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 0, 800, 300}, {3, 400, 1500, 300}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member a; a.id = 0; a.fromNode = 0; a.toNode = 1; a.section = 0; a.material = 0;
    Member b; b.id = 1; b.fromNode = 2; b.toNode = 3; b.section = 0; b.material = 0;
    m.members = {a, b};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_bodies == 2, "L: two bodies");
    check_true(r.n_rigid_body_modes == 12 && r.n_mechanisms == 0,
               "L: 12 rigid-body modes, 0 mechanisms");
    check_true(r.verdict == Verdict::FloatingOk, "L: verdict floating_ok at expected_rbm 6");
  }

  // ---- Case M: Case K's pin in a skew support frame -------------------------
  // The free rotations are along the frame's axes, so the extended null
  // vectors must be mapped back to global axes before they are compared with
  // the global rigid-body generators.
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 1000, 300, -200}};
    m.sections = {beamSection()};
    m.materials = {alloy()};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition pin; pin.node = 0; pin.fixed = {true, true, true, false, false, false};
    const double c = std::cos(0.6), s = std::sin(0.6), c2 = std::cos(0.4), s2 = std::sin(0.4);
    // rows: Rz(0.6) then tilted about the new x by 0.4 — orthonormal, right-handed.
    pin.frame = std::array<std::array<double, 3>, 3>{{{c, s, 0.0},
                                                      {-s * c2, c * c2, s2},
                                                      {s * s2, -c * s2, c2}}};
    m.bcs = {pin};

    lp::diag::DiagnosticsReport r = lp::diag::diagnose(m, nullptr, nullptr);
    check_true(r.n_rigid_body_modes == 3 && r.n_mechanisms == 0,
               "M: skew pin leaves 3 rigid rotations, no mechanism");
    check_true(r.verdict == Verdict::UnderConstrained, "M: verdict under_constrained");
  }

  return finish("test_diagnostics");
}
