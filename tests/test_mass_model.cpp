// test_mass_model — the lumped nodal-mass model (mass_model.hpp).
//
// @design 2026-07-20 — drives the REAL buildMassModel(): (1) a single member of
// known density/section/length gives member self-mass = density*A*L, lumped half
// to each end node; (2) an explicit point mass adds at its node and into the
// point total; (3) a member with no material density contributes no self-weight;
// (4) on the generic 2-door the totals equal the placeholder point masses plus
// the summed member self-weight; (5) selfWeightMemberLoads, solved, equals the
// half-and-half nodal lump on pin-ended bars, where the lump is exact; (6) on a
// cantilever it gives the closed-form tip deflection qL^4/8EI, which the lump
// (qL^4/6EI) misses by a third.
//
// DEMONSTRATED FAILING (2026-10-17): selfWeightMemberLoads with w = rho*A*L*a
// (the member's whole weight as an intensity) fails (5) and (6); dropping the
// span loads from runScenario fails test_scenario_cases' reaction-sum rows on
// the 2-door (the weight is no longer applied).

#include <cmath>

#include "loadpath/frame_gen.hpp"
#include "loadpath/mass_model.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/model.hpp"
#include "loadpath/units.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double d = 2.7e-9;   // tonne/mm^3 (6063-T6)
  const double A = 684.0;    // mm^2
  const double L = 1000.0;   // mm

  // ---- (1) single member self-weight, lumped half to each end -----------
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
    m.sections = {Section{0, A, 1.0, 1.0, 1.0, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 68000.0; mat.nu = 0.33; mat.density = d;
    m.materials = {mat};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};

    const double expectMember = d * A * L;  // tonne
    check_rel(memberSelfMassTonne(m, mem), expectMember, 1e-12,
              "member self-mass = density*A*L");

    MassModel mm = buildMassModel(m);
    check_rel(mm.selfTotal, expectMember, 1e-12, "self total = member mass");
    check_near(mm.pointTotal, 0.0, 1e-18, "no point masses yet");
    check_rel(mm.at(0), 0.5 * expectMember, 1e-12, "half self-mass at node 0");
    check_rel(mm.at(1), 0.5 * expectMember, 1e-12, "half self-mass at node 1");

    // ---- (2) a point mass adds at its node -------------------------------
    PointMass pm; pm.node = 0; pm.mass = 100.0 * units::kg_to_tonne;  // 100 kg
    m.masses = {pm};
    MassModel mm2 = buildMassModel(m);
    check_rel(mm2.pointTotal, 0.1, 1e-12, "point total = 0.1 tonne (100 kg)");
    check_rel(mm2.at(0), 0.5 * expectMember + 0.1, 1e-12,
              "node 0 = half self-mass + point mass");
    check_rel(mm2.at(1), 0.5 * expectMember, 1e-12, "node 1 unchanged");
    check_rel(mm2.total(), expectMember + 0.1, 1e-12, "total = self + point");
  }

  // ---- (3) no density => no self-weight ---------------------------------
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
    m.sections = {Section{0, A, 1.0, 1.0, 1.0, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 68000.0; mat.nu = 0.33;  // density unset
    m.materials = {mat};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    m.members = {mem};
    MassModel mm = buildMassModel(m);
    check_near(mm.selfTotal, 0.0, 1e-18, "no density => zero self-weight");
    check_near(memberSelfMassTonne(m, mem), 0.0, 1e-18, "member self-mass zero");
  }

  // ---- (4) generic 2-door: totals = placeholder points + self-weight ----
  {
    // Fixture masses chosen here so the check tests the summing, not
    // frame_gen's generic placeholder defaults.
    FrameParams p;
    p.battery_kg = 400.0; p.occupant_kg = 70.0; p.powertrain_kg = 120.0; p.wheel_kg = 15.0;
    ModelDoc doc = generate2door(p);
    MassModel mm = buildMassModel(doc.model);
    // battery 400 + occupants 2*70 + powertrain 120 + wheels 4*15 = 720 kg.
    check_rel(mm.pointTotal, 0.720, 1e-9, "2-door point total = sum of the fixture's point masses");
    check_true(mm.selfTotal > 0.0, "2-door has nonzero self-weight");
    check_rel(mm.total(), mm.pointTotal + mm.selfTotal, 1e-12, "total = point + self");
    // battery+occupant land on the two mid-floor nodes ML(id8)/MR(id9):
    // 200 (half battery) + 70 (occupant) = 270 kg point mass each, plus their
    // share of self-weight (so at() is at least the point contribution).
    check_true(mm.at(8) >= 0.270 - 1e-12, "ML >= 270 kg mid-cabin point mass");
    check_true(mm.at(9) >= 0.270 - 1e-12, "MR >= 270 kg mid-cabin point mass");
    check_true(mm.at(8) > mm.at(4), "mid-cabin node heavier than a rear wheel node");
  }

  // ---- (5) pin-ended bars: span-load self-weight == the nodal lump -------
  {
    Model m;
    m.nodes = {{1, 0, 0, 0}, {2, 3000, 0, 0}, {3, 1500, 0, 1200}};
    m.sections = {Section{0, A, 4e5, 3e5, 6e5, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 68000.0; mat.nu = 0.33; mat.density = d;
    m.materials = {mat};
    MemberJoint hinge;
    hinge.end1.kry = 0.0; hinge.end1.krz = 0.0;
    hinge.end2.kry = 0.0; hinge.end2.krz = 0.0;
    auto bar = [&](int id, int a, int b) {
      Member x; x.id = id; x.fromNode = a; x.toNode = b; x.section = 0; x.material = 0;
      x.joint = hinge; return x;
    };
    m.members = {bar(1, 1, 2), bar(2, 2, 3), bar(3, 3, 1)};
    for (NodeId n : {1, 2, 3}) {
      BoundaryCondition bc; bc.node = n;
      bc.fixed = {n == 1, true, n != 3, true, true, true};
      if (n == 2) bc.fixed[0] = false;
      m.bcs.push_back(bc);
    }
    const std::array<double, 3> a = {0.0, 0.0, -units::g0};
    Model span = m;
    span.memberLoads = selfWeightMemberLoads(m, a);
    check_true(span.memberLoads.size() == 3, "(5) one self-weight load per member");
    Model lump = m;
    MassModel mm = buildMassModel(m);
    for (std::size_t i = 0; i < mm.nodeIds.size(); ++i) {
      NodalLoad ld; ld.node = mm.nodeIds[i]; ld.Fz = mm.nodeMass[i] * a[2];
      lump.loads.push_back(ld);
    }
    Result rs = solve(span), rl = solve(lump);
    double us = 0.0, rsMax = 0.0;
    for (double v : rl.displacements) us = std::max(us, std::fabs(v));
    for (double v : rl.reactions) rsMax = std::max(rsMax, std::fabs(v));
    check_true(us > 0.0, "(5) the self-weight moves the truss");
    for (std::size_t k = 0; k < rs.displacements.size(); ++k) {
      check_near(rs.displacements[k], rl.displacements[k], 1e-9 * us,
                 "(5) bar: span-load displacements == lumped");
      check_near(rs.reactions[k], rl.reactions[k], 1e-9 * rsMax,
                 "(5) bar: span-load reactions == lumped");
    }
  }

  // ---- (6) cantilever: the span load gets qL^4/8EI, the lump does not ------
  {
    const double Lc = 2000.0, Iy = 4.0e5, E = 68000.0;
    Model m;
    m.nodes = {{1, 0, 0, 0}, {2, Lc, 0, 0}};
    m.sections = {Section{0, A, Iy, 3.0e5, 6e5, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = E; mat.nu = 0.33; mat.density = d;
    m.materials = {mat};
    Member mem; mem.id = 1; mem.fromNode = 1; mem.toNode = 2; mem.section = 0; mem.material = 0;
    m.members = {mem};
    BoundaryCondition bc; bc.node = 1; bc.fixed = {true, true, true, true, true, true};
    m.bcs = {bc};
    // Default triad on an X member: local y = +Z, local z = -Y, so gravity
    // along -Y bends about local y (Iy).
    const std::array<double, 3> a = {0.0, -units::g0, 0.0};
    const double q = d * A * units::g0;  // N/mm
    Model span = m;
    span.memberLoads = selfWeightMemberLoads(m, a);
    Result rs = solve(span);
    DofMap dm(span);
    const double tipSpan = rs.displacements[dm.dof(2, 1)];
    check_rel(tipSpan, -q * std::pow(Lc, 4) / (8.0 * E * Iy), 1e-9,
              "(6) cantilever self-weight tip = -qL^4/8EI through the span load");
    check_rel(rs.reactions[dm.dof(1, 5)], q * Lc * Lc / 2.0, 1e-9,
              "(6) root moment = qL^2/2");
    Model lump = m;
    MassModel mm = buildMassModel(m);
    NodalLoad ld; ld.node = 2; ld.Fy = mm.at(2) * a[1];
    lump.loads = {ld};
    const double tipLump = solve(lump).displacements[dm.dof(2, 1)];
    check_rel(tipLump / tipSpan, 8.0 / 6.0, 1e-9,
              "(6) the half-and-half lump overstates the tip by 4/3 (why it was replaced)");
  }

  return finish("test_mass_model");
}
