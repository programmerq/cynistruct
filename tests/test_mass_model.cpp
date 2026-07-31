// test_mass_model — the lumped nodal-mass model (mass_model.hpp).
//
// @design 2026-07-20 — drives the REAL buildMassModel(): (1) a single member of
// known density/section/length gives member self-mass = density*A*L, lumped half
// to each end node; (2) an explicit point mass adds at its node and into the
// point total; (3) a member with no material density contributes no self-weight;
// (4) on the generic 2-door the totals equal the placeholder point masses plus
// the summed member self-weight.

#include <cmath>

#include "loadpath/frame_gen.hpp"
#include "loadpath/mass_model.hpp"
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
    ModelDoc doc = generate2door();
    MassModel mm = buildMassModel(doc.model);
    // frame_gen placeholder point masses: battery 360 + occupants 160 +
    // powertrain 150 + wheels 4*20 = 80 => 750 kg total.
    check_rel(mm.pointTotal, 0.750, 1e-9, "2-door point total = 0.750 tonne (750 kg)");
    check_true(mm.selfTotal > 0.0, "2-door has nonzero self-weight");
    check_rel(mm.total(), mm.pointTotal + mm.selfTotal, 1e-12, "total = point + self");
    // battery+occupant land on the two mid-floor nodes ML(id8)/MR(id9):
    // 180 (half battery) + 80 (occupant) = 260 kg point mass each, plus their
    // share of self-weight (so at() is at least the point contribution).
    check_true(mm.at(8) >= 0.260 - 1e-12, "ML >= 260 kg mid-cabin point mass");
    check_true(mm.at(9) >= 0.260 - 1e-12, "MR >= 260 kg mid-cabin point mass");
    check_true(mm.at(8) > mm.at(4), "mid-cabin node heavier than a rear wheel node");
  }

  return finish("test_mass_model");
}
