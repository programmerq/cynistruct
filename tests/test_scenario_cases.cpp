// test_scenario_cases — the inertial g-field + crash-analog cases, driven
// through the REAL solver (runScenario -> solve).
//
// @design 2026-07-20 — asserts:
//   * inertial equilibrium: for accel/brake/corner/bump on the 2-door, the
//     total applied inertial force = (Σ m_i)*g_mag*g0 in the load direction, and
//     globalWrench(reactions) + globalWrench(applied) == 0 in ALL SIX components;
//   * a single-mass toy frame gives reaction = -m*g exactly (F = m*g);
//   * frontal: finite deflection, the front rails carry the dominant (compressive)
//     axial as the mass funnels into the barrier;
//   * roofcrush: finite roof deflection, the A-pillars carry load, and the platen
//     vector has the FMVSS 216a 5deg pitch / 25deg roll components.

#include <array>
#include <cmath>
#include <string>

#include "loadpath/assembly.hpp"
#include "loadpath/frame_gen.hpp"
#include "loadpath/mass_model.hpp"
#include "loadpath/report.hpp"
#include "loadpath/scenario_cases.hpp"
#include "loadpath/units.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  ModelDoc doc = generate2door();
  const MassModel mass = buildMassModel(doc.model);
  const double g0 = units::g0;

  // ---- inertial equilibrium for each g-field case -----------------------
  struct Case { LoadCase lc; const char* name; int axis; double sign; double g; };
  const Case cases[] = {
      {LoadCase::Accel,  "accel",  0, +1.0, 1.0},
      {LoadCase::Brake,  "brake",  0, -1.0, 1.0},
      {LoadCase::Corner, "corner", 1, +1.0, 1.0},
      {LoadCase::Bump,   "bump",   2, +1.0, 2.0},
  };
  const char* comp[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
  for (const Case& c : cases) {
    CaseResult cr = runScenario(doc, c.lc, ScenarioParams{});  // per-case default g
    const double Fexp = mass.total() * c.g * g0;  // (Σ m)*g_mag*g0

    check_rel(cr.gMagnitude, c.g, 1e-12, std::string(c.name) + ": default g");
    check_rel(cr.totalInertialForce, Fexp, 1e-9,
              std::string(c.name) + ": total inertial force = (Sum m)*g*g0");
    // reaction sum in the load axis == -total inertial force (opposes applied).
    check_rel(cr.reactionForceSum[c.axis], -c.sign * Fexp, 1e-6,
              std::string(c.name) + ": reaction sum = -total inertial force");
    check_true(std::isfinite(cr.peakDeflection) && cr.peakDeflection > 0.0,
               std::string(c.name) + ": finite nonzero peak deflection");

    // full 6-component wrench balance (forces AND lever-arm moments).
    DofMap dm(cr.model);
    Vector applied = assembleLoads(cr.model, dm);
    auto wR = globalWrench(cr.model, cr.result.reactions);
    auto wA = globalWrench(cr.model, applied);
    const double lever = 6000.0;  // mm, model extent scale
    for (int k = 0; k < 6; ++k) {
      const double tol = 1e-6 * (Fexp * (k < 3 ? 1.0 : lever)) + 1e-4;
      check_near(wR[k] + wA[k], 0.0, tol,
                 std::string(c.name) + " equilibrium " + comp[k]);
    }
  }

  // ---- single-mass toy: reaction = -m*g exactly -------------------------
  {
    // A flat 4-node rectangle (so runScenario's floor-corner picks resolve),
    // members around the rim, NO material density (=> no self-weight), and ONE
    // 100 kg point mass at the front-left corner. Under accel (+X, 1 g) the only
    // inertial force is m*g0 at that corner; with the four tire patches pinned
    // in translation it reacts entirely there.
    Model m;
    m.nodes = {{0, 0, -500, 0}, {1, 0, 500, 0}, {2, 2000, -500, 0}, {3, 2000, 500, 0}};
    m.sections = {Section{0, 500.0, 4e5, 4e5, 8e5, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 68000.0; mat.nu = 0.33;  // density unset
    m.materials = {mat};
    auto mem = [](int id, int a, int b) {
      Member x; x.id = id; x.fromNode = a; x.toNode = b; x.section = 0; x.material = 0; return x;
    };
    m.members = {mem(0, 0, 1), mem(1, 2, 3), mem(2, 0, 2), mem(3, 1, 3), mem(4, 0, 3)};
    PointMass pm; pm.node = 0; pm.mass = 100.0 * units::kg_to_tonne;  // 100 kg
    m.masses = {pm};
    ModelDoc td; td.model = m;
    td.nodeLabel = {"A", "B", "C", "D"};

    CaseResult cr = runScenario(td, LoadCase::Accel, ScenarioParams{1.0, -1.0});
    const double Fexp = 0.1 * g0;  // 0.1 tonne * 9810 = 981 N
    check_rel(cr.totalInertialForce, Fexp, 1e-12, "toy: F = m*g = 981 N");
    check_rel(cr.reactionForceSum[0], -Fexp, 1e-9, "toy: reaction sum X = -m*g");
    // the reaction concentrates at the loaded, fully-translationally-pinned node A.
    DofMap dm(cr.model);
    check_rel(cr.result.reactions[dm.dof(0, 0)], -Fexp, 1e-6, "toy: node A reacts -m*g in X");
  }

  // ---- frontal: front rails carry the dominant (compressive) axial ------
  {
    CaseResult cr = runScenario(doc, LoadCase::Frontal, ScenarioParams{});
    check_rel(cr.gMagnitude, 30.0, 1e-12, "frontal default 30 g");
    check_true(std::isfinite(cr.peakDeflection) && cr.peakDeflection > 0.0,
               "frontal: finite nonzero deflection");
    // reaction reacts the whole forward (-X) inertial force at the front barrier.
    check_rel(cr.reactionForceSum[0], cr.totalInertialForce, 1e-6,
              "frontal: reaction sum X = +total (reacts -X load)");

    auto lps = memberLoadPaths(doc, cr.result);
    const MemberLoadPath* peak = nullptr;
    for (const auto& lp : lps)
      if (!peak || std::fabs(lp.axialTension) > std::fabs(peak->axialTension)) peak = &lp;
    check_true(peak != nullptr, "frontal: found a peak member");
    const bool frontRail = peak && (peak->label == "railL_f" || peak->label == "railR_f");
    check_true(frontRail, "frontal: dominant axial is a FRONT rail (railL_f/railR_f)");
    check_true(peak && peak->axialTension < 0.0,
               "frontal: front rail is in COMPRESSION (mass into barrier)");
  }

  // ---- roofcrush: finite roof deflection, pillars load, platen 5/25 -----
  {
    CaseResult cr = runScenario(doc, LoadCase::RoofCrush, ScenarioParams{});
    check_rel(cr.swr, 3.0, 1e-12, "roofcrush default SWR 3.0");
    // weight = own model mass * g0; platen force = SWR * weight.
    const double W = mass.total() * g0;
    check_rel(cr.appliedLoad, 3.0 * W, 1e-6, "roofcrush platen force = SWR*weight");
    check_true(std::isfinite(cr.peakDeflection) && cr.peakDeflection > 0.0,
               "roofcrush: finite nonzero roof deflection");
    check_true(std::isfinite(cr.swrSlope) && cr.swrSlope > 0.0,
               "roofcrush: positive elastic SWR/mm slope");

    // platen unit normal has the FMVSS 216a components.
    const double pitch = 5.0 * units::pi / 180.0, roll = 25.0 * units::pi / 180.0;
    check_rel(cr.platenNormal[0], std::sin(pitch) * std::cos(roll), 1e-9, "platen nx = sin5 cos25");
    // 49 CFR 571.216a S7.3(a): the platen's long axis runs forward (-X) and 5 deg DOWN. It lies
    // in the face, so the push is square to it. Demonstrated failing 2027-01-01: nx negated.
    check_near(-std::cos(pitch) * cr.platenNormal[0] - std::sin(pitch) * cr.platenNormal[2], 0.0, 1e-12,
               "platen pushes square to an axis that is low at the front");
    check_rel(cr.platenNormal[1], std::sin(roll), 1e-9, "platen ny = sin25 (25deg roll)");
    check_rel(cr.platenNormal[2], -std::cos(pitch) * std::cos(roll), 1e-9, "platen nz = -cos5 cos25");
    const double nmag = std::sqrt(cr.platenNormal[0] * cr.platenNormal[0] +
                                  cr.platenNormal[1] * cr.platenNormal[1] +
                                  cr.platenNormal[2] * cr.platenNormal[2]);
    check_rel(nmag, 1.0, 1e-12, "platen normal is a unit vector");

    // the A-pillars (front pillars, load node -> sills) carry nonzero axial.
    auto lps = memberLoadPaths(doc, cr.result);
    double pillarAxial = 0.0;
    for (const auto& lp : lps)
      if (lp.label == "A_pillL" || lp.label == "A_pillR")
        pillarAxial = std::max(pillarAxial, std::fabs(lp.axialTension));
    check_true(pillarAxial > 1.0, "roofcrush: A-pillars carry load down to the sills");
  }

  return finish("test_scenario_cases");
}
