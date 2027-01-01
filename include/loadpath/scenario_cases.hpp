#ifndef LOADPATH_SCENARIO_CASES_HPP
#define LOADPATH_SCENARIO_CASES_HPP

// scenario_cases.hpp — the SCENARIO (inertial g-field) and CRASH-ANALOG load
// cases, built on the lumped nodal-mass model (mass_model.hpp) and solved
// through the REAL direct-stiffness solver. Decision logic lives here in a
// unit-tested header; main() stays thin wiring (AGENTS.md host-main rule).
//
// @design 2026-07-20 — all cases turn a mass distribution + an acceleration
// field into equivalent-static loads and solve the linear-elastic frame: point
// masses as NODAL FORCES F_i = m_i * (g_mag * g0) * dir, member self-weight as
// a uniform span load along each member (mass_model.hpp, @design 2026-10-17). That makes them load-path / stiffness probes,
// NOT crash simulations. The honesty ladder (see docs/scenario_load_cases.md):
//
//   accel/brake/corner/bump  — inertial g-field cases. A faithful equivalent-
//        static representation of steady vehicle acceleration; the elastic load
//        path is meaningful within the linear regime.
//   frontal                  — crash ANALOG. Equivalent-static ~30 g decel field
//        reacted at the front barrier. LINEAR-ELASTIC LOAD PATH ONLY — no
//        plasticity, no energy absorption, no large deflection, no pulse. Shows
//        where elastic load funnels (into the front rails), not crash outcome.
//   roofcrush                — FMVSS 216a platen analog. The standard IS quasi-
//        static, so the elastic load path down the pillars/rockers is meaningful,
//        but we do NOT capture plastic crush / true strength-to-weight ratio
//        (that needs nonlinear analysis + a physical test).
//
// Coordinate frame (model.hpp): X fore/aft (+ REARWARD, so forward = -X),
// Y +right, Z +up, mm.

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "loadpath/loadcases.hpp"   // LoadCase, CaseResult, detail_lc helpers
#include "loadpath/mass_model.hpp"
#include "loadpath/report.hpp"      // sumPerComponent
#include "loadpath/solver.hpp"
#include "loadpath/units.hpp"       // g0

namespace loadpath {

// Parameters for a scenario case. Sentinels (<0) select the per-case default.
struct ScenarioParams {
  double gMag = -1.0;  // g-field magnitude in g (accel/brake/corner/bump/frontal)
  double swr = -1.0;   // roofcrush strength-to-weight target (FMVSS 216a: 3.0)
};

// Per-case default g magnitude [g]. @design 2026-07-20 — real-world basis in
// docs/scenario_load_cases.md (NCAP ~35 mph / ~30 g; 1 g steady, 2 g bump).
inline double defaultScenarioG(LoadCase c) {
  switch (c) {
    case LoadCase::Accel:
    case LoadCase::Brake:
    case LoadCase::Corner:   return 1.0;
    case LoadCase::Bump:     return 2.0;
    case LoadCase::Frontal:  return 30.0;  // ~35 mph NCAP barrier pulse magnitude
    default:                 return 1.0;
  }
}

// Unit direction of the inertial g-field for each case, in the model frame.
// These are the d'Alembert (felt) inertial directions (see header note): a car
// accelerating forward (-X) throws its masses rearward (+X), etc.
inline std::array<double, 3> scenarioDir(LoadCase c) {
  switch (c) {
    case LoadCase::Accel:   return {{+1.0, 0.0, 0.0}};  // +X rearward
    case LoadCase::Brake:   return {{-1.0, 0.0, 0.0}};  // -X forward
    case LoadCase::Corner:  return {{0.0, +1.0, 0.0}};  // +Y outboard (right)
    case LoadCase::Bump:    return {{0.0, 0.0, +1.0}};  // +Z up
    case LoadCase::Frontal: return {{-1.0, 0.0, 0.0}};  // -X forward (into barrier)
    default:                return {{0.0, 0.0, -1.0}};
  }
}

// FMVSS 216a platen unit normal (the direction the platen pushes into the roof).
// Start straight down (0,0,-1); ROLL about +X (longitudinal) by rollDeg toward
// +Y, then PITCH about Y (lateral) by pitchDeg so the platen's FRONT edge is the
// low one (S7.3(a)). A plate low at the front faces down and back, so it pushes
// the roof REARWARD, +X. Rotation algebra gives, exactly:
//     n = (  sin(pitch)cos(roll),  sin(roll),  -cos(pitch)cos(roll) )
// which is a unit vector (rotations preserve norm). FMVSS 216a: pitch 5°, roll
// 25°. @design 2026-07-20; @source (49 CFR 571.216a S7.3, S7.5). @design 2027-01-01:
// the sign of X, which pushed the roof forward until then.
inline std::array<double, 3> platenNormalFMVSS216(double pitchDeg = 5.0,
                                                  double rollDeg = 25.0) {
  const double p = pitchDeg * units::pi / 180.0;
  const double r = rollDeg * units::pi / 180.0;
  return {{std::sin(p) * std::cos(r), std::sin(r), -std::cos(p) * std::cos(r)}};
}

namespace detail_scn {

// Node with z at (near) the model's max Z, nearest a target X on a given side
// (side -1 = minY/left, +1 = maxY/right) — the roof-rail / A-pillar-top pick.
inline NodeId roofNodeNear(const Model& m, double targetX, int side, double tol) {
  using detail_lc::minCoord;
  using detail_lc::maxCoord;
  using detail_lc::near;
  const double zmax = maxCoord(m, 2);
  const double ytarget = (side < 0) ? minCoord(m, 1) : maxCoord(m, 1);
  NodeId best = -1;
  double bestScore = std::numeric_limits<double>::infinity();
  for (const Node& n : m.nodes) {
    if (!near(n.z, zmax, tol)) continue;
    const double sideMiss = std::fabs(n.y - ytarget);
    const double score = std::fabs(n.x - targetX) + 10.0 * sideMiss;
    if (score < bestScore) { bestScore = score; best = n.id; }
  }
  if (best < 0) throw std::runtime_error("scenario: no roof node found");
  return best;
}

// Peak nodal translation magnitude over `which` node ids (empty => all nodes).
// Returns {peakNode, peakMagnitude, signedProjectionOntoDir}.
struct PeakDefl { NodeId node; double mag; double signed_proj; };
inline PeakDefl peakDeflection(const Model& m, const Result& r,
                               const std::array<double, 3>& dir,
                               const std::vector<NodeId>& which) {
  DofMap dm(m);
  PeakDefl pk{-1, 0.0, 0.0};
  auto consider = [&](NodeId id) {
    const std::size_t b = dm.dof(id, 0);
    const double ux = r.displacements[b + 0];
    const double uy = r.displacements[b + 1];
    const double uz = r.displacements[b + 2];
    const double mag = std::sqrt(ux * ux + uy * uy + uz * uz);
    if (mag > pk.mag) {
      pk.mag = mag; pk.node = id;
      pk.signed_proj = ux * dir[0] + uy * dir[1] + uz * dir[2];
    }
  };
  if (which.empty())
    for (const Node& n : m.nodes) consider(n.id);
  else
    for (NodeId id : which) consider(id);
  return pk;
}

}  // namespace detail_scn

// Build + solve one scenario / crash-analog case.
inline CaseResult runScenario(const ModelDoc& doc, LoadCase which,
                              ScenarioParams sp = ScenarioParams(),
                              bool refuse = true) {
  using namespace detail_lc;
  requireBareDeck(doc);
  const Model& base = doc.model;
  const double span = std::max(maxCoord(base, 0) - minCoord(base, 0), 1.0);
  const double tol = 1e-3 * span + 1e-6;
  const double xF = minCoord(base, 0), xR = maxCoord(base, 0);

  // tire-patch (floor) corner nodes — the vehicle's ground interface.
  const NodeId FL = casePoint(doc, "front_left", [&] { return floorNodeNear(base, xF, -1, tol); });
  const NodeId FR = casePoint(doc, "front_right", [&] { return floorNodeNear(base, xF, +1, tol); });
  const NodeId RL = casePoint(doc, "rear_left", [&] { return floorNodeNear(base, xR, -1, tol); });
  const NodeId RR = casePoint(doc, "rear_right", [&] { return floorNodeNear(base, xR, +1, tol); });

  requireDistinct(doc, {{"front_left", FL}, {"front_right", FR}, {"rear_left", RL},
                        {"rear_right", RR}});

  const MassModel mass = buildMassModel(base);
  if (!(mass.total() > 0.0))
    throw std::runtime_error(
        "load case: this case loads the model through its mass, and the deck has none "
        "(no masses: and no material density)");
  const double g0 = units::g0;

  CaseResult cr;
  cr.kind = which;
  cr.totalMassTonne = mass.total();
  Model m = base;  // working copy — we add case bcs + loads

  if (which == LoadCase::RoofCrush) {
    // --- FMVSS 216a roof-crush ANALOG -------------------------------------
    // Vehicle rigidly held at the four floor sills (encastre) — the rigid test
    // buck; platen pushes into the FRONT roof rail / A-pillar tops.
    fixDofs(m, FL, {true, true, true, true, true, true});
    fixDofs(m, FR, {true, true, true, true, true, true});
    fixDofs(m, RL, {true, true, true, true, true, true});
    fixDofs(m, RR, {true, true, true, true, true, true});
    cr.supportNodes = {FL, FR, RL, RR};
    cr.supportLabel = "four sills fully clamped (rigid buck)";

    const NodeId TFL = casePoint(
        doc, "roof_left", [&] { return detail_scn::roofNodeNear(base, xF, -1, tol); });
    const NodeId TFR = casePoint(
        doc, "roof_right", [&] { return detail_scn::roofNodeNear(base, xF, +1, tol); });

    requireDistinct(doc, {{"front_left", FL}, {"front_right", FR}, {"rear_left", RL},
                          {"rear_right", RR}, {"roof_left", TFL}, {"roof_right", TFR}});

    const double swr = (sp.swr > 0.0) ? sp.swr : 3.0;
    const double W = mass.total() * g0;   // vehicle weight from its OWN mass [N]
    const double F = swr * W;             // platen force magnitude [N]
    const auto n = platenNormalFMVSS216(5.0, 25.0);

    // Split the platen resultant across the two front roof nodes.
    for (NodeId rid : {TFL, TFR}) {
      NodalLoad ld; ld.node = rid;
      ld.Fx = 0.5 * F * n[0];
      ld.Fy = 0.5 * F * n[1];
      ld.Fz = 0.5 * F * n[2];
      m.loads.push_back(ld);
    }
    cr.loadNodes = {TFL, TFR};

    cr.result = solve(m);
    if (refuse) requireTrustworthy(doc, m, cr.result);
    cr.model = m;

    cr.swr = swr;
    cr.platenNormal = n;
    cr.appliedLoad = F;
    auto pk = detail_scn::peakDeflection(m, cr.result, n, cr.loadNodes);
    cr.peakDeflection = pk.mag;
    cr.peakNode = pk.node;
    cr.deflection = pk.signed_proj;  // along the platen normal
    cr.stiffness = (pk.mag > 0.0) ? F / pk.mag : 0.0;
    cr.stiffnessUnit = "N/mm";
    // Elastic strength-to-weight slope: SWR accrued per mm of platen travel.
    cr.swrSlope = (pk.mag > 0.0) ? (F / W) / pk.mag : 0.0;
    auto rs = sumPerComponent(cr.result.reactions, m.nodes.size());
    cr.reactionForceSum = {{rs[0], rs[1], rs[2]}};
    cr.description =
        "FMVSS 216a roof-crush ANALOG (elastic): platen SWR " + num(swr) +
        " x weight " + num(W) + " N = " + num(F) +
        " N at 5deg/25deg on the front roof rail — ELASTIC LOAD PATH ONLY";
    return cr;
  }

  // --- inertial g-field cases + frontal crash analog ----------------------
  const double gMag = (sp.gMag > 0.0) ? sp.gMag : defaultScenarioG(which);
  const std::array<double, 3> dir = scenarioDir(which);

  if (which == LoadCase::Frontal) {
    // React at the FRONT barrier: front sills pinned in all translations, rear
    // sills hold vertical only (to arrest pitch about the front axle without
    // reacting the longitudinal load — that funnels forward into the front
    // rails). @design 2026-07-20; see docs/scenario_load_cases.md on why the
    // barrier reaction (front), not a rear reaction, is what exercises the
    // front-rail load path.
    fixDofs(m, FL, {true, true, true, false, false, false});
    fixDofs(m, FR, {true, true, true, false, false, false});
    fixDofs(m, RL, {false, false, true, false, false, false});
    fixDofs(m, RR, {false, false, true, false, false, false});
    cr.supportNodes = {FL, FR, RL, RR};
    cr.supportLabel = "front barrier: front sills pinned, rear sills vertical";
  } else {
    // Steady inertial cases: all four tire patches grip (pinned translations,
    // rotations free). Indeterminate, symmetric, physical; the reaction SUM
    // still equals the total inertial force by global equilibrium.
    for (NodeId sid : {FL, FR, RL, RR})
      fixDofs(m, sid, {true, true, true, false, false, false});
    cr.supportNodes = {FL, FR, RL, RR};
    cr.supportLabel = "four tire patches pinned (translations)";
  }

  // Equivalent-static g-field: point masses as nodal forces F_i = m_i * (g_mag
  // * g0) * dir; member self-weight as a uniform span load on each member, so
  // its consistent end moments are not dropped. loadNodes lists every node
  // carrying lumped mass of either kind, as the field's footprint.
  const double accel = gMag * g0;  // mm/s^2
  std::vector<NodeId> loaded;
  for (std::size_t i = 0; i < mass.nodeIds.size(); ++i) {
    if (mass.nodeMass[i] <= 0.0) continue;
    loaded.push_back(mass.nodeIds[i]);
    const double mi = mass.nodePointMass[i];
    if (mi <= 0.0) continue;
    NodalLoad ld; ld.node = mass.nodeIds[i];
    ld.Fx = mi * accel * dir[0];
    ld.Fy = mi * accel * dir[1];
    ld.Fz = mi * accel * dir[2];
    m.loads.push_back(ld);
  }
  for (const MemberLoad& ml :
       selfWeightMemberLoads(base, {accel * dir[0], accel * dir[1], accel * dir[2]}))
    m.memberLoads.push_back(ml);
  for (const ShellLoad& sl :
       selfWeightShellLoads(base, {accel * dir[0], accel * dir[1], accel * dir[2]}))
    m.shellLoads.push_back(sl);
  cr.loadNodes = loaded;

  cr.result = solve(m);
  if (refuse) requireTrustworthy(doc, m, cr.result);
  cr.model = m;

  cr.gMagnitude = gMag;
  cr.gDir = dir;
  cr.totalInertialForce = mass.total() * accel;  // N (magnitude; dir is unit)
  cr.appliedLoad = cr.totalInertialForce;
  auto rs = sumPerComponent(cr.result.reactions, m.nodes.size());
  cr.reactionForceSum = {{rs[0], rs[1], rs[2]}};

  auto pk = detail_scn::peakDeflection(m, cr.result, dir, {});
  cr.peakDeflection = pk.mag;
  cr.peakNode = pk.node;
  cr.deflection = pk.signed_proj;
  cr.stiffness = (pk.mag > 0.0) ? cr.totalInertialForce / pk.mag : 0.0;
  cr.stiffnessUnit = "N/mm";  // effective load / peak-deflection (not a mode)

  const char* dirStr =
      (which == LoadCase::Accel) ? "+X (rearward)"
      : (which == LoadCase::Brake) ? "-X (forward)"
      : (which == LoadCase::Corner) ? "+Y (outboard)"
      : (which == LoadCase::Bump) ? "+Z (up)"
      : "-X (forward, into barrier)";
  const bool analog = (which == LoadCase::Frontal);
  cr.description =
      std::string(analog ? "Frontal crash ANALOG (elastic): " : "Inertial ") +
      loadCaseName(which) + " " + num(gMag) + " g along " + dirStr +
      " on total mass " + num(mass.total() * 1000.0) + " kg = " +
      num(cr.totalInertialForce) + " N" +
      (analog ? " — ELASTIC LOAD PATH ONLY, not a crash sim" : "");
  return cr;
}

}  // namespace loadpath

#endif  // LOADPATH_SCENARIO_CASES_HPP
