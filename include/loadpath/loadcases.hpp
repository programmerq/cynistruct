#ifndef LOADPATH_LOADCASES_HPP
#define LOADPATH_LOADCASES_HPP

// loadcases.hpp — the three standard spaceframe stiffness load cases, applied by
// GEOMETRY so they work on any model (they pick support/load nodes from
// coordinate extremes, unless the deck names them under `case_points:`). Decision logic lives here
// in a unit-tested header; main() is thin wiring (AGENTS.md host-main rule).
//
// @design 2026-07-20 — cases, with the classic chassis-engineering definitions:
//   Bending  — simply supported at both axle lines (the min-X / max-X floor
//              nodes), symmetric vertical load at the mid-wheelbase floor nodes.
//              Stiffness = applied load / mid deflection  [N/mm].
//   Torsion  — rear axle floor nodes clamped, an equal-and-opposite vertical
//              couple across the front axle floor nodes. Torsional stiffness =
//              (F * distance between the loaded nodes) / twist  [N.m/deg].
//   Point    — a jacking / anchor point load (downward Fz) at one side floor
//              node near mid-wheelbase, axles simply supported. Stiffness =
//              load / local deflection  [N/mm].
//
// Global axes as the cases assume them: X fore/aft (+rear), Y +right, Z +up, mm.

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/case_checks.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/units.hpp"

namespace loadpath {

// The classic three stiffness cases plus the scenario / crash-analog cases
// (scenario_cases.hpp). Accel/Brake/Corner/Bump are inertial g-field cases;
// Frontal and RoofCrush are equivalent-static crash ANALOGS — see
// loadpath/docs/scenario_load_cases.md for the honesty caveats on each.
enum class LoadCase {
  Bending, Torsion, Point,
  Accel, Brake, Corner, Bump,   // inertial g-field cases
  Frontal, RoofCrush            // crash analogs (equivalent-static / quasi-static)
};

// Short lowercase name for a case (the CLI --case token; also the SVG caption).
inline const char* loadCaseName(LoadCase c) {
  switch (c) {
    case LoadCase::Bending:   return "bending";
    case LoadCase::Torsion:   return "torsion";
    case LoadCase::Point:     return "point";
    case LoadCase::Accel:     return "accel";
    case LoadCase::Brake:     return "brake";
    case LoadCase::Corner:    return "corner";
    case LoadCase::Bump:      return "bump";
    case LoadCase::Frontal:   return "frontal";
    case LoadCase::RoofCrush: return "roofcrush";
  }
  return "case";
}

// Inverse of loadCaseName. Returns false on an unknown token.
inline bool parseLoadCaseName(const std::string& name, LoadCase& out) {
  for (LoadCase c : {LoadCase::Bending, LoadCase::Torsion, LoadCase::Point,
                     LoadCase::Accel, LoadCase::Brake, LoadCase::Corner,
                     LoadCase::Bump, LoadCase::Frontal, LoadCase::RoofCrush}) {
    if (name == loadCaseName(c)) {
      out = c;
      return true;
    }
  }
  return false;
}

struct CaseResult {
  LoadCase kind;
  Result result;          // the underlying solve
  Model model;            // the model actually solved (with case bcs+loads)
  double appliedLoad;     // N — total downward load (bending/point) or couple arm force (torsion)
  double deflection;      // mm — representative (signed; downward negative)
  double twistDeg;        // deg — torsion only (0 otherwise)
  double stiffness;       // N/mm (bending/point) or N.m/deg (torsion)
  std::string stiffnessUnit;
  std::string description;
  std::vector<NodeId> supportNodes;
  std::vector<NodeId> loadNodes;

  // ---- scenario / crash-analog extras (0/empty for the classic cases) ------
  double gMagnitude = 0.0;                          // g (accel/brake/corner/bump/frontal)
  std::array<double, 3> gDir = {{0.0, 0.0, 0.0}};   // unit direction of the g-field
  double totalMassTonne = 0.0;                      // Σ nodal mass (tonne)
  double totalInertialForce = 0.0;                  // N, |Σ m_i * g_mag * g0|
  std::array<double, 3> reactionForceSum = {{0.0, 0.0, 0.0}};  // N, Σ reactions
  double peakDeflection = 0.0;                       // mm, max |nodal translation|
  NodeId peakNode = -1;                              // node of the peak deflection
  std::array<double, 3> platenNormal = {{0.0, 0.0, 0.0}};  // roofcrush platen unit normal
  double swr = 0.0;                                  // roofcrush strength-to-weight target
  double swrSlope = 0.0;                             // roofcrush elastic (F/W)/mm slope [1/mm]
  std::string supportLabel;                          // human support description (SVG/report)
};

// The ModelDoc a report must be given for a solved case: the deck's labels with
// the model that was ACTUALLY solved. A case copies the deck and adds its own
// supports and loads, so reporting against the base deck showed an applied-load
// total of zero next to real reactions — the report's own equilibrium pair never
// balanced on any CLI run. Node and member order are preserved by the copy, so
// the id-indexed label tables still resolve. @design 2026-07-29.
inline ModelDoc caseDoc(const ModelDoc& doc, const CaseResult& cr) {
  ModelDoc d = doc;
  d.model = cr.model;
  return d;
}

namespace detail_lc {

inline double minCoord(const Model& m, int axis) {
  double v = std::numeric_limits<double>::infinity();
  for (const Node& n : m.nodes) {
    double c = (axis == 0) ? n.x : (axis == 1) ? n.y : n.z;
    v = std::min(v, c);
  }
  return v;
}
inline double maxCoord(const Model& m, int axis) {
  double v = -std::numeric_limits<double>::infinity();
  for (const Node& n : m.nodes) {
    double c = (axis == 0) ? n.x : (axis == 1) ? n.y : n.z;
    v = std::max(v, c);
  }
  return v;
}
inline bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

// Floor nodes = nodes at (near) the minimum Z.
inline std::vector<NodeId> floorNodes(const Model& m, double tol) {
  const double zmin = minCoord(m, 2);
  std::vector<NodeId> out;
  for (const Node& n : m.nodes)
    if (near(n.z, zmin, tol)) out.push_back(n.id);
  return out;
}

// The floor node nearest a target X on a given side (side: -1 left/minY,
// +1 right/maxY). Throws if the frame has no floor node.
inline NodeId floorNodeNear(const Model& m, double targetX, int side, double tol) {
  const double zmin = minCoord(m, 2);
  const double ytarget = (side < 0) ? minCoord(m, 1) : maxCoord(m, 1);
  NodeId best = -1;
  double bestScore = std::numeric_limits<double>::infinity();
  for (const Node& n : m.nodes) {
    if (!near(n.z, zmin, tol)) continue;
    if (!near(n.y, ytarget, 0.5 * (maxCoord(m, 1) - minCoord(m, 1)) + tol)) continue;
    // prefer same side, then nearest X
    const double sideMiss = std::fabs(n.y - ytarget);
    const double score = std::fabs(n.x - targetX) + 10.0 * sideMiss;
    if (score < bestScore) { bestScore = score; best = n.id; }
  }
  if (best < 0) throw std::runtime_error("loadcases: no floor node found");
  return best;
}

inline const Node& node(const Model& m, NodeId id) {
  for (const Node& n : m.nodes) if (n.id == id) return n;
  throw std::runtime_error("loadcases: bad node id");
}

// Compact number for human-facing descriptions (no trailing zeros).
inline std::string num(double v) {
  std::ostringstream o; o.precision(6); o << v; return o.str();
}

inline void fixDofs(Model& m, NodeId node, std::array<bool, 6> f) {
  BoundaryCondition bc; bc.node = node; bc.fixed = f;
  m.bcs.push_back(bc);
}

}  // namespace detail_lc

// Build + solve one load case. `load` is the total applied load magnitude (N).
// `refuse` = false skips the result checks (never the point checks), for a
// caller such as --diagnose that wants to describe a bad model.
inline CaseResult runCase(const ModelDoc& doc, LoadCase which, double load,
                          bool refuse = true) {
  using namespace detail_lc;
  requireBareDeck(doc);
  const Model& base = doc.model;
  const double span = std::max(maxCoord(base, 0) - minCoord(base, 0), 1.0);
  const double tol = 1e-3 * span + 1e-6;
  const double xF = minCoord(base, 0), xR = maxCoord(base, 0);
  const double xMid = 0.5 * (xF + xR);

  CaseResult cr;
  cr.kind = which;
  Model m = base;  // working copy — we add case bcs + loads

  if (which == LoadCase::Bending || which == LoadCase::Point) {
    // Simply-supported at the four axle-line floor corners.
    const NodeId FL = casePoint(doc, "front_left", [&] { return floorNodeNear(base, xF, -1, tol); });
    const NodeId FR = casePoint(doc, "front_right", [&] { return floorNodeNear(base, xF, +1, tol); });
    const NodeId RL = casePoint(doc, "rear_left", [&] { return floorNodeNear(base, xR, -1, tol); });
    const NodeId RR = casePoint(doc, "rear_right", [&] { return floorNodeNear(base, xR, +1, tol); });
    // Statically-stable 3-2-1 support set. The in-plane (XY) constraints MUST
    // sit at nodes with different X — a uy at FL and FR (same X) is redundant
    // and leaves yaw (rotation about Z) free, i.e. a mechanism. So the second
    // uy goes on a REAR node (RL) to lock yaw. uz at all four corners removes
    // vertical translation + roll + pitch. @design 2026-07-20.
    fixDofs(m, FL, {true, true, true, false, false, false});    // ux,uy,uz
    fixDofs(m, FR, {false, false, true, false, false, false});  // uz
    fixDofs(m, RL, {false, true, true, false, false, false});   // uy,uz (locks yaw)
    fixDofs(m, RR, {false, false, true, false, false, false});  // uz
    cr.supportNodes = {FL, FR, RL, RR};

    if (which == LoadCase::Bending) {
      const NodeId ML = casePoint(doc, "mid_left", [&] { return floorNodeNear(base, xMid, -1, tol); });
      const NodeId MR = casePoint(doc, "mid_right", [&] { return floorNodeNear(base, xMid, +1, tol); });
      requireDistinct(doc, {{"front_left", FL}, {"front_right", FR}, {"rear_left", RL},
                            {"rear_right", RR}, {"mid_left", ML}, {"mid_right", MR}});
      NodalLoad a; a.node = ML; a.Fz = -0.5 * load;
      NodalLoad b; b.node = MR; b.Fz = -0.5 * load;
      m.loads.push_back(a); m.loads.push_back(b);
      cr.loadNodes = {ML, MR};
      cr.appliedLoad = load;
      cr.stiffnessUnit = "N/mm";
      cr.description = "Global bending: vertical " + num(load) +
                       " N at mid-wheelbase, simply supported at axles";
    } else {  // Point (jacking / anchor) — one side floor node near mid.
      const NodeId J = casePoint(doc, "jack", [&] { return floorNodeNear(base, xMid, -1, tol); });
      requireDistinct(doc, {{"front_left", FL}, {"front_right", FR}, {"rear_left", RL},
                            {"rear_right", RR}, {"jack", J}});
      NodalLoad a; a.node = J; a.Fz = -load;
      m.loads.push_back(a);
      cr.loadNodes = {J};
      cr.appliedLoad = load;
      cr.stiffnessUnit = "N/mm";
      cr.description = "Point/jacking load: vertical " + num(load) +
                       " N at a mid side floor node";
    }

    cr.result = solve(m);
    if (refuse) requireTrustworthy(doc, m, cr.result);
    cr.model = m;
    // Representative deflection = mean uz of loaded nodes (downward negative).
    DofMap dm(m);
    double sum = 0.0;
    for (NodeId ln : cr.loadNodes) sum += cr.result.displacements[dm.dof(ln, 2)];
    cr.deflection = sum / static_cast<double>(cr.loadNodes.size());
    cr.twistDeg = 0.0;
    if (refuse) requireMoved(cr.deflection, "deflection at the loaded nodes");
    cr.stiffness = load / std::fabs(cr.deflection);
  } else {  // Torsion
    // Rear axle clamped (both rear floor corners encastre) — removes all
    // rigid-body modes; front axle free to twist.
    const NodeId RL = casePoint(doc, "rear_left", [&] { return floorNodeNear(base, xR, -1, tol); });
    const NodeId RR = casePoint(doc, "rear_right", [&] { return floorNodeNear(base, xR, +1, tol); });
    fixDofs(m, RL, {true, true, true, true, true, true});
    fixDofs(m, RR, {true, true, true, true, true, true});
    cr.supportNodes = {RL, RR};

    const NodeId FL = casePoint(doc, "front_left", [&] { return floorNodeNear(base, xF, -1, tol); });
    const NodeId FR = casePoint(doc, "front_right", [&] { return floorNodeNear(base, xF, +1, tol); });
    requireDistinct(doc, {{"front_left", FL}, {"front_right", FR}, {"rear_left", RL},
                          {"rear_right", RR}});
    NodalLoad a; a.node = FL; a.Fz = +load;   // up on the left
    NodalLoad b; b.node = FR; b.Fz = -load;   // down on the right
    m.loads.push_back(a); m.loads.push_back(b);
    cr.loadNodes = {FL, FR};
    cr.appliedLoad = load;

    cr.result = solve(m);
    if (refuse) requireTrustworthy(doc, m, cr.result);
    cr.model = m;
    DofMap dm(m);
    const double uzL = cr.result.displacements[dm.dof(FL, 2)];
    const double uzR = cr.result.displacements[dm.dof(FR, 2)];
    const double dY = std::fabs(node(base, FR).y - node(base, FL).y);
    const double twistRad = (uzL - uzR) / dY;           // small-angle twist
    cr.twistDeg = twistRad * 180.0 / units::pi;
    cr.deflection = 0.5 * (uzL - uzR);                  // half the tip separation
    if (refuse) requireMoved(cr.twistDeg, "twist");
    // The couple's arm is the distance between the two loaded nodes, not the
    // model's full width: bodywork outboard of the axle nodes carries no load.
    const double torqueNmm = load * dY;                 // applied couple
    const double torqueNm = torqueNmm / 1000.0;
    cr.stiffness = torqueNm / std::fabs(cr.twistDeg);   // N.m per degree
    cr.stiffnessUnit = "N.m/deg";
    cr.description = "Global torsion: +/-" + num(load) +
                     " N couple at the front axle, rear axle clamped";
  }

  return cr;
}

}  // namespace loadpath

#endif  // LOADPATH_LOADCASES_HPP
