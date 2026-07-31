#ifndef LOADPATH_FRAME_GEN_HPP
#define LOADPATH_FRAME_GEN_HPP

// frame_gen.hpp — a parameterized GENERIC 2-door spaceframe generator.
//
// @design 2026-07-20 — a deliberately GENERIC box-and-brace spaceframe. It
// exists so the solver has a realistic multi-member 3D frame to exercise
// (bending / torsion / point cases) and so the input-YAML + HTML pipeline has
// something to render. Every dimension, section and mass is a round
// order-of-magnitude figure chosen to be plausible for a small car; none is
// measured off any vehicle. This is a TEST FIXTURE and a demo, not a model of
// anything that exists.
//
// Topology: two transverse rings (front + rear), each a rectangle of four nodes
// (floor L/R, cantrail/roof L/R) closed by pillars; longitudinal floor rails
// (split by a mid-wheelbase cross member for load application) and roof rails;
// plus roof-plane and floor-plane X-bracing for torsional stiffness. Rigid
// (moment-carrying) joints throughout — v0's known simplification (README).

#include <cmath>
#include <string>
#include <vector>

#include "loadpath/model_io.hpp"

namespace loadpath {

// Generic 2-door frame parameters. Lengths in mm; alloy props in MPa. Defaults
// are round, plausible small-car figures — not measured off any vehicle.
struct FrameParams {
  double wheelbase = 2500.0;     // front-to-rear axle X distance
  double track = 1400.0;         // cross-car width (Y)
  double frontOverhang = 700.0;  // X ahead of the front axle line
  double rearOverhang = 700.0;   // X behind the rear axle line (reserved)
  double height = 1150.0;        // floor-to-cantrail (Z)

  // Main rail / pillar section — representative ~70x50x3 aluminium box
  // extrusion. @design 2026-07-20 — placeholder, order-of-magnitude only.
  double railA = 684.0, railIy = 2.0e5, railIz = 3.2e5, railJ = 3.8e5;
  // Brace / diagonal section — representative ~40x40x3 box extrusion.
  double braceA = 444.0, braceIy = 1.0e5, braceIz = 1.0e5, braceJ = 1.6e5;

  // Structural alloy — 6063-T6 extrusion (loadpath/data/alloys.yaml).
  // @inferred 2026-07-20 — see alloys.yaml source_note for citations.
  double E = 68000.0, nu = 0.33, G = 25600.0, yield = 214.0;
  double density = 2.700e-9;  // tonne/mm^3 (6063-T6, 2700 kg/m^3) — self-weight

  // GENERIC masses [kg] for the inertial / crash-analog cases: round stand-ins
  // so the scenario cases have a plausible mass distribution to react.
  // @design 2026-07-20. A battery on the mid-floor centreline, two occupants
  // mid-cabin, a powertrain at the front, a wheel at each corner. Override the
  // whole struct, or write your own deck, for anything real.
  double battery_kg = 360.0;      // split across the two mid-floor nodes
  double occupant_kg = 80.0;      // each, at the two mid-floor nodes
  double powertrain_kg = 150.0;   // split across the two front-floor nodes
  double wheel_kg = 20.0;         // each, at the four floor corners
};

// Build the generic 2-door spaceframe as a ModelDoc (bare frame: no supports or
// loads — those are applied per load case by loadcases.hpp). Node/member labels
// are human-meaningful and unique.
inline ModelDoc generate2door(const FrameParams& p = FrameParams()) {
  ModelDoc doc;
  Model& m = doc.model;

  // ---- materials --------------------------------------------------------
  Material ext; ext.id = 0; ext.E = p.E; ext.nu = p.nu; ext.G = p.G;
  ext.density = p.density;
  m.materials = {ext};
  doc.materialLabel = {"6063-t6"};
  doc.materialYield = {p.yield};

  // ---- sections ---------------------------------------------------------
  Section rail; rail.id = 0; rail.A = p.railA; rail.Iy = p.railIy;
  rail.Iz = p.railIz; rail.J = p.railJ;
  Section brace; brace.id = 1; brace.A = p.braceA; brace.Iy = p.braceIy;
  brace.Iz = p.braceIz; brace.J = p.braceJ;
  m.sections = {rail, brace};
  doc.sectionLabel = {"rail", "brace"};

  // ---- nodes ------------------------------------------------------------
  const double xF = p.frontOverhang;
  const double xR = p.frontOverhang + p.wheelbase;
  const double xM = p.frontOverhang + 0.5 * p.wheelbase;
  const double yL = -0.5 * p.track, yR = 0.5 * p.track;
  const double zH = p.height;

  struct NodeDef { const char* label; double x, y, z; };
  const std::vector<NodeDef> nd = {
      {"FL", xF, yL, 0.0}, {"FR", xF, yR, 0.0},        // 0,1 front floor
      {"FUL", xF, yL, zH}, {"FUR", xF, yR, zH},        // 2,3 front roof
      {"RL", xR, yL, 0.0}, {"RR", xR, yR, 0.0},        // 4,5 rear floor
      {"RUL", xR, yL, zH}, {"RUR", xR, yR, zH},        // 6,7 rear roof
      {"ML", xM, yL, 0.0}, {"MR", xM, yR, 0.0},        // 8,9 mid floor
  };
  for (std::size_t i = 0; i < nd.size(); ++i) {
    Node n; n.id = static_cast<NodeId>(i); n.x = nd[i].x; n.y = nd[i].y; n.z = nd[i].z;
    m.nodes.push_back(n);
    doc.nodeLabel.push_back(nd[i].label);
  }

  // ---- members ----------------------------------------------------------
  struct MemDef { const char* label; int from, to; int sec; };
  const std::vector<MemDef> md = {
      // front ring
      {"F_floor", 0, 1, 0}, {"F_roof", 2, 3, 0},
      {"A_pillL", 0, 2, 0}, {"A_pillR", 1, 3, 0},
      // rear ring
      {"R_floor", 4, 5, 0}, {"R_roof", 6, 7, 0},
      {"C_pillL", 4, 6, 0}, {"C_pillR", 5, 7, 0},
      // floor rails (split at mid)
      {"railL_f", 0, 8, 0}, {"railL_r", 8, 4, 0},
      {"railR_f", 1, 9, 0}, {"railR_r", 9, 5, 0},
      // roof rails
      {"roofL", 2, 6, 0}, {"roofR", 3, 7, 0},
      // mid floor cross member (load application)
      {"M_floor", 8, 9, 0},
      // roof-plane X-brace (torsion)
      {"roofX1", 2, 7, 1}, {"roofX2", 3, 6, 1},
      // floor-plane X-brace (torsion)
      {"floorX1", 0, 9, 1}, {"floorX2", 1, 8, 1},
      {"floorX3", 4, 9, 1}, {"floorX4", 5, 8, 1},
  };
  for (std::size_t i = 0; i < md.size(); ++i) {
    Member mem; mem.id = static_cast<MemberId>(i);
    mem.fromNode = md[i].from; mem.toNode = md[i].to;
    mem.section = md[i].sec; mem.material = 0;
    m.members.push_back(mem);
    doc.memberLabel.push_back(md[i].label);
  }

  // ---- placeholder point masses (node ids: FL0 FR1 FUL2 FUR3 RL4 RR5 RUL6
  //      RUR7 ML8 MR9) — generic. kg -> tonne via units.hpp. ------------------
  struct MassDef { NodeId node; double kg; const char* label; };
  const std::vector<MassDef> masses = {
      {8, 0.5 * p.battery_kg, "battery_pack_L"},
      {9, 0.5 * p.battery_kg, "battery_pack_R"},
      {8, p.occupant_kg, "occupant_L"},
      {9, p.occupant_kg, "occupant_R"},
      {0, 0.5 * p.powertrain_kg, "powertrain_L"},
      {1, 0.5 * p.powertrain_kg, "powertrain_R"},
      {0, p.wheel_kg, "wheel_FL"}, {1, p.wheel_kg, "wheel_FR"},
      {4, p.wheel_kg, "wheel_RL"}, {5, p.wheel_kg, "wheel_RR"},
  };
  for (const MassDef& md2 : masses) {
    PointMass pm; pm.node = md2.node;
    pm.mass = md2.kg * units::kg_to_tonne;  // kg -> tonne
    m.masses.push_back(pm);
    doc.massLabel.push_back(md2.label);
  }

  return doc;
}

}  // namespace loadpath

#endif  // LOADPATH_FRAME_GEN_HPP
