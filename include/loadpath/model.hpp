#ifndef LOADPATH_MODEL_HPP
#define LOADPATH_MODEL_HPP

// model.hpp — plain data structs describing a matrix-structural-analysis model:
// nodes, sections, materials, members, boundary conditions, and nodal loads.
//
// @design 2026-07-20 — pure data, no behavior. The math (element stiffness,
// assembly, solve) lives in the other headers; keeping the model as dumb
// structs makes it trivial for worker B's YAML I/O layer to populate.
//
// Coordinate frame: the model's own declared datum (see the deck's `datum:` /
// the archetype's convention). The bundled vehicle-body archetypes use a
// body-underbody frame — X = fore/aft, Y = cross-car, Z = vertical up, mm — but
// that is a per-model interpretation, not baked into the solver: the element
// math itself is frame-agnostic (§6 units contract); this comment only names how
// a typical body archetype interprets node coordinates.

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

#include "loadpath/joint.hpp"
#include "loadpath/units.hpp"

namespace loadpath {

using NodeId = int;
using SectionId = int;
using MaterialId = int;
using MemberId = int;

// A joint in space. (x,y,z) in the model global frame, mm.
struct Node {
  NodeId id = 0;
  double x = 0.0, y = 0.0, z = 0.0;
};

// Cross-section properties. Units: A [mm^2], Iy/Iz/J [mm^4].
//   Iy — 2nd moment about local y (governs x-z-plane bending, drives u_z/theta_y)
//   Iz — 2nd moment about local z (governs x-y-plane bending, drives u_y/theta_z)
//   J  — St-Venant torsion constant.
//   Asy/Asz — effective shear areas along local y / local z [mm^2], OPTIONAL.
//     When both are unset (or <= 0) the element is Euler-Bernoulli (no shear
//     deformation, spec §3 sentinel phi=0). When set, Timoshenko shear is used.
struct Section {
  SectionId id = 0;
  double A = 0.0;
  double Iy = 0.0;
  double Iz = 0.0;
  double J = 0.0;
  std::optional<double> Asy;  // shear area along local y
  std::optional<double> Asz;  // shear area along local z
};

// Isotropic linear-elastic material. E,G in MPa; nu dimensionless.
//   G is derived from E and nu when not supplied: G = E / (2(1+nu)).
//   density — OPTIONAL mass density in tonne/mm^3 (the units.hpp mass unit; e.g.
//     2700 kg/m^3 = 2.700e-9 tonne/mm^3). Drives structural self-weight in the
//     inertial / crash-analog load cases (mass_model.hpp). Unset => that member
//     contributes no self-weight (the linear stiffness solve never reads it).
struct Material {
  MaterialId id = 0;
  double E = 0.0;
  double nu = 0.0;
  std::optional<double> G;        // if unset, derived from E, nu
  std::optional<double> density;  // tonne/mm^3 (units.hpp mass contract)

  double shearModulus() const {
    return G.has_value() ? *G : units::shear_modulus(E, nu);
  }
};

// A lumped point mass attached at a node (battery pack, occupants, powertrain,
// wheels, ...). `mass` is in TONNE — the units.hpp mass unit consistent with
// N-mm-MPa (model_io converts the human-friendly kg YAML input to tonne at
// parse). Point masses feed only the inertial / crash-analog load cases
// (mass_model.hpp); they never enter the linear stiffness solve.
struct PointMass {
  NodeId node = 0;
  double mass = 0.0;  // tonne
};

// A prismatic 2-node beam-column member.
//   refVector — optional orientation ("roll") reference vector in global
//     coordinates; its projection perpendicular to the member axis defines
//     local +y (spec §4.2). When unset the solver uses the documented default
//     (global +Z, with a +X fallback for vertical members).
//   roll — optional additional roll angle beta about the member axis [rad].
struct Member {
  MemberId id = 0;
  NodeId fromNode = 0;  // node i — local +x points from i to j
  NodeId toNode = 0;    // node j
  SectionId section = 0;
  MaterialId material = 0;
  std::optional<std::array<double, 3>> refVector;
  std::optional<double> roll;
  // Optional 6-DOF member-end JOINT SPRINGS (joint.hpp; spec §1). Absent =>
  // fully-rigid at both ends => the base 12x12 element, byte-identical (spec
  // §1.3). A named joint class (weld_bond) or explicit per-DOF rates resolve to
  // this MemberJoint; joint_condensation.hpp applies it to k_local BEFORE the
  // T^T k T transform. This subsumes the old "end releases" TODO: a full release
  // is a spring rate of exactly 0 (spec §3).
  std::optional<MemberJoint> joint;
};

// Boundary condition at a node. `fixed[k]` true => DOF k is constrained.
// Local DOF order at a node: [ux, uy, uz, theta_x, theta_y, theta_z].
//   prescribed[k] — optional nonzero prescribed displacement for a fixed DOF
//   (support settlement). Defaults to 0 (a plain fixed/pinned support). Only
//   meaningful where fixed[k] is true.
struct BoundaryCondition {
  NodeId node = 0;
  std::array<bool, 6> fixed = {false, false, false, false, false, false};
  std::array<double, 6> prescribed = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

// A concentrated load/moment applied at a node, in GLOBAL coordinates.
//   [Fx, Fy, Fz] in N; [Mx, My, Mz] in N.mm.
struct NodalLoad {
  NodeId node = 0;
  double Fx = 0.0, Fy = 0.0, Fz = 0.0;
  double Mx = 0.0, My = 0.0, Mz = 0.0;
};

// A UNIFORM load distributed along one member's span. Intensity is force per
// unit MEMBER length [N/mm] — NOT per unit projected length, which matters for
// an inclined member under a global-direction load. Code_Aster's FORCE_POUTRE
// uses the same convention; SSLL14 load case 1 is the check (span_load.hpp).
//
//   localFrame = false (default) — (wx,wy,wz) are components along GLOBAL X/Y/Z
//                                  (gravity, a road load, an inertial field).
//   localFrame = true            — components along the member's own local
//                                  x/y/z axes.
//
// The solver turns this into the element's consistent nodal load vector
// f = int(N^T q dx) (span_load.hpp) and, on a member carrying joint springs,
// into the MODIFIED vector a semi-rigid member actually delivers to its nodes
// (joint_condensation.hpp). Only the uniform full-span case is representable: a
// partial-span or trapezoidal load must still be posed by splitting the member
// at the load's ends.
struct MemberLoad {
  MemberId member = 0;
  double wx = 0.0, wy = 0.0, wz = 0.0;  // N/mm
  bool localFrame = false;
};

// The whole model.
struct Model {
  std::vector<Node> nodes;
  std::vector<Section> sections;
  std::vector<Material> materials;
  std::vector<Member> members;
  std::vector<BoundaryCondition> bcs;
  std::vector<NodalLoad> loads;
  std::vector<MemberLoad> memberLoads;  // uniform span loads — span_load.hpp
  std::vector<PointMass> masses;  // lumped nodal masses (tonne) — mass_model.hpp
};

}  // namespace loadpath

#endif  // LOADPATH_MODEL_HPP
