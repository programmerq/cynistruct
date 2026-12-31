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
#include <string>
#include <utility>
#include <vector>

#include "loadpath/joint.hpp"
#include "loadpath/units.hpp"

namespace loadpath {

using NodeId = int;
using SectionId = int;
using MaterialId = int;
using MemberId = int;
using ShellId = int;
using LaminateId = int;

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

// What a layer with a grain has beyond E, nu and G, which are then E1, nu12 and G12:
// 1 along the fibres, 2 across them in the sheet, 3 through it. MPa.
struct PlyConstants {
  double E2 = 0.0, G13 = 0.0, G23 = 0.0;
};

// Strengths of such a layer, all positive, MPa: pulled and pressed along the fibres,
// pulled and pressed across them, and in-plane shear. See layer_failure.hpp.
struct PlyStrength {
  double Xt = 0.0, Xc = 0.0, Yt = 0.0, Yc = 0.0, S = 0.0;
};

// Isotropic linear-elastic material, unless `ply` is set. E,G in MPa; nu dimensionless.
//   G is derived from E and nu when not supplied: G = E / (2(1+nu)).
//   density — OPTIONAL mass density in tonne/mm^3 (the units.hpp mass unit; e.g.
//     2700 kg/m^3 = 2.700e-9 tonne/mm^3). Drives structural self-weight in the
//     inertial / crash-analog load cases (mass_model.hpp). Unset => that member
//     contributes no self-weight (the linear stiffness solve never reads it).
//   alpha — linear thermal expansion coefficient [1/K]. Read only by a
//     MemberStrain carrying a temperature change.
struct Material {
  MaterialId id = 0;
  double E = 0.0;
  double nu = 0.0;
  std::optional<double> G;        // if unset, derived from E, nu
  std::optional<double> density;  // tonne/mm^3 (units.hpp mass contract)
  double alpha = 0.0;             // linear thermal expansion [1/K]; MemberStrain::dT
  std::optional<PlyConstants> ply = std::nullopt;  // laminate layers only
  std::optional<PlyStrength> strength = std::nullopt;  // only with `ply`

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

// A 2-node beam-column member, prismatic unless it carries a taper.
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
  // Optional TAPER (tapered.hpp): the section at node j, with `section` then
  // the section at node i. Unset = prismatic. iyVariation / izVariation say how
  // Iy and Iz vary along the member: I^(1/n) linear in x, n = 1 (linear),
  // 2 (parabolic) or 3 (cubic). A, J and the shear areas vary linearly.
  std::optional<SectionId> sectionEnd;
  int iyVariation = 1;
  int izVariation = 1;
  // Optional OFFSET, global mm: the member runs parallel to the line joining its
  // nodes, this far from it, on rigid links. A stiffener sharing its nodes with
  // a sheet sits off the sheet's mid-surface this way.
  std::optional<std::array<double, 3>> offset = std::nullopt;
};

// One layer of a laminate: its fibres lie at angleDeg from the laminate's 0
// direction, positive turning about the sheet's normal.
struct Ply {
  MaterialId material = 0;
  double t = 0.0;  // mm
  double angleDeg = 0.0;
};

// Layers bonded into one sheet, from its -normal face up (laminate.hpp).
struct Laminate {
  LaminateId id = 0;
  std::vector<Ply> plies;
};

// A flat four-node sheet (shell_element.hpp), of one isotropic material or of a
// laminate. Nodes go round the edge in order; that order sets the normal by the
// right hand. With a laminate, `material` is not read and `t` is its thickness.
struct Shell {
  ShellId id = 0;
  std::array<NodeId, 4> nodes{};
  double t = 0.0;  // mm
  MaterialId material = 0;
  std::optional<LaminateId> laminate = std::nullopt;
  // The laminate's 0 direction, global, laid flat on the sheet; zero = node 1 to 2.
  std::array<double, 3> direction = {};
};

// A uniform load on one shell, per unit of its area [MPa]: `pressure` pushes
// along the normal, (wx,wy,wz) along the global axes.
struct ShellLoad {
  ShellId shell = 0;
  double pressure = 0.0;
  double wx = 0.0, wy = 0.0, wz = 0.0;
  std::string loadCase = std::string();  // see NodalLoad
};

// Boundary condition at a node. `fixed[k]` true => DOF k is constrained.
// Local DOF order at a node: [ux, uy, uz, theta_x, theta_y, theta_z].
//   prescribed[k] — optional nonzero prescribed displacement for a fixed DOF
//   (support settlement). Defaults to 0 (a plain fixed/pinned support). Only
//   meaningful where fixed[k] is true.
//   frame — OPTIONAL skew (inclined) support frame. Its three rows are
//   orthonormal axes in GLOBAL coordinates, right-handed; when set, `fixed` and
//   `prescribed` refer to translations along and rotations about THESE axes
//   instead of the global ones. An inclined roller is a frame whose second row
//   is the rolling surface's normal, with fixed[1] alone. Unset means the
//   global axes, and a model with no frame anywhere solves byte-identically to
//   one written before frames existed (support_frame.hpp).
struct BoundaryCondition {
  NodeId node = 0;
  std::array<bool, 6> fixed = {false, false, false, false, false, false};
  std::array<double, 6> prescribed = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  std::optional<std::array<std::array<double, 3>, 3>> frame = std::nullopt;
};

// A concentrated load/moment applied at a node, in GLOBAL coordinates.
//   [Fx, Fy, Fz] in N; [Mx, My, Mz] in N.mm.
//   loadCase — the primary load case this load belongs to (dead, live, wind,
//   ...). Empty by default; it only matters when the model is solved through a
//   LoadCombination (combinations.hpp). The same field sits on MemberLoad and
//   MemberStrain.
struct NodalLoad {
  NodeId node = 0;
  double Fx = 0.0, Fy = 0.0, Fz = 0.0;
  double Mx = 0.0, My = 0.0, Mz = 0.0;
  std::string loadCase = std::string();
};

// A load distributed along one member's span. Intensity is force per unit
// MEMBER length [N/mm] — NOT per unit projected length, which matters for an
// inclined member under a global-direction load. Code_Aster's FORCE_POUTRE uses
// the same convention; SSLL14 load case 1 is the check (span_load.hpp).
//
//   localFrame = false (default) — (wx,wy,wz) are components along GLOBAL X/Y/Z
//                                  (gravity, a road load, an inertial field).
//   localFrame = true            — components along the member's own local
//                                  x/y/z axes.
//
// EXTENT AND SHAPE. By default the load is uniform over the whole member, and
// the first five fields are all a caller sets. Two optional refinements cover
// every piecewise-linear load without splitting the member:
//   a, b  — the loaded stretch, as distances from node i along the member [mm].
//           a defaults to 0, b (unset) to the member length. 0 <= a < b <= L.
//   w2    — the intensity at x = b, same frame as (wx,wy,wz), which is then the
//           intensity at x = a. Unset means uniform. The intensity varies
//           linearly between the two: a triangular load is w = 0 at one end.
//
// The solver turns this into the element's consistent nodal load vector
// f = int(N^T q dx) (span_load.hpp) and, on a member carrying joint springs,
// into the MODIFIED vector a semi-rigid member actually delivers to its nodes
// (joint_condensation.hpp). Several MemberLoads on one member superpose.
struct MemberLoad {
  MemberId member = 0;
  double wx = 0.0, wy = 0.0, wz = 0.0;  // N/mm, at x = a
  bool localFrame = false;
  double a = 0.0;                                // mm from node i
  std::optional<double> b = std::nullopt;                  // mm from node i; unset = L
  std::optional<std::array<double, 3>> w2 = std::nullopt;  // N/mm at x = b; unset = uniform
  std::string loadCase = std::string();                    // see NodalLoad
};

// An initial (stress-free) strain imposed on one member: the strain the member
// would take up if nothing restrained it. A uniform temperature change is the
// common source (eps = alpha * dT); a fit-up error, a shrink-fit or a deliberate
// prestrain are the others. All three components are uniform along the member
// and in its LOCAL frame:
//   eps     — axial strain, elongation positive [-]
//   dT      — temperature change [K]; adds alpha * dT to eps, with alpha from
//             the member's Material (Material::alpha; zero if unset)
//   kappaY  — initial curvature about local y, as d(theta_y)/dx [1/mm]
//   kappaZ  — initial curvature about local z, as d(theta_z)/dx [1/mm]
// A through-depth temperature gradient is a curvature: kappa = alpha * dT_depth
// / depth, with the sign of the rotation it produces. member_strain.hpp turns
// this into the fixed-end force vector.
struct MemberStrain {
  MemberId member = 0;
  double eps = 0.0;
  double dT = 0.0;
  double kappaY = 0.0;
  double kappaZ = 0.0;
  std::string loadCase = std::string();  // see NodalLoad
};

// A linear combination of primary load cases: factored loads superposed in one
// solve, e.g. {"uls1", {{"dead", 1.35}, {"live", 1.5}}}. Factors apply to every
// NodalLoad, MemberLoad and MemberStrain whose loadCase they name; anything in
// a case the combination does not name is left out. combinations.hpp.
struct LoadCombination {
  std::string id;
  std::vector<std::pair<std::string, double>> factors;
};

// The whole model.
struct Model {
  std::vector<Node> nodes;
  std::vector<Section> sections;
  std::vector<Material> materials;
  std::vector<Member> members;
  std::vector<BoundaryCondition> bcs;
  std::vector<NodalLoad> loads;
  std::vector<MemberLoad> memberLoads;  // distributed span loads — span_load.hpp
  std::vector<MemberStrain> memberStrains;  // thermal / initial strain — member_strain.hpp
  std::vector<PointMass> masses;  // lumped nodal masses (tonne) — mass_model.hpp
  std::vector<LoadCombination> combinations;  // factored case sets — combinations.hpp
  std::vector<Shell> shells = {};             // sheets — shell_element.hpp
  std::vector<ShellLoad> shellLoads = {};
  std::vector<Laminate> laminates = {};
};

}  // namespace loadpath

#endif  // LOADPATH_MODEL_HPP
