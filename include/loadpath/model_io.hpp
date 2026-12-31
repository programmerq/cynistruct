#ifndef LOADPATH_MODEL_IO_HPP
#define LOADPATH_MODEL_IO_HPP

// model_io.hpp — parse a model YAML (yaml_lite.hpp) into the solver's Model
// structs, and serialize a model back out to the same schema.
//
// @design 2026-07-20 — the loader keeps the numeric core's model.hpp untouched:
// the extra bookkeeping the report/HTML layers want (human labels for ids, the
// per-material yield strength for a utilization estimate) rides in a ModelDoc
// wrapper alongside the plain Model, not by widening the core structs.
//
// Integer Model ids are assigned in insertion order; YAML ids (int or string)
// are canonicalised to labels and cross-references (member from/to/section/
// material, support/load node) resolve through those label tables. So the
// *solution* round-trips exactly (same node order -> same displacement vector),
// which is what the loader contract guarantees; raw id integers are internal.
//
// Schema (documented in loadpath/README.md):
//   units:     {force: N, length: mm, stress: MPa}   # asserted; error if wrong
//   materials: [ {id, E_MPa, poisson, G_MPa?, yield_MPa?, density_kg_m3?,
//                 density_tonne_mm3?, alpha_per_K?, ...} ]
//              # or a layer with a grain, for laminates only: E1_MPa along the
//              # fibres, E2_MPa across, poisson12, G12_MPa in the sheet, G13_MPa
//              # and G23_MPa through it. All six are needed. OPTIONAL with them,
//              # all five or none: its strengths Xt_MPa and Xc_MPa pulled and
//              # pressed along the fibres, Yt_MPa and Yc_MPa across, S12_MPa in
//              # shear (layer_failure.hpp).
//   laminates: [ {id, plies: [ {material, t_mm, angle_deg?} ], repeat?, symmetric?} ]
//              # OPTIONAL bonded layers, from the -normal face up. repeat: n
//              # stacks the list n times; symmetric: true then adds its mirror
//              # image, so [(+-45)6]s is 45, -45 with repeat 6 and symmetric.
//              # angle_deg turns about the sheet's normal (laminate.hpp).
//   sections:  [ {id, A_mm2, Iy_mm4, Iz_mm4, J_mm4, Asy_mm2?, Asz_mm2?} ]
//              # or, in place of the four numbers, a shape in mm:
//              #   {id, shape: round_tube, D_mm, t_mm}   {.. round_bar, D_mm}
//              #   {.. rect_tube, h_mm, b_mm, t_mm, r_mm?, r_in_mm?}
//              #   {.. rect_bar, h_mm, b_mm}
//              #   {.. thin_wall, points_mm: [[y, z], ..], t_mm, closed?}
//              # h along local y, b along local z; see section_shape.hpp.
//   nodes:     [ {id, x, y, z} | {id, ref, mirror_y?, dx?, dy?, dz?} ]
//              # mm, global frame. `ref` names a datum: its point (y negated
//              # under mirror_y), plus the offsets. Serialization writes the
//              # resolved x/y/z.
//   datums:    [ {id, x, y, z} ]   # OPTIONAL named points for `ref`
//   datums_file: path              # OPTIONAL file with its own `datums:` list,
//              # relative to the model file
//   joints:    weld_bond | rigid           # OPTIONAL default joint class for all
//                                          # members (else rigid). See joint.hpp.
//   members:   [ {id, from, to, section, material, roll_deg?, joint?,
//                 section_end?, taper_iy?, taper_iz?} ]
//              # section_end makes the member tapered from `section` at
//              # `from` to section_end at `to`; taper_iy / taper_iz (linear |
//              # parabolic | cubic, default linear) say how Iy / Iz vary
//              # (tapered.hpp).
//              # per-member `joint:` overrides the default. Forms:
//              #   joint: weld_bond                       (named class)
//              #   joint: {ka: 8.2e5, krz: 3.3e8}         (symmetric explicit rates;
//              #                                           unset DOFs = rigid)
//              #   joint: {end1: {ka: 8.2e5}, end2: {krz: 3.3e8}}  (per-end)
//              # Rates: ka/ksy/ksz [N/mm], krx/kry/krz [N.mm/rad]. A rate of 0 is a
//              # full release (hinge); an omitted DOF is rigid.
//              # offset_mm: [x, y, z] (global) runs the member parallel to the
//              # line between its nodes, on rigid links: a stiffener off a skin.
//   shells:    [ {id, nodes: [a, b, c, d], t_mm, material} ]
//              # OPTIONAL flat four-node sheets, nodes round the edge in order;
//              # that order sets the normal by the right hand (shell_element.hpp).
//              # laminate: <id> in place of t_mm and material makes it of layers;
//              # direction: [x, y, z] is then their 0 degrees (global, laid flat
//              # on the sheet). Left out, it is a to b. Panels take the same two.
//   panels:    [ {id, corners: [a, b, c, d], mesh: [nx, ny], t_mm, material,
//                bay_mm?: [along a-b, along a-d]} ]
//              # OPTIONAL sheets meshed into shells for you: nx elements along
//              # a-b, ny along a-d. Panels sharing two corners are joined along
//              # that edge. A member between two corners of a meshed edge is
//              # split to follow it, as <member>.1, <member>.2, ... New nodes
//              # are <a>-<b>.<k> on an edge, <panel>.<i>.<j> inside; shells are
//              # <panel>.<i>.<j>, from 1 (panel_mesh.hpp). bay_mm: distance
//              # between real supports, for the buckling estimate only, where
//              # that is not the panel's own size (panel_buckling.hpp).
//   shell_loads: [ {shell: <id> | all  (or panel: <id>), pressure?, wx?, wy?, wz?, case?} ]
//              # per unit area [MPa]: pressure along the normal, w* along global.
//   supports:  [ {node, fix: [ux,uy,uz,rx,ry,rz]} | {node, prescribed:{dof:val}} ]
//              # optional `frame: [[..],[..],[..]]` on either form: three
//              # orthonormal rows (global coords) that fix/prescribed then refer
//              # to — a skew or inclined support. See support_frame.hpp.
//   loads:     [ {node, Fx,Fy,Fz,Mx,My,Mz} ]
//   member_loads: [ {member, wx,wy,wz, frame?, a?, b?, wx2?,wy2?,wz2?} ]
//              # OPTIONAL distributed span loads.
//              # Intensity in N/mm, per unit MEMBER length (an inclined member
//              # under a global-direction load picks up w x its own length, not
//              # w x its projection). `frame: local` reads wx/wy/wz along the
//              # member's own local axes; the default `global` reads them along
//              # global X/Y/Z. `a`/`b` [mm from the member's `from` node] bound
//              # a partial span (default: the whole member). Any of wx2/wy2/wz2
//              # makes the load trapezoidal: wx/wy/wz then act at `a`, wx2/wy2/
//              # wz2 at `b` (an unset component is 0), linear between. See
//              # span_load.hpp.
//   member_strains: [ {member, eps?, dT?, kappa_y?, kappa_z?} ]
//              # OPTIONAL initial strain: axial strain, temperature change [K]
//              # (times the material's alpha_per_K), initial curvature [1/mm].
//              # See member_strain.hpp.
//   combinations: [ {id, factors: {<case>: <factor>, ...}} ]
//              # OPTIONAL factored sets of primary load cases. Every entry
//              # under loads, member_loads and member_strains takes an optional
//              # `case: <name>`; a combination multiplies each case it names by
//              # its factor and leaves the rest out (`--solve --combination
//              # <id>`). See combinations.hpp.
//   case_points: {front_left: <node>, front_right: .., rear_left: ..,
//              rear_right: .., mid_left: .., mid_right: .., jack: ..,
//              roof_left: .., roof_right: ..}
//              # OPTIONAL nodes the named load cases act on (case_checks.hpp).
//              # With none, a case guesses them from the model's extents. Name
//              # only what the cases you run need; an unknown key is an error.
//   masses:    [ {node, mass_kg, label?} ]   # lumped point masses; kg -> tonne
//              # internally (units.hpp mass contract). Feed the inertial /
//              # crash-analog load cases only, never the linear stiffness solve.

#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "loadpath/joint_library.hpp"
#include "loadpath/laminate.hpp"
#include "loadpath/model.hpp"
#include "loadpath/panel_mesh.hpp"
#include "loadpath/section_shape.hpp"
#include "loadpath/units.hpp"
#include "loadpath/yaml_lite.hpp"

namespace loadpath {

// A Model plus the side data the reporting layers use: human labels for each
// integer id, and the per-material yield strength (MPa; <=0 if the alloy row
// did not cite one). Vectors are indexed by the Model's integer id, which the
// loader assigns as the 0-based insertion index.
struct ModelDoc {
  Model model;
  std::vector<std::string> nodeLabel;
  std::vector<std::string> sectionLabel;
  std::vector<std::string> materialLabel;
  std::vector<std::string> laminateLabel;
  std::vector<std::string> memberLabel;
  std::vector<std::string> shellLabel;
  std::vector<Panel> panels;  // sheets the deck gave as `panels:`; not written back
  std::vector<double> materialYield;  // MPa, <=0 if unknown
  // The shape a section was given as, per Model::sections entry; empty where
  // the deck gave bare numbers. Read only for stress recovery and to write the
  // deck back: the solve uses the Section's numbers.
  std::vector<std::optional<SectionShape>> sectionShape;
  std::vector<std::string> massLabel;  // human label per Model::masses entry
  // Human joint-class label per Model::members entry: "rigid" (default / no
  // spring), a named class ("weld_bond"), or "custom" (explicit per-DOF rates).
  // Drives serialization + the report's "joint class in effect" line.
  std::vector<std::string> memberJointLabel;

  // --- SOLVER-IGNORED semantic side-tables (the companion completeness/archetype
  //     analyzer's seam; @design 2026-07-21). The numeric `Model` never sees any
  //     of these, so a deck carrying them solves BYTE-IDENTICALLY to one without
  //     (proven by the round-trip guard). They exist only for the analyzer and
  //     human-readable diagnostics reports. Untagged decks stay valid — every
  //     field is optional and defaults empty.
  // `archetype` — optional top-level tag naming which archetype manifest applies
  // ("2door", "pickup", "truck", ...). See models/archetypes/README.md.
  std::string archetype;
  // Nodes the named load cases act on, by point name (case_checks.hpp). Read
  // only by the case builders; the numeric solve never sees them.
  std::map<std::string, NodeId> casePoints;
  // Per-entity role tag (indexed by the same 0-based id the loader assigns);
  // "" when the entity carries no `role:`. E.g. role: rocker / a_pillar.
  std::vector<std::string> nodeRole;
  std::vector<std::string> memberRole;
  // Per-entity free-form tag list; empty when the entity carries no `tags:`.
  std::vector<std::vector<std::string>> nodeTags;
  std::vector<std::vector<std::string>> memberTags;
};

namespace detail_io {

// Every point name `case_points:` accepts.
constexpr const char* kCasePoints[] = {
    "front_left", "front_right", "rear_left", "rear_right", "mid_left",
    "mid_right",  "jack",        "roof_left", "roof_right"};

// Canonical label of a YAML scalar id: ints render without a decimal point so
// `id: 3` and a reference `from: 3` resolve to the same key.
inline std::string label_of(const yaml::Node& n) {
  if (n.isInt()) return std::to_string(n.asInt());
  if (n.isString()) return n.asString();
  if (n.isDouble()) {
    std::ostringstream os;
    os << n.asDouble();
    return os.str();
  }
  throw std::runtime_error("model_io: id/reference must be a scalar");
}

inline double req_num(const yaml::Node& m, const std::string& key,
                      const std::string& ctx) {
  if (!m.isMap() || !m.has(key) || !m.at(key).isNumber())
    throw std::runtime_error("model_io: " + ctx + " missing numeric '" + key + "'");
  return m.at(key).asDouble();
}

// A section mapping that carries `shape:` -> the resolved shape. A key that the
// shape does not use is an error, so a typo cannot pass as a default.
inline SectionShape parse_shape(const yaml::Node& e, const std::string& ctx) {
  SectionShape s;
  if (!e.at("shape").isString()) throw std::runtime_error("model_io: " + ctx + " shape must be a name");
  s.kind = e.at("shape").asString();
  std::vector<std::pair<std::string, double*>> need, may;
  if (s.kind == "round_tube") need = {{"D_mm", &s.D}, {"t_mm", &s.t}};
  else if (s.kind == "round_bar") need = {{"D_mm", &s.D}};
  else if (s.kind == "rect_tube") {
    need = {{"h_mm", &s.h}, {"b_mm", &s.b}, {"t_mm", &s.t}};
    may = {{"r_mm", &s.r}, {"r_in_mm", &s.rIn}};
  } else if (s.kind == "rect_bar") need = {{"h_mm", &s.h}, {"b_mm", &s.b}};
  else if (s.kind == "thin_wall") need = {{"t_mm", &s.t}};
  const bool thin = s.kind == "thin_wall";
  for (auto& kv : need) *kv.second = req_num(e, kv.first, ctx);
  for (auto& kv : may)
    if (e.has(kv.first)) *kv.second = req_num(e, kv.first, ctx);
  if (thin) {
    if (!e.has("points_mm") || !e.at("points_mm").isSeq())
      throw std::runtime_error("model_io: " + ctx + " missing points_mm: [[y, z], ...]");
    for (const yaml::Node& p : e.at("points_mm").seq()) {
      if (!p.isSeq() || p.seq().size() != 2 || !p.seq()[0].isNumber() || !p.seq()[1].isNumber())
        throw std::runtime_error("model_io: " + ctx + " points_mm entries must be [y, z]");
      s.points.push_back({p.seq()[0].asDouble(), p.seq()[1].asDouble()});
    }
    if (e.has("closed")) s.closed = e.at("closed").asBool();
  }
  try {
    s = resolveShape(s);  // also rejects an unknown shape name
  } catch (const std::exception& ex) {
    throw std::runtime_error("model_io: " + ctx + ": " + ex.what());
  }
  for (const auto& kv : e.map()) {
    const std::string& k = kv.first;
    bool ok = k == "id" || k == "shape" || k == "Asy_mm2" || k == "Asz_mm2" ||
              (thin && (k == "points_mm" || k == "closed"));
    for (const auto& n : need) ok = ok || k == n.first;
    for (const auto& n : may) ok = ok || k == n.first;
    if (!ok)
      throw std::runtime_error("model_io: " + ctx + ": '" + k + "' does not belong to a " + s.kind +
                               " (give a shape or the four numbers, not both)");
  }
  return s;
}

// Parse an optional `tags:` sequence-of-scalars on an entity mapping into a
// string list. Absent / non-seq => empty. Solver-ignored (analyzer seam).
inline std::vector<std::string> parse_tags(const yaml::Node& e) {
  std::vector<std::string> out;
  if (e.isMap() && e.has("tags") && e.at("tags").isSeq()) {
    for (const yaml::Node& t : e.at("tags").seq()) out.push_back(label_of(t));
  }
  return out;
}

// Parse an optional `role:` scalar on an entity mapping. Absent => "".
inline std::string parse_role(const yaml::Node& e) {
  if (e.isMap() && e.has("role") && e.at("role").isString())
    return e.at("role").asString();
  return "";
}

inline int dof_index(const std::string& name) {
  if (name == "ux") return 0;
  if (name == "uy") return 1;
  if (name == "uz") return 2;
  if (name == "rx") return 3;
  if (name == "ry") return 4;
  if (name == "rz") return 5;
  throw std::runtime_error("model_io: unknown DOF name '" + name +
                           "' (use ux/uy/uz/rx/ry/rz)");
}

// Parse one end's springs from a mapping of DOF -> rate. Recognised keys:
// ka/ksy/ksz [N/mm], krx/kry/krz [N.mm/rad]. An absent key stays RIGID (nullopt);
// a present value (incl. 0 = release) sets that spring. Extra keys are rejected so
// a typo (e.g. `kz`) is caught, not silently dropped.
inline EndSprings parse_end_springs(const yaml::Node& e, const std::string& ctx) {
  if (!e.isMap())
    throw std::runtime_error("model_io: " + ctx + " must be a mapping of DOF->rate");
  EndSprings s;
  for (const auto& kv : e.map()) {
    const std::string& key = kv.first;
    if (key == "block") {  // coupled 6x6, rows of [ux uy uz rx ry rz]
      const yaml::Node& rows = kv.second;
      if (!rows.isSeq() || rows.seq().size() != 6)
        throw std::runtime_error("model_io: " + ctx + " block must be 6 rows of 6 numbers");
      std::array<std::array<double, 6>, 6> B{};
      for (std::size_t r = 0; r < 6; ++r) {
        const yaml::Node& row = rows.seq()[r];
        if (!row.isSeq() || row.seq().size() != 6)
          throw std::runtime_error("model_io: " + ctx + " block must be 6 rows of 6 numbers");
        for (std::size_t c = 0; c < 6; ++c) {
          if (!row.seq()[c].isNumber())
            throw std::runtime_error("model_io: " + ctx + " block entries must be numeric");
          B[r][c] = row.seq()[c].asDouble();
        }
      }
      s.block = B;
      continue;
    }
    if (!kv.second.isNumber())
      throw std::runtime_error("model_io: " + ctx + " spring '" + key +
                               "' must be numeric");
    const double v = kv.second.asDouble();
    if (v < 0.0)
      throw std::runtime_error("model_io: " + ctx + " spring '" + key +
                               "' must be >= 0 (0 = release, omit = rigid)");
    if (key == "ka") s.ka = v;
    else if (key == "ksy") s.ksy = v;
    else if (key == "ksz") s.ksz = v;
    else if (key == "krx") s.krx = v;
    else if (key == "kry") s.kry = v;
    else if (key == "krz") s.krz = v;
    else
      throw std::runtime_error("model_io: " + ctx + " unknown spring DOF '" + key +
                               "' (use ka/ksy/ksz/krx/kry/krz, or block)");
  }
  if (s.block.has_value() && (s.ka || s.ksy || s.ksz || s.krx || s.kry || s.krz))
    throw std::runtime_error("model_io: " + ctx +
                             " block cannot sit beside scalar rates (it springs all six DOFs)");
  return s;
}

}  // namespace detail_io

// Parse a model document (text) into a ModelDoc. Throws std::runtime_error with
// a clear message on any schema violation.
//
// `lib` (optional) is the direction-dependent joint-class library
// (joint_library.hpp / data/joints.yaml). When supplied, a named joint class
// resolves DATA-DRIVEN from the library; when null, named classes fall back to
// joint.hpp's built-in resolver (so the base tests need no data file). A class
// name the library does not carry still resolves through the built-in path.
//
// `baseDir` is where a `datums_file:` path is resolved from (loadModelFile
// passes the model file's directory); empty means the working directory.
inline ModelDoc parseModel(const std::string& text,
                           const JointLibrary* lib = nullptr,
                           const std::string& baseDir = "") {
  using detail_io::label_of;
  using detail_io::req_num;
  yaml::Node root = yaml::parse(text);
  if (!root.isMap())
    throw std::runtime_error("model_io: top level must be a mapping");

  ModelDoc doc;

  // ---- datums (optional): named points a node can take its coordinates
  // from, inline (`datums:`) and/or from a separate file (`datums_file:`,
  // itself a YAML mapping with a `datums:` list). An id defined twice is an
  // error, so a point can never silently come from two places.
  std::unordered_map<std::string, std::array<double, 3>> datums;
  auto addDatums = [&](const yaml::Node& list, const std::string& where) {
    if (!list.isSeq())
      throw std::runtime_error("model_io: " + where + " datums must be a list");
    for (const yaml::Node& e : list.seq()) {
      const std::string id = label_of(e.at("id"));
      if (!(e.has("x") && e.has("y") && e.has("z")))
        throw std::runtime_error("model_io: datum '" + id + "' needs x, y and z");
      if (!datums.emplace(id, std::array<double, 3>{e.at("x").asDouble(), e.at("y").asDouble(),
                                                    e.at("z").asDouble()})
               .second)
        throw std::runtime_error("model_io: datum '" + id + "' is defined twice");
    }
  };
  if (root.has("datums")) addDatums(root.at("datums"), "inline");
  if (root.has("datums_file")) {
    std::string path = root.at("datums_file").asString();
    if (!baseDir.empty() && !path.empty() && path[0] != '/') path = baseDir + "/" + path;
    std::ifstream din(path);
    if (!din) throw std::runtime_error("model_io: cannot open datums_file '" + path + "'");
    std::ostringstream ds;
    ds << din.rdbuf();
    const yaml::Node droot = yaml::parse(ds.str());
    if (!droot.isMap() || !droot.has("datums"))
      throw std::runtime_error("model_io: datums_file '" + path + "' has no datums: list");
    addDatums(droot.at("datums"), "datums_file");
  }

  // ---- archetype tag (optional, top-level; SOLVER-IGNORED analyzer seam) ---
  // Declares which archetype manifest the companion analyzer applies. The
  // numeric solve never reads it. @design 2026-07-21.
  if (root.has("archetype") && root.at("archetype").isString())
    doc.archetype = root.at("archetype").asString();

  // Resolve a joint-class NAME to (optional MemberJoint, label). The library
  // wins when present; else the built-in JointClass path (jointClassFromString
  // throws on an unknown name). "rigid" is always the base (no spring).
  auto resolveJointClass = [&](const std::string& name,
                               std::optional<MemberJoint>& outJoint,
                               std::string& outLabel) {
    if (name == "rigid") { outJoint.reset(); outLabel = "rigid"; return; }
    if (lib && lib->has(name)) {
      MemberJoint mj = lib->resolve(name);
      if (!mj.allRigid()) outJoint = mj;
      outLabel = name;
      return;
    }
    const JointClass jc = jointClassFromString(name);  // throws on unknown name
    if (jc != JointClass::Rigid) outJoint = jointFromClass(jc);
    outLabel = jointClassName(jc);
  };

  // ---- units contract (asserted) ----------------------------------------
  if (root.has("units")) {
    const yaml::Node& u = root.at("units");
    auto expect = [&](const char* k, const char* want) {
      if (u.has(k) && u.at(k).isString() && u.at(k).asString() != want)
        throw std::runtime_error(std::string("model_io: units.") + k +
                                 " must be '" + want + "' (got '" +
                                 u.at(k).asString() + "')");
    };
    expect("force", "N");
    expect("length", "mm");
    expect("stress", "MPa");
  }

  // ---- default joint class (optional) -----------------------------------
  // A top-level `joints: weld_bond` applies that class to every member that does
  // not carry its own `joint:` override. Absent => rigid (base element).
  std::optional<std::string> defaultJointName;
  if (root.has("joints")) {
    const yaml::Node& jn = root.at("joints");
    if (!jn.isString())
      throw std::runtime_error(
          "model_io: top-level 'joints' must be a class name (rigid | weld_bond)");
    defaultJointName = jn.asString();
    // Fail fast on an unknown default even if the model has no members.
    std::optional<MemberJoint> probe; std::string probeLabel;
    resolveJointClass(*defaultJointName, probe, probeLabel);
  }

  std::unordered_map<std::string, int> matIx, secIx, nodeIx;

  // ---- materials --------------------------------------------------------
  if (root.has("materials") && root.at("materials").isSeq()) {
    for (const yaml::Node& e : root.at("materials").seq()) {
      const std::string lab = label_of(e.at("id"));
      Material mat;
      mat.id = static_cast<MaterialId>(doc.materialLabel.size());
      const std::string who = "material '" + lab + "'";
      if (e.has("E1_MPa")) {
        for (const char* k : {"E_MPa", "poisson", "G_MPa"})
          if (e.has(k)) throw std::runtime_error("model_io: " + who + " gives E1_MPa and also " + k);
        mat.E = req_num(e, "E1_MPa", who);
        mat.nu = req_num(e, "poisson12", who);
        mat.G = req_num(e, "G12_MPa", who);
        mat.ply = PlyConstants{req_num(e, "E2_MPa", who), req_num(e, "G13_MPa", who), req_num(e, "G23_MPa", who)};
        // All five strengths or none: a missing one would leave a way to fail unseen.
        const char* names[5] = {"Xt_MPa", "Xc_MPa", "Yt_MPa", "Yc_MPa", "S12_MPa"};
        if (std::any_of(names, names + 5, [&](const char* k) { return e.has(k); })) {
          double v[5];
          for (int i = 0; i < 5; ++i)
            if (!((v[i] = req_num(e, names[i], who)) > 0))
              throw std::runtime_error("model_io: " + who + " needs " + names[i] + " above zero; give pressing strengths as positive");
          mat.strength = PlyStrength{v[0], v[1], v[2], v[3], v[4]};
        }
      } else {
        for (const char* k : {"Xt_MPa", "Xc_MPa", "Yt_MPa", "Yc_MPa", "S12_MPa"})
          if (e.has(k)) throw std::runtime_error("model_io: " + who + " gives " + k + ", which needs a layer with a grain (E1_MPa)");
        mat.E = req_num(e, "E_MPa", who);
        mat.nu = req_num(e, "poisson", who);
      }
      if (e.has("G_MPa") && e.at("G_MPa").isNumber()) mat.G = e.at("G_MPa").asDouble();
      // Density: prefer the consistent-unit tonne/mm^3 field; else convert the
      // human-friendly kg/m^3 (1 kg/m^3 = 1e-12 tonne/mm^3). @design 2026-07-20.
      if (e.has("density_tonne_mm3") && e.at("density_tonne_mm3").isNumber())
        mat.density = e.at("density_tonne_mm3").asDouble();
      else if (e.has("density_kg_m3") && e.at("density_kg_m3").isNumber())
        mat.density = e.at("density_kg_m3").asDouble() * 1.0e-12;
      if (e.has("alpha_per_K") && e.at("alpha_per_K").isNumber())
        mat.alpha = e.at("alpha_per_K").asDouble();
      double yld = -1.0;
      if (e.has("yield_MPa") && e.at("yield_MPa").isNumber())
        yld = e.at("yield_MPa").asDouble();
      matIx[lab] = mat.id;
      doc.model.materials.push_back(mat);
      doc.materialLabel.push_back(lab);
      doc.materialYield.push_back(yld);
    }
  }

  // ---- laminates --------------------------------------------------------
  std::unordered_map<std::string, LaminateId> laminateIx;
  if (root.has("laminates") && root.at("laminates").isSeq()) {
    for (const yaml::Node& e : root.at("laminates").seq()) {
      const std::string lab = label_of(e.at("id")), who = "laminate '" + lab + "'";
      Laminate l;
      l.id = static_cast<LaminateId>(doc.laminateLabel.size());
      if (!e.has("plies") || !e.at("plies").isSeq() || e.at("plies").seq().empty())
        throw std::runtime_error("model_io: " + who + " needs plies: [{material, t_mm, angle_deg}, ...]");
      std::vector<Ply> once;
      for (const yaml::Node& pe : e.at("plies").seq()) {
        const std::string ml = label_of(pe.at("material"));
        auto mi = matIx.find(ml);
        if (mi == matIx.end())
          throw std::runtime_error("model_io: " + who + " references unknown material '" + ml + "'");
        once.push_back({mi->second, req_num(pe, "t_mm", who), pe.num("angle_deg", 0.0)});
      }
      long long repeat = 1;
      if (e.has("repeat")) {
        if (!e.at("repeat").isInt() || e.at("repeat").asInt() < 1 || e.at("repeat").asInt() > 1000)
          throw std::runtime_error("model_io: " + who + " repeat must be a whole number from 1 to 1000");
        repeat = e.at("repeat").asInt();
      }
      for (long long k = 0; k < repeat; ++k) l.plies.insert(l.plies.end(), once.begin(), once.end());
      if (e.has("symmetric") && e.at("symmetric").asBool()) {
        const std::vector<Ply> half = l.plies;
        l.plies.insert(l.plies.end(), half.rbegin(), half.rend());
      }
      try {
        laminateStiffness(doc.model, l);
      } catch (const std::exception& err) {
        throw std::runtime_error("model_io: " + who + ": " + err.what());
      }
      if (!laminateIx.emplace(lab, l.id).second)
        throw std::runtime_error("model_io: " + who + " defined twice");
      doc.model.laminates.push_back(l);
      doc.laminateLabel.push_back(lab);
    }
  }
  // What a shell or panel is made of: a material and thickness, or a laminate.
  auto sheetOf = [&](const yaml::Node& e, const std::string& who) {
    Shell sh;
    if (!e.has("laminate")) {
      if (e.has("direction")) throw std::runtime_error("model_io: " + who + " has a direction but no laminate");
      sh.t = req_num(e, "t_mm", who);
      const std::string ml = label_of(e.at("material"));
      auto mi = matIx.find(ml);
      if (mi == matIx.end()) throw std::runtime_error("model_io: " + who + " references unknown material '" + ml + "'");
      if (doc.model.materials[static_cast<std::size_t>(mi->second)].ply.has_value())
        throw std::runtime_error("model_io: " + who + ": '" + ml + "' has a grain; give it a laminate of one layer");
      sh.material = mi->second;
      return sh;
    }
    if (e.has("t_mm") || e.has("material"))
      throw std::runtime_error("model_io: " + who + " has a laminate, which sets t_mm and material; leave them out");
    const std::string ll = label_of(e.at("laminate"));
    auto li = laminateIx.find(ll);
    if (li == laminateIx.end()) throw std::runtime_error("model_io: " + who + " references unknown laminate '" + ll + "'");
    sh.laminate = li->second;
    sh.t = laminateThickness(doc.model.laminates[static_cast<std::size_t>(li->second)]);
    sh.material = doc.model.laminates[static_cast<std::size_t>(li->second)].plies[0].material;
    if (e.has("direction")) {
      const yaml::Node& d = e.at("direction");
      bool ok = d.isSeq() && d.seq().size() == 3;
      for (std::size_t i = 0; ok && i < 3; ++i)
        if ((ok = d.seq()[i].isNumber())) sh.direction[i] = d.seq()[i].asDouble();
      if (!ok || !(vnorm(sh.direction) > 0))
        throw std::runtime_error("model_io: " + who + " direction must be [x, y, z], not all zero");
    }
    return sh;
  };

  // ---- sections ---------------------------------------------------------
  if (root.has("sections") && root.at("sections").isSeq()) {
    for (const yaml::Node& e : root.at("sections").seq()) {
      const std::string lab = label_of(e.at("id"));
      Section s;
      s.id = static_cast<SectionId>(doc.sectionLabel.size());
      std::optional<SectionShape> shape;
      if (e.has("shape")) {
        shape = detail_io::parse_shape(e, "section '" + lab + "'");
        applyShape(*shape, s);
      } else {
        s.A = req_num(e, "A_mm2", "section '" + lab + "'");
        s.Iy = req_num(e, "Iy_mm4", "section '" + lab + "'");
        s.Iz = req_num(e, "Iz_mm4", "section '" + lab + "'");
        s.J = req_num(e, "J_mm4", "section '" + lab + "'");
      }
      if (e.has("Asy_mm2") && e.at("Asy_mm2").isNumber()) s.Asy = e.at("Asy_mm2").asDouble();
      if (e.has("Asz_mm2") && e.at("Asz_mm2").isNumber()) s.Asz = e.at("Asz_mm2").asDouble();
      secIx[lab] = s.id;
      doc.model.sections.push_back(s);
      doc.sectionLabel.push_back(lab);
      doc.sectionShape.push_back(shape);
    }
  }

  // ---- nodes ------------------------------------------------------------
  if (root.has("nodes") && root.at("nodes").isSeq()) {
    for (const yaml::Node& e : root.at("nodes").seq()) {
      const std::string lab = label_of(e.at("id"));
      Node nd;
      nd.id = static_cast<NodeId>(doc.nodeLabel.size());
      if (e.has("ref")) {
        // A datum reference: the datum's point, optionally mirrored across
        // the y = 0 plane (`mirror_y: true`, for the far side of a symmetric
        // structure), plus optional offsets dx/dy/dz applied after mirroring.
        const std::string ref = label_of(e.at("ref"));
        if (e.has("x") || e.has("y") || e.has("z"))
          throw std::runtime_error("model_io: node '" + lab + "' has both ref: and x/y/z");
        auto it = datums.find(ref);
        if (it == datums.end())
          throw std::runtime_error("model_io: node '" + lab + "' references unknown datum '" +
                                   ref + "' (define it under datums: or in datums_file:)");
        const bool mirror = e.has("mirror_y") && e.at("mirror_y").asBool();
        nd.x = it->second[0] + (e.has("dx") ? e.at("dx").asDouble() : 0.0);
        nd.y = (mirror ? -it->second[1] : it->second[1]) + (e.has("dy") ? e.at("dy").asDouble() : 0.0);
        nd.z = it->second[2] + (e.has("dz") ? e.at("dz").asDouble() : 0.0);
      } else {
        if (!(e.has("x") && e.has("y") && e.has("z")))
          throw std::runtime_error("model_io: node '" + lab + "' missing x/y/z");
        nd.x = e.at("x").asDouble();
        nd.y = e.at("y").asDouble();
        nd.z = e.at("z").asDouble();
      }
      nodeIx[lab] = nd.id;
      doc.model.nodes.push_back(nd);
      doc.nodeLabel.push_back(lab);
      // SOLVER-IGNORED role/tags side-tables (analyzer seam; @design 2026-07-21).
      doc.nodeRole.push_back(detail_io::parse_role(e));
      doc.nodeTags.push_back(detail_io::parse_tags(e));
    }
  }

  auto resolveNode = [&](const yaml::Node& ref, const std::string& ctx) -> NodeId {
    const std::string lab = label_of(ref);
    auto it = nodeIx.find(lab);
    if (it == nodeIx.end())
      throw std::runtime_error("model_io: " + ctx + " references unknown node '" +
                               lab + "'");
    return it->second;
  };

  // ---- panels: meshed before the members, which may follow their edges ---
  std::unordered_map<std::string, ShellId> shellIx;
  std::unordered_map<std::string, std::size_t> panelIx;
  PanelEdges panelEdges;
  if (root.has("panels")) {
    if (!root.at("panels").isSeq()) throw std::runtime_error("model_io: panels must be a list");
    for (const yaml::Node& e : root.at("panels").seq()) {
      Panel p;
      p.label = label_of(e.at("id"));
      const std::string who = "panel '" + p.label + "'";
      if (!e.has("corners") || !e.at("corners").isSeq() || e.at("corners").seq().size() != 4)
        throw std::runtime_error("model_io: " + who + " needs corners: [a, b, c, d]");
      std::array<std::string, 4> names;
      for (std::size_t i = 0; i < 4; ++i) {
        p.corners[i] = resolveNode(e.at("corners").seq()[i], who);
        names[i] = label_of(e.at("corners").seq()[i]);
      }
      if (!e.has("mesh") || !e.at("mesh").isSeq() || e.at("mesh").seq().size() != 2 ||
          !e.at("mesh").seq()[0].isInt() || !e.at("mesh").seq()[1].isInt())
        throw std::runtime_error("model_io: " + who + " needs mesh: [nx, ny], whole numbers");
      p.nx = static_cast<int>(e.at("mesh").seq()[0].asInt());
      p.ny = static_cast<int>(e.at("mesh").seq()[1].asInt());
      if (e.has("bay_mm")) {
        const yaml::Node& bay = e.at("bay_mm");
        if (!bay.isSeq() || bay.seq().size() != 2 || !bay.seq()[0].isNumber() || !bay.seq()[1].isNumber() ||
            !(bay.seq()[0].asDouble() > 0) || !(bay.seq()[1].asDouble() > 0))
          throw std::runtime_error("model_io: " + who + " needs bay_mm: [along a-b, along a-d], both above zero");
        p.bay = {bay.seq()[0].asDouble(), bay.seq()[1].asDouble()};
      }
      Shell sheet = sheetOf(e, who);
      if (sheet.laminate.has_value() && vnorm(sheet.direction) == 0) {
        const Node &a = doc.model.nodes[static_cast<std::size_t>(p.corners[0])],
                   &b = doc.model.nodes[static_cast<std::size_t>(p.corners[1])];
        sheet.direction = {b.x - a.x, b.y - a.y, b.z - a.z};
      }
      meshPanel(doc.model, p, sheet, names, panelEdges,
                [&](Node n, const std::string& lab) {
                  n.id = static_cast<NodeId>(doc.nodeLabel.size());
                  if (!nodeIx.emplace(lab, n.id).second)
                    throw std::runtime_error("model_io: " + who + " would make a second node '" + lab + "'");
                  doc.model.nodes.push_back(n);
                  doc.nodeLabel.push_back(lab);
                  doc.nodeRole.emplace_back();
                  doc.nodeTags.emplace_back();
                  return n.id;
                });
      for (int j = 1; j <= p.ny; ++j)
        for (int i = 1; i <= p.nx; ++i) {
          const std::string lab = p.label + "." + std::to_string(i) + "." + std::to_string(j);
          if (!shellIx.emplace(lab, static_cast<ShellId>(doc.shellLabel.size())).second)
            throw std::runtime_error("model_io: " + who + " would make a second shell '" + lab + "'");
          doc.shellLabel.push_back(lab);
        }
      if (!panelIx.emplace(p.label, doc.panels.size()).second)
        throw std::runtime_error("model_io: " + who + " defined twice");
      doc.panels.push_back(p);
    }
  }

  // ---- members ----------------------------------------------------------
  // Every deck member -> its first Member and how many pieces it became.
  std::unordered_map<std::string, std::pair<MemberId, int>> pieces;
  if (root.has("members") && root.at("members").isSeq()) {
    for (const yaml::Node& e : root.at("members").seq()) {
      const std::string lab = label_of(e.at("id"));
      Member mem;
      mem.id = static_cast<MemberId>(doc.memberLabel.size());
      mem.fromNode = resolveNode(e.at("from"), "member '" + lab + "'");
      mem.toNode = resolveNode(e.at("to"), "member '" + lab + "'");
      const std::string sl = label_of(e.at("section"));
      const std::string ml = label_of(e.at("material"));
      auto si = secIx.find(sl), mi = matIx.find(ml);
      if (si == secIx.end())
        throw std::runtime_error("model_io: member '" + lab +
                                 "' references unknown section '" + sl + "'");
      if (mi == matIx.end())
        throw std::runtime_error("model_io: member '" + lab +
                                 "' references unknown material '" + ml + "'");
      if (doc.model.materials[static_cast<std::size_t>(mi->second)].ply.has_value())
        throw std::runtime_error("model_io: member '" + lab + "': '" + ml + "' has a grain, and is for laminates only");
      mem.section = si->second;
      mem.material = mi->second;
      if (e.has("roll_deg") && e.at("roll_deg").isNumber())
        mem.roll = e.at("roll_deg").asDouble() * units::pi / 180.0;

      if (e.has("offset_mm")) {
        const auto& v = e.at("offset_mm").seq();
        if (v.size() != 3) throw std::runtime_error("model_io: member '" + lab + "' offset_mm must be [x, y, z]");
        mem.offset = std::array<double, 3>{v[0].asDouble(), v[1].asDouble(), v[2].asDouble()};
      }

      // ---- taper (optional): section_end + how Iy / Iz vary ---------------
      if (e.has("section_end")) {
        const std::string se = label_of(e.at("section_end"));
        auto sj = secIx.find(se);
        if (sj == secIx.end())
          throw std::runtime_error("model_io: member '" + lab +
                                   "' references unknown section_end '" + se + "'");
        mem.sectionEnd = sj->second;
      }
      for (const char* key : {"taper_iy", "taper_iz"}) {
        if (!e.has(key)) continue;
        if (!mem.sectionEnd.has_value())
          throw std::runtime_error("model_io: member '" + lab + "' has " + key +
                                   " but no section_end");
        const std::string v = e.at(key).asString();
        const int n = v == "linear" ? 1 : v == "parabolic" ? 2 : v == "cubic" ? 3 : 0;
        if (n == 0)
          throw std::runtime_error("model_io: member '" + lab + "' " + key + ": '" + v +
                                   "' (use linear, parabolic or cubic)");
        (std::string(key) == "taper_iy" ? mem.iyVariation : mem.izVariation) = n;
      }

      // ---- joint (per-member override, else the top-level default) --------
      std::string jointLabel = "rigid";
      if (e.has("joint")) {
        const yaml::Node& jn = e.at("joint");
        if (jn.isString()) {  // named class (library-driven when a lib is given)
          resolveJointClass(jn.asString(), mem.joint, jointLabel);
        } else if (jn.isMap()) {  // explicit rates
          MemberJoint mj;
          if (jn.has("end1") || jn.has("end2")) {  // per-end
            if (jn.has("end1"))
              mj.end1 = detail_io::parse_end_springs(jn.at("end1"),
                                                     "member '" + lab + "' joint end1");
            if (jn.has("end2"))
              mj.end2 = detail_io::parse_end_springs(jn.at("end2"),
                                                     "member '" + lab + "' joint end2");
          } else {  // symmetric shorthand — same springs both ends
            mj.end1 = detail_io::parse_end_springs(jn, "member '" + lab + "' joint");
            mj.end2 = mj.end1;
          }
          if (!mj.allRigid()) mem.joint = mj;
          jointLabel = "custom";
        } else {
          throw std::runtime_error("model_io: member '" + lab +
                                   "' joint must be a class name or a rate mapping");
        }
      } else if (defaultJointName.has_value()) {
        resolveJointClass(*defaultJointName, mem.joint, jointLabel);
      }

      // A member along a meshed panel edge follows the mesh. Its joint springs
      // stay at its two real ends.
      std::vector<NodeId> path = edgeNodes(panelEdges, mem.fromNode, mem.toNode);
      if (path.empty()) path = {mem.fromNode, mem.toNode};
      const std::size_t n = path.size() - 1;
      if (n > 1 && mem.sectionEnd.has_value())
        throw std::runtime_error("model_io: member '" + lab +
                                 "' is tapered and lies on a meshed panel edge; split it by hand");
      pieces[lab] = {mem.id, static_cast<int>(n)};
      const std::optional<MemberJoint> joint = mem.joint;
      for (std::size_t k = 0; k < n; ++k) {
        mem.id = static_cast<MemberId>(doc.memberLabel.size());
        mem.fromNode = path[k];
        mem.toNode = path[k + 1];
        std::string pieceJoint = jointLabel;
        if (n > 1 && joint.has_value()) {
          MemberJoint part;
          if (k == 0) part.end1 = joint->end1;
          if (k + 1 == n) part.end2 = joint->end2;
          mem.joint.reset();
          if (!part.allRigid()) mem.joint = part;
          pieceJoint = part.allRigid() ? "rigid" : "custom";
        }
        doc.model.members.push_back(mem);
        doc.memberLabel.push_back(n > 1 ? lab + "." + std::to_string(k + 1) : lab);
        doc.memberJointLabel.push_back(pieceJoint);
        // SOLVER-IGNORED role/tags side-tables (analyzer seam; @design 2026-07-21).
        doc.memberRole.push_back(detail_io::parse_role(e));
        doc.memberTags.push_back(detail_io::parse_tags(e));
      }
    }
  }

  // ---- shells -----------------------------------------------------------
  if (root.has("shells") && root.at("shells").isSeq()) {
    for (const yaml::Node& e : root.at("shells").seq()) {
      const std::string lab = label_of(e.at("id")), who = "shell '" + lab + "'";
      Shell sh = sheetOf(e, who);
      sh.id = static_cast<ShellId>(doc.shellLabel.size());
      if (!e.has("nodes") || !e.at("nodes").isSeq() || e.at("nodes").seq().size() != 4)
        throw std::runtime_error("model_io: " + who + " needs nodes: [a, b, c, d]");
      for (std::size_t i = 0; i < 4; ++i) sh.nodes[i] = resolveNode(e.at("nodes").seq()[i], who);
      if (!shellIx.emplace(lab, sh.id).second)
        throw std::runtime_error("model_io: " + who + " defined twice");
      doc.model.shells.push_back(sh);
      doc.shellLabel.push_back(lab);
    }
  }
  if (root.has("shell_loads") && root.at("shell_loads").isSeq()) {
    for (const yaml::Node& e : root.at("shell_loads").seq()) {
      ShellLoad sl;
      sl.pressure = e.num("pressure", 0.0);
      sl.wx = e.num("wx", 0.0);
      sl.wy = e.num("wy", 0.0);
      sl.wz = e.num("wz", 0.0);
      if (e.has("case")) sl.loadCase = label_of(e.at("case"));
      if (e.has("panel")) {
        const std::string pl = label_of(e.at("panel"));
        auto pi = panelIx.find(pl);
        if (pi == panelIx.end())
          throw std::runtime_error("model_io: shell_load references unknown panel '" + pl + "'");
        const Panel& p = doc.panels[pi->second];
        for (int k = 0; k < p.nx * p.ny; ++k) {
          sl.shell = p.first + k;
          doc.model.shellLoads.push_back(sl);
        }
        continue;
      }
      const std::string lab = label_of(e.at("shell"));
      auto it = shellIx.find(lab);
      if (it == shellIx.end() && lab != "all")
        throw std::runtime_error("model_io: shell_load references unknown shell '" + lab + "'");
      for (const Shell& sh : doc.model.shells) {
        if (it != shellIx.end() && sh.id != it->second) continue;
        sl.shell = sh.id;
        doc.model.shellLoads.push_back(sl);
      }
    }
  }

  // ---- supports ---------------------------------------------------------
  if (root.has("supports") && root.at("supports").isSeq()) {
    for (const yaml::Node& e : root.at("supports").seq()) {
      BoundaryCondition bc;
      bc.node = resolveNode(e.at("node"), "support");
      if (e.has("fix")) {
        const auto& f = e.at("fix").seq();
        if (f.size() != 6)
          throw std::runtime_error("model_io: support fix list must have 6 bools");
        for (int d = 0; d < 6; ++d) bc.fixed[d] = f[d].asBool();
      }
      if (e.has("prescribed")) {
        for (const auto& kv : e.at("prescribed").map()) {
          int d = detail_io::dof_index(kv.first);
          bc.fixed[d] = true;
          bc.prescribed[d] = kv.second.asDouble();
        }
      }
      if (e.has("frame")) {
        const auto& rows = e.at("frame").seq();
        if (rows.size() != 3)
          throw std::runtime_error("model_io: support frame must be 3 rows of 3");
        std::array<std::array<double, 3>, 3> F{};
        for (std::size_t r = 0; r < 3; ++r) {
          const auto& row = rows[r].seq();
          if (row.size() != 3)
            throw std::runtime_error("model_io: support frame must be 3 rows of 3");
          for (std::size_t c = 0; c < 3; ++c) F[r][c] = row[c].asDouble();
        }
        bc.frame = F;
      }
      doc.model.bcs.push_back(bc);
    }
  }

  // ---- loads ------------------------------------------------------------
  if (root.has("loads") && root.at("loads").isSeq()) {
    for (const yaml::Node& e : root.at("loads").seq()) {
      NodalLoad ld;
      ld.node = resolveNode(e.at("node"), "load");
      ld.Fx = e.num("Fx", 0.0);
      ld.Fy = e.num("Fy", 0.0);
      ld.Fz = e.num("Fz", 0.0);
      ld.Mx = e.num("Mx", 0.0);
      ld.My = e.num("My", 0.0);
      ld.Mz = e.num("Mz", 0.0);
      if (e.has("case")) ld.loadCase = label_of(e.at("case"));
      doc.model.loads.push_back(ld);
    }
  }

  // ---- member (uniform span) loads ---------------------------------------
  if (root.has("member_loads") && root.at("member_loads").isSeq()) {
    for (const yaml::Node& e : root.at("member_loads").seq()) {
      MemberLoad ml;
      const std::string lab = label_of(e.at("member"));
      auto it = pieces.find(lab);
      if (it == pieces.end())
        throw std::runtime_error(
            "model_io: member_load references unknown member '" + lab + "'");
            ml.wx = e.num("wx", 0.0);
      ml.wy = e.num("wy", 0.0);
      ml.wz = e.num("wz", 0.0);
      ml.a = e.num("a", 0.0);
      if (e.has("b")) ml.b = e.num("b", 0.0);
      if (e.has("wx2") || e.has("wy2") || e.has("wz2"))
        ml.w2 = std::array<double, 3>{e.num("wx2", 0.0), e.num("wy2", 0.0),
                                      e.num("wz2", 0.0)};
      if (e.has("frame")) {
        const std::string fr = e.at("frame").asString();
        if (fr == "local") {
          ml.localFrame = true;
        } else if (fr != "global") {
          throw std::runtime_error(
              "model_io: member_load on '" + lab + "' has frame: '" + fr +
              "' (use 'global' or 'local')");
        }
      }
      if (e.has("case")) ml.loadCase = label_of(e.at("case"));
      if (it->second.second > 1 && (ml.a != 0.0 || ml.b.has_value() || ml.w2.has_value()))
        throw std::runtime_error("model_io: member '" + lab +
                                 "' was split along a panel edge, so its load must be uniform and full length");
      for (int k = 0; k < it->second.second; ++k) {
        ml.member = it->second.first + k;
        doc.model.memberLoads.push_back(ml);
      }
    }
  }

  // ---- member initial strains (thermal / prestrain) -----------------------
  if (root.has("member_strains") && root.at("member_strains").isSeq()) {
    for (const yaml::Node& e : root.at("member_strains").seq()) {
      MemberStrain ms;
      const std::string lab = label_of(e.at("member"));
      auto it = pieces.find(lab);
      if (it == pieces.end())
        throw std::runtime_error(
            "model_io: member_strain references unknown member '" + lab + "'");
            ms.eps = e.num("eps", 0.0);
      ms.dT = e.num("dT", 0.0);
      ms.kappaY = e.num("kappa_y", 0.0);
      ms.kappaZ = e.num("kappa_z", 0.0);
      if (e.has("case")) ms.loadCase = label_of(e.at("case"));
      for (int k = 0; k < it->second.second; ++k) {
        ms.member = it->second.first + k;
        doc.model.memberStrains.push_back(ms);
      }
    }
  }

  // ---- load combinations (factored sets of the cases above) --------------
  // Only the shape is checked here; whether each named case exists is checked
  // when a combination is applied (combinations.hpp).
  if (root.has("combinations")) {
    if (!root.at("combinations").isSeq())
      throw std::runtime_error("model_io: combinations must be a list");
    for (const yaml::Node& e : root.at("combinations").seq()) {
      LoadCombination c;
      if (!e.has("id"))
        throw std::runtime_error("model_io: a combination has no id");
      c.id = label_of(e.at("id"));
      for (const LoadCombination& prev : doc.model.combinations)
        if (prev.id == c.id)
          throw std::runtime_error("model_io: combination '" + c.id + "' defined twice");
      if (!e.has("factors") || !e.at("factors").isMap() || e.at("factors").map().empty())
        throw std::runtime_error("model_io: combination '" + c.id +
                                 "' needs factors: {case: factor, ...}");
      for (const auto& kv : e.at("factors").map()) {
        if (!kv.second.isNumber())
          throw std::runtime_error("model_io: combination '" + c.id + "' factor on '" +
                                   kv.first + "' is not a number");
        c.factors.emplace_back(kv.first, kv.second.asDouble());
      }
      doc.model.combinations.push_back(c);
    }
  }

  // ---- case points (optional): where the named load cases act ------------
  if (root.has("case_points")) {
    if (!root.at("case_points").isMap())
      throw std::runtime_error("model_io: case_points must be {point: node, ...}");
    for (const auto& kv : root.at("case_points").map()) {
      bool known = false;
      for (const char* p : detail_io::kCasePoints) known = known || kv.first == p;
      if (!known)
        throw std::runtime_error("model_io: unknown case point '" + kv.first + "'");
      doc.casePoints[kv.first] = resolveNode(kv.second, "case_points." + kv.first);
    }
  }

  // ---- masses (lumped point masses; kg in the YAML -> tonne internally) ----
  if (root.has("masses") && root.at("masses").isSeq()) {
    for (const yaml::Node& e : root.at("masses").seq()) {
      PointMass pm;
      pm.node = resolveNode(e.at("node"), "mass");
      const double kg = req_num(e, "mass_kg", "mass");
      pm.mass = kg * units::kg_to_tonne;  // kg -> tonne (units.hpp contract)
      std::string lab = e.has("label") && e.at("label").isString()
                            ? e.at("label").asString()
                            : ("mass" + std::to_string(doc.massLabel.size()));
      doc.model.masses.push_back(pm);
      doc.massLabel.push_back(lab);
    }
  }

  return doc;
}

// Load a model from a file path. `lib` (optional) is the joint-class library
// (see parseModel) used to resolve named joint classes data-driven.
inline ModelDoc loadModelFile(const std::string& path,
                              const JointLibrary* lib = nullptr) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("model_io: cannot open '" + path + "'");
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::size_t slash = path.find_last_of('/');
  return parseModel(ss.str(), lib, slash == std::string::npos ? "" : path.substr(0, slash));
}

// ---------------------------------------------------------------------------
// Serialization: ModelDoc -> the input-YAML schema. Deterministic and stable
// so a generated model file supports a --check round-trip.
// ---------------------------------------------------------------------------
namespace detail_io {
inline std::string fnum(double v) {
  std::ostringstream os;
  os.precision(10);
  os << v;
  return os.str();
}
// Round-trip precision, for values that are re-checked to 1e-12 on the way
// back in (support frames, span-load bounds), which ten figures would not survive.
inline std::string fnum17(double v) {
  std::ostringstream os;
  os.precision(17);
  os << v;
  return os.str();
}
inline const std::string& lab_at(const std::vector<std::string>& v, std::size_t i) {
  return v[i];
}

// Render the optional SOLVER-IGNORED role/tags of an entity id as trailing flow
// fields (", role: R", ", tags: [a, b]") for a `{...}` entry. Emits nothing when
// both are empty, so an untagged deck round-trips byte-identically.
inline std::string role_tags_flow(const std::vector<std::string>& roles,
                                  const std::vector<std::vector<std::string>>& tags,
                                  std::size_t id) {
  std::ostringstream o;
  if (id < roles.size() && !roles[id].empty()) o << ", role: " << roles[id];
  if (id < tags.size() && !tags[id].empty()) {
    o << ", tags: [";
    for (std::size_t i = 0; i < tags[id].size(); ++i)
      o << (i ? ", " : "") << tags[id][i];
    o << "]";
  }
  return o.str();
}

// Serialize one end's finite springs as a flow map `{ka: .., krz: ..}` (only the
// present/finite DOFs; a rigid DOF is simply omitted). Round-trips through
// parse_end_springs.
inline std::string end_springs_flow(const EndSprings& s) {
  std::ostringstream o;
  o << "{";
  bool first = true;
  auto emit = [&](const char* name, const std::optional<double>& v) {
    if (!v.has_value()) return;
    if (!first) o << ", ";
    first = false;
    o << name << ": " << fnum(*v);
  };
  emit("ka", s.ka);   emit("ksy", s.ksy); emit("ksz", s.ksz);
  emit("krx", s.krx); emit("kry", s.kry); emit("krz", s.krz);
  if (s.block.has_value()) {
    o << (first ? "" : ", ") << "block: [";
    for (std::size_t r = 0; r < 6; ++r) {
      o << (r ? ", " : "") << "[";
      for (std::size_t c = 0; c < 6; ++c) o << (c ? ", " : "") << fnum17((*s.block)[r][c]);
      o << "]";
    }
    o << "]";
  }
  o << "}";
  return o.str();
}
}  // namespace detail_io

// The joint class "in effect" across a model, for the report / CLI summary:
// "rigid" if every member is rigid, a single class name if all members share it,
// else "mixed". Reads doc.memberJointLabel (falls back to "rigid" when unlabeled).
inline std::string dominantJointClass(const ModelDoc& doc) {
  std::string cls;
  for (std::size_t i = 0; i < doc.model.members.size(); ++i) {
    std::string lab = (i < doc.memberJointLabel.size() && !doc.memberJointLabel[i].empty())
                          ? doc.memberJointLabel[i]
                          : "rigid";
    if (cls.empty()) cls = lab;
    else if (cls != lab) return "mixed";
  }
  return cls.empty() ? "rigid" : cls;
}

// The shape recorded for section `id`, or nullptr when there is none or when
// the solver's numbers have since been changed and no longer match it.
inline const SectionShape* shapeOf(const ModelDoc& doc, const Section& s) {
  const std::size_t i = static_cast<std::size_t>(s.id);
  if (i >= doc.sectionShape.size() || !doc.sectionShape[i].has_value()) return nullptr;
  const SectionShape& g = *doc.sectionShape[i];
  return g.A == s.A && g.Iy == s.Iy && g.Iz == s.Iz && g.J == s.J ? &g : nullptr;
}

inline std::string serializeModel(const ModelDoc& doc) {
  using detail_io::fnum;
  const Model& m = doc.model;
  std::ostringstream o;
  o << "# loadpath model — schema in loadpath/README.md.\n";
  o << "# Units: N, mm, MPa, rad. Datum: the model's declared frame.\n";
  o << "units: {force: N, length: mm, stress: MPa}\n\n";
  // Optional SOLVER-IGNORED archetype tag (analyzer seam; @design 2026-07-21).
  if (!doc.archetype.empty()) o << "archetype: " << doc.archetype << "\n\n";

  o << "materials:\n";
  for (const Material& mat : m.materials) {
    o << "  - id: " << doc.materialLabel[mat.id] << "\n";
    if (mat.ply.has_value()) {
      o << "    E1_MPa: " << fnum(mat.E) << "\n    E2_MPa: " << fnum(mat.ply->E2) << "\n    poisson12: " << fnum(mat.nu)
        << "\n    G12_MPa: " << fnum(mat.shearModulus()) << "\n    G13_MPa: " << fnum(mat.ply->G13)
        << "\n    G23_MPa: " << fnum(mat.ply->G23) << "\n";
      if (const auto& k = mat.strength)
        o << "    Xt_MPa: " << fnum(k->Xt) << "\n    Xc_MPa: " << fnum(k->Xc) << "\n    Yt_MPa: " << fnum(k->Yt)
          << "\n    Yc_MPa: " << fnum(k->Yc) << "\n    S12_MPa: " << fnum(k->S) << "\n";
    } else {
      o << "    E_MPa: " << fnum(mat.E) << "\n";
      o << "    poisson: " << fnum(mat.nu) << "\n";
    }
    if (!mat.ply.has_value() && mat.G.has_value()) o << "    G_MPa: " << fnum(*mat.G) << "\n";
    if (mat.density.has_value())
      o << "    density_tonne_mm3: " << fnum(*mat.density) << "\n";
    if (mat.alpha != 0.0) o << "    alpha_per_K: " << fnum(mat.alpha) << "\n";
    if (mat.id < static_cast<int>(doc.materialYield.size()) &&
        doc.materialYield[mat.id] > 0.0)
      o << "    yield_MPa: " << fnum(doc.materialYield[mat.id]) << "\n";
  }
  if (!m.laminates.empty()) {
    o << "\nlaminates:\n";
    for (const Laminate& l : m.laminates) {
      o << "  - id: " << doc.laminateLabel[static_cast<std::size_t>(l.id)] << "\n    plies:\n";
      for (const Ply& p : l.plies)
        o << "      - {material: " << doc.materialLabel[static_cast<std::size_t>(p.material)] << ", t_mm: " << fnum(p.t)
          << ", angle_deg: " << fnum(p.angleDeg) << "}\n";
    }
  }
  o << "\nsections:\n";
  for (const Section& s : m.sections) {
    o << "  - id: " << doc.sectionLabel[s.id] << "\n";
    if (const SectionShape* g = shapeOf(doc, s)) {
      o << "    shape: " << g->kind << "\n";
      if (g->D > 0.0) o << "    D_mm: " << fnum(g->D) << "\n";
      if (g->h > 0.0) o << "    h_mm: " << fnum(g->h) << "\n    b_mm: " << fnum(g->b) << "\n";
      if (g->t > 0.0) o << "    t_mm: " << fnum(g->t) << "\n";
      if (g->r > 0.0) o << "    r_mm: " << fnum(g->r) << "\n";
      if (g->rIn > 0.0) o << "    r_in_mm: " << fnum(g->rIn) << "\n";
      if (!g->points.empty()) {
        o << "    points_mm: [";
        for (std::size_t k = 0; k < g->points.size(); ++k)
          o << (k ? ", " : "") << "[" << fnum(g->points[k][0]) << ", " << fnum(g->points[k][1]) << "]";
        o << "]\n    closed: " << (g->closed ? "true" : "false") << "\n";
      }
    } else {
      o << "    A_mm2: " << fnum(s.A) << "\n";
      o << "    Iy_mm4: " << fnum(s.Iy) << "\n";
      o << "    Iz_mm4: " << fnum(s.Iz) << "\n";
      o << "    J_mm4: " << fnum(s.J) << "\n";
    }
    if (s.Asy.has_value()) o << "    Asy_mm2: " << fnum(*s.Asy) << "\n";
    if (s.Asz.has_value()) o << "    Asz_mm2: " << fnum(*s.Asz) << "\n";
  }
  o << "\nnodes:\n";
  for (const Node& n : m.nodes) {
    o << "  - {id: " << doc.nodeLabel[n.id] << ", x: " << fnum(n.x)
      << ", y: " << fnum(n.y) << ", z: " << fnum(n.z)
      << detail_io::role_tags_flow(doc.nodeRole, doc.nodeTags, n.id) << "}\n";
  }
  o << "\nmembers:\n";
  for (const Member& mem : m.members) {
    o << "  - {id: " << doc.memberLabel[mem.id]
      << ", from: " << doc.nodeLabel[mem.fromNode]
      << ", to: " << doc.nodeLabel[mem.toNode]
      << ", section: " << doc.sectionLabel[mem.section]
      << ", material: " << doc.materialLabel[mem.material];
    if (mem.roll.has_value())
      o << ", roll_deg: " << fnum(*mem.roll * 180.0 / units::pi);
    if (mem.offset.has_value())
      o << ", offset_mm: [" << fnum((*mem.offset)[0]) << ", " << fnum((*mem.offset)[1]) << ", "
        << fnum((*mem.offset)[2]) << "]";
    if (mem.sectionEnd.has_value()) {
      auto var = [&](int n) -> const char* {
        if (n == 1) return "linear";
        if (n == 2) return "parabolic";
        if (n == 3) return "cubic";
        throw std::runtime_error("model_io: member " + std::to_string(mem.id) +
                                 ": taper variation must be 1, 2 or 3");
      };
      o << ", section_end: " << doc.sectionLabel[*mem.sectionEnd]
        << ", taper_iy: " << var(mem.iyVariation) << ", taper_iz: " << var(mem.izVariation);
    }
    // Joint: emit only a non-rigid one. A named class round-trips as its name; an
    // unlabeled / custom joint round-trips as explicit per-end rates.
    if (mem.joint.has_value() && !mem.joint->allRigid()) {
      const std::string lab =
          (mem.id < static_cast<int>(doc.memberJointLabel.size()))
              ? doc.memberJointLabel[mem.id]
              : std::string();
      if (lab == "weld_bond")
        o << ", joint: weld_bond";
      else  // "custom" or unlabeled -> explicit per-end rates
        o << ", joint: {end1: " << detail_io::end_springs_flow(mem.joint->end1)
          << ", end2: " << detail_io::end_springs_flow(mem.joint->end2) << "}";
    }
    o << detail_io::role_tags_flow(doc.memberRole, doc.memberTags, mem.id);
    o << "}\n";
  }
  if (!m.shells.empty()) {
    o << "\nshells:\n";
    for (const Shell& sh : m.shells) {
      o << "  - {id: " << doc.shellLabel[sh.id] << ", nodes: [";
      for (std::size_t i = 0; i < 4; ++i) o << (i ? ", " : "") << doc.nodeLabel[sh.nodes[i]];
      if (sh.laminate.has_value()) {
        o << "], laminate: " << doc.laminateLabel[static_cast<std::size_t>(*sh.laminate)];
        if (vnorm(sh.direction) > 0)
          o << ", direction: [" << fnum(sh.direction[0]) << ", " << fnum(sh.direction[1]) << ", "
            << fnum(sh.direction[2]) << "]";
        o << "}\n";
        continue;
      }
      o << "], t_mm: " << fnum(sh.t) << ", material: " << doc.materialLabel[sh.material] << "}\n";
    }
  }
  if (!m.shellLoads.empty()) {
    o << "\nshell_loads:\n";
    for (const ShellLoad& sl : m.shellLoads) {
      o << "  - {shell: " << doc.shellLabel[sl.shell] << ", pressure: " << fnum(sl.pressure)
        << ", wx: " << fnum(sl.wx) << ", wy: " << fnum(sl.wy) << ", wz: " << fnum(sl.wz);
      if (!sl.loadCase.empty()) o << ", case: " << sl.loadCase;
      o << "}\n";
    }
  }
  if (!m.bcs.empty()) {
    o << "\nsupports:\n";
    for (const BoundaryCondition& bc : m.bcs) {
      o << "  - {node: " << doc.nodeLabel[bc.node] << ", fix: [";
      for (int d = 0; d < 6; ++d)
        o << (bc.fixed[d] ? "true" : "false") << (d < 5 ? ", " : "");
      o << "]";
      static const char* const kDof[6] = {"ux", "uy", "uz", "rx", "ry", "rz"};
      bool anyPrescribed = false;
      for (int d = 0; d < 6; ++d)
        if (bc.fixed[d] && bc.prescribed[d] != 0.0) anyPrescribed = true;
      if (anyPrescribed) {
        o << ", prescribed: {";
        bool first = true;
        for (int d = 0; d < 6; ++d) {
          if (!bc.fixed[d] || bc.prescribed[d] == 0.0) continue;
          o << (first ? "" : ", ") << kDof[d] << ": " << fnum(bc.prescribed[d]);
          first = false;
        }
        o << "}";
      }
      if (bc.frame.has_value()) {
        o << ", frame: [";
        for (int r = 0; r < 3; ++r) {
          o << (r ? ", " : "") << "[";
          // Full precision: the frame is re-checked orthonormal to 1e-12.
          for (int c = 0; c < 3; ++c)
            o << (c ? ", " : "") << detail_io::fnum17((*bc.frame)[r][c]);
          o << "]";
        }
        o << "]";
      }
      o << "}\n";
    }
  }
  if (!m.loads.empty()) {
    o << "\nloads:\n";
    for (const NodalLoad& ld : m.loads) {
      o << "  - {node: " << doc.nodeLabel[ld.node]
        << ", Fx: " << fnum(ld.Fx) << ", Fy: " << fnum(ld.Fy)
        << ", Fz: " << fnum(ld.Fz) << ", Mx: " << fnum(ld.Mx)
        << ", My: " << fnum(ld.My) << ", Mz: " << fnum(ld.Mz);
      if (!ld.loadCase.empty()) o << ", case: " << ld.loadCase;
      o << "}\n";
    }
  }
  if (!m.memberLoads.empty()) {
    o << "\nmember_loads:\n";
    for (const MemberLoad& ml : m.memberLoads) {
      o << "  - {member: " << doc.memberLabel[ml.member]
        << ", wx: " << fnum(ml.wx) << ", wy: " << fnum(ml.wy)
        << ", wz: " << fnum(ml.wz)
        << ", frame: " << (ml.localFrame ? "local" : "global");
      // Bounds at full precision, since they are checked against the member
      // length to 1e-12. A `b` at the member's far end is written as no `b`
      // at all, so rounding the node coordinates cannot push it past L.
      if (ml.a != 0.0) o << ", a: " << detail_io::fnum17(ml.a);
      if (ml.b.has_value()) {
        double L = -1.0;
        for (const Member& mem : m.members) {
          if (mem.id != ml.member) continue;
          const Node* ni = nullptr;
          const Node* nj = nullptr;
          for (const Node& n : m.nodes) {
            if (n.id == mem.fromNode) ni = &n;
            if (n.id == mem.toNode) nj = &n;
          }
          if (ni != nullptr && nj != nullptr)
            L = std::sqrt((nj->x - ni->x) * (nj->x - ni->x) + (nj->y - ni->y) * (nj->y - ni->y) +
                          (nj->z - ni->z) * (nj->z - ni->z));
        }
        if (!(L > 0.0 && std::fabs(*ml.b - L) <= 1e-12 * L))
          o << ", b: " << detail_io::fnum17(*ml.b);
      }
      if (ml.w2.has_value())
        o << ", wx2: " << fnum((*ml.w2)[0]) << ", wy2: " << fnum((*ml.w2)[1])
          << ", wz2: " << fnum((*ml.w2)[2]);
      if (!ml.loadCase.empty()) o << ", case: " << ml.loadCase;
      o << "}\n";
    }
  }
  if (!m.memberStrains.empty()) {
    o << "\nmember_strains:\n";
    for (const MemberStrain& ms : m.memberStrains) {
      o << "  - {member: " << doc.memberLabel[ms.member]
        << ", eps: " << fnum(ms.eps) << ", dT: " << fnum(ms.dT)
        << ", kappa_y: " << fnum(ms.kappaY) << ", kappa_z: " << fnum(ms.kappaZ);
      if (!ms.loadCase.empty()) o << ", case: " << ms.loadCase;
      o << "}\n";
    }
  }
  if (!m.combinations.empty()) {
    o << "\ncombinations:\n";
    for (const LoadCombination& c : m.combinations) {
      o << "  - {id: " << c.id << ", factors: {";
      for (std::size_t i = 0; i < c.factors.size(); ++i)
        o << (i ? ", " : "") << c.factors[i].first << ": "
          << detail_io::fnum17(c.factors[i].second);
      o << "}}\n";
    }
  }
  if (!doc.casePoints.empty()) {
    o << "\ncase_points:\n";
    for (const auto& kv : doc.casePoints)
      o << "  " << kv.first << ": " << doc.nodeLabel[kv.second] << "\n";
  }
  if (!m.masses.empty()) {
    o << "\nmasses:\n";
    for (std::size_t i = 0; i < m.masses.size(); ++i) {
      const PointMass& pm = m.masses[i];
      const double kg = pm.mass / units::kg_to_tonne;  // tonne -> kg for output
      o << "  - {node: " << doc.nodeLabel[pm.node] << ", mass_kg: " << fnum(kg);
      if (i < doc.massLabel.size())
        o << ", label: " << doc.massLabel[i];
      o << "}\n";
    }
  }
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_MODEL_IO_HPP
