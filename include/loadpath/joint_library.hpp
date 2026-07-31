#ifndef LOADPATH_JOINT_LIBRARY_HPP
#define LOADPATH_JOINT_LIBRARY_HPP

// joint_library.hpp — parse the direction-dependent JOINT-CLASS library
// (loadpath/data/joints.yaml) into resolvable MemberJoint rates, so a class NAME
// in a model YAML or the CLI `--joints` flag resolves DATA-DRIVEN, not hardcoded.
//
// @design 2026-07-20 — the library is the source of truth for named joint
// classes when present; joint.hpp's built-in weldBondEndSprings() stays the
// FALLBACK when the file is absent (so the base tests need no data file). The two
// agree numerically — cross-checked by test_joint_library.
//
// Schema (documented in loadpath/data/joints.yaml):
//   units:   {axial, shear, torsion, bending}   # advisory labels
//   classes: [ {id, description?, parallel_of?, rates: {ka, ksy, ksz, krx, kry, krz}} ]
//     each rate: {value: <num|null>, rigid?: bool, coupon_test_required?: bool,
//                 confidence?: str, provenance?: str, units?: str}
//
// Resolution rule (informs-not-certifies honesty): a DOF becomes a FINITE spring
// only if its `value` is a positive number AND `rigid` is not true. `rigid: true`
// and a `null` value (coupon-pending) both resolve to nullopt — the rigid base
// (spec §1.3). So a fastener-only class whose rotational rates are coupon-pending
// resolves rotationally rigid; such component classes are a DECOMPOSITION CATALOG
// (they make weld_bond ~= adhesive_only || fastener visible), not standalone-solve
// classes. Only `rigid` and `weld_bond` are meant to be solved directly.

#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/joint.hpp"
#include "loadpath/yaml_lite.hpp"

namespace loadpath {

// Per-DOF metadata carried from the library (for reporting / audit; the solve
// only consumes `spring`).
struct JointRateInfo {
  std::optional<double> spring;   // finite rate if the DOF is a spring; else nullopt (rigid)
  bool explicitRigid = false;     // `rigid: true` in the file
  bool couponRequired = false;    // `coupon_test_required: true`
  std::string confidence;         // e.g. "low" / "medium" / "high" / "exact" / "pending"
  std::string provenance;         // free-text source note
};

struct JointClassDef {
  std::string id;
  std::string description;
  std::vector<std::string> parallelOf;  // decomposition hint (advisory)
  // The six per-DOF entries, in canonical order ka, ksy, ksz, krx, kry, krz.
  JointRateInfo ka, ksy, ksz, krx, kry, krz;

  // The resolved springs at ONE end (same both ends — a bonded flange gives at
  // each connected end). Coupon-pending / rigid DOFs stay nullopt.
  EndSprings endSprings() const {
    EndSprings s;
    s.ka = ka.spring;   s.ksy = ksy.spring; s.ksz = ksz.spring;
    s.krx = krx.spring; s.kry = kry.spring; s.krz = krz.spring;
    return s;
  }
  MemberJoint joint() const {
    MemberJoint j;
    j.end1 = endSprings();
    j.end2 = endSprings();
    return j;
  }
};

struct JointLibrary {
  std::vector<JointClassDef> classes;

  const JointClassDef* find(const std::string& name) const {
    for (const JointClassDef& c : classes)
      if (c.id == name) return &c;
    return nullptr;
  }
  bool has(const std::string& name) const { return find(name) != nullptr; }

  // Resolve a class name to a MemberJoint. Throws if the class is absent.
  MemberJoint resolve(const std::string& name) const {
    const JointClassDef* c = find(name);
    if (!c)
      throw std::runtime_error("joint_library: unknown joint class '" + name + "'");
    return c->joint();
  }
};

namespace detail_joint_lib {

// Parse one rate node `{value: .., rigid: .., coupon_test_required: .., ...}`.
// A bare scalar (number or null) is also accepted as shorthand for `{value: ..}`.
inline JointRateInfo parse_rate(const yaml::Node& n, const std::string& ctx) {
  JointRateInfo r;
  if (n.isNumber()) { r.spring = n.asDouble(); return r; }
  if (n.isNull()) return r;
  if (!n.isMap())
    throw std::runtime_error("joint_library: " + ctx +
                             " must be a number, null, or a {value: ...} map");
  if (n.has("rigid") && n.at("rigid").isBool()) r.explicitRigid = n.at("rigid").asBool();
  if (n.has("coupon_test_required") && n.at("coupon_test_required").isBool())
    r.couponRequired = n.at("coupon_test_required").asBool();
  if (n.has("confidence") && n.at("confidence").isString())
    r.confidence = n.at("confidence").asString();
  if (n.has("provenance") && n.at("provenance").isString())
    r.provenance = n.at("provenance").asString();
  // The spring is finite ONLY for a positive value that is not held rigid.
  if (!r.explicitRigid && n.has("value") && n.at("value").isNumber()) {
    const double v = n.at("value").asDouble();
    if (v < 0.0)
      throw std::runtime_error("joint_library: " + ctx + " value must be >= 0");
    r.spring = v;  // 0 is a release (spec §3); a positive value is a spring rate
  }
  return r;
}

}  // namespace detail_joint_lib

// Parse the joint library (text) into a JointLibrary. Throws on schema violation.
inline JointLibrary parseJointLibrary(const std::string& text) {
  using detail_joint_lib::parse_rate;
  yaml::Node root = yaml::parse(text);
  if (!root.isMap() || !root.has("classes") || !root.at("classes").isSeq())
    throw std::runtime_error("joint_library: top level must have a 'classes' sequence");

  JointLibrary lib;
  for (const yaml::Node& e : root.at("classes").seq()) {
    if (!e.isMap() || !e.has("id") || !e.at("id").isString())
      throw std::runtime_error("joint_library: each class needs a string 'id'");
    JointClassDef c;
    c.id = e.at("id").asString();
    if (e.has("description") && e.at("description").isString())
      c.description = e.at("description").asString();
    if (e.has("parallel_of") && e.at("parallel_of").isSeq())
      for (const yaml::Node& p : e.at("parallel_of").seq())
        if (p.isString()) c.parallelOf.push_back(p.asString());
    if (!e.has("rates") || !e.at("rates").isMap())
      throw std::runtime_error("joint_library: class '" + c.id + "' needs a 'rates' map");
    const yaml::Node& rr = e.at("rates");
    auto get = [&](const char* dof) -> JointRateInfo {
      if (!rr.has(dof)) return JointRateInfo{};  // absent DOF => rigid
      return parse_rate(rr.at(dof), "class '" + c.id + "' rate '" + dof + "'");
    };
    c.ka = get("ka");   c.ksy = get("ksy"); c.ksz = get("ksz");
    c.krx = get("krx"); c.kry = get("kry"); c.krz = get("krz");
    lib.classes.push_back(std::move(c));
  }
  if (lib.classes.empty())
    throw std::runtime_error("joint_library: 'classes' is empty");
  return lib;
}

// Load the joint library from a file path.
inline JointLibrary loadJointLibraryFile(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("joint_library: cannot open '" + path + "'");
  std::ostringstream ss;
  ss << in.rdbuf();
  return parseJointLibrary(ss.str());
}

}  // namespace loadpath

#endif  // LOADPATH_JOINT_LIBRARY_HPP
