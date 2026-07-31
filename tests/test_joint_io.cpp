// test_joint_io — the joint-spring YAML surface: named class, explicit per-DOF
// rates (symmetric + per-end), the top-level `joints:` default, serialize round-
// trip, the report's joint-class field, and the qualitative payoff (weld_bond is
// SOFTER than rigid). Everything drives the REAL parseModel/solve/serialize path.

#include <cmath>
#include <string>

#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {
// A +X cantilever, node A fixed, tip load Fy = P at node B. `jointField` is spliced
// into the member line (e.g. "" or ", joint: weld_bond"); `topDefault` prepends a
// top-level `joints:` line when non-empty.
std::string cantYaml(const std::string& jointField, const std::string& topDefault = "") {
  std::string s;
  if (!topDefault.empty()) s += "joints: " + topDefault + "\n";
  s +=
      "units: {force: N, length: mm, stress: MPa}\n"
      "materials:\n  - {id: al, E_MPa: 70000, poisson: 0.33}\n"
      "sections:\n  - {id: beam, A_mm2: 1000, Iy_mm4: 3000, Iz_mm4: 3000, J_mm4: 800}\n"
      "nodes:\n  - {id: A, x: 0, y: 0, z: 0}\n  - {id: B, x: 500, y: 0, z: 0}\n"
      "members:\n  - {id: m1, from: A, to: B, section: beam, material: al" +
      jointField + "}\n"
      "supports:\n  - {node: A, fix: [true, true, true, true, true, true]}\n"
      "loads:\n  - {node: B, Fy: 1000}\n";
  return s;
}
}  // namespace

int main() {
  // NOTE: the loader default local frame for a +X member is +Z-up; local y is
  // global +Y here, so Fy load bends about local z (Iz). We only compare magnitudes
  // rigid-vs-weld_bond, so the exact frame does not matter.

  // ---- named class parses + sets the member joint + label -----------------
  {
    ModelDoc doc = parseModel(cantYaml(", joint: weld_bond"));
    check_true(doc.model.members.size() == 1, "one member");
    check_true(doc.model.members[0].joint.has_value(), "weld_bond member has a joint");
    check_true(doc.memberJointLabel.size() == 1 && doc.memberJointLabel[0] == "weld_bond",
               "member joint label = weld_bond");
    check_true(dominantJointClass(doc) == "weld_bond", "dominant class = weld_bond");
    // The weld-bond default axial rate is the §2.4 representative ~8.2e5 N/mm.
    check_true(doc.model.members[0].joint->end1.ka.has_value(), "weld_bond has axial spring");
    check_rel(*doc.model.members[0].joint->end1.ka, 8.2e5, 5e-2, "weld_bond ka ~ 8.2e5 N/mm");
  }

  // ---- rigid class (and no joint) leave the member rigid ------------------
  {
    ModelDoc rd = parseModel(cantYaml(", joint: rigid"));
    check_true(!rd.model.members[0].joint.has_value(), "explicit rigid => no joint (base element)");
    ModelDoc nd = parseModel(cantYaml(""));
    check_true(!nd.model.members[0].joint.has_value(), "no joint => rigid");
    check_true(dominantJointClass(nd) == "rigid", "no joint => dominant class rigid");
  }

  // ---- explicit symmetric rates ------------------------------------------
  {
    ModelDoc doc = parseModel(cantYaml(", joint: {ka: 500000, krz: 300000000}"));
    const auto& j = doc.model.members[0].joint;
    check_true(j.has_value(), "explicit-rate member has a joint");
    check_true(j->end1.ka.has_value() && std::fabs(*j->end1.ka - 5e5) < 1e-6, "end1 ka=5e5");
    check_true(j->end2.ka.has_value() && std::fabs(*j->end2.ka - 5e5) < 1e-6, "end2 ka=5e5 (symmetric)");
    check_true(j->end1.krz.has_value() && std::fabs(*j->end1.krz - 3e8) < 1e-3, "end1 krz=3e8");
    check_true(!j->end1.krx.has_value(), "unset DOF (krx) stays rigid");
    check_true(doc.memberJointLabel[0] == "custom", "explicit rates label = custom");
  }

  // ---- explicit per-end rates --------------------------------------------
  {
    ModelDoc doc = parseModel(cantYaml(", joint: {end1: {ka: 400000}, end2: {krz: 200000000}}"));
    const auto& j = doc.model.members[0].joint;
    check_true(j->end1.ka.has_value() && !j->end1.krz.has_value(), "end1 only axial");
    check_true(!j->end2.ka.has_value() && j->end2.krz.has_value(), "end2 only rotational");
  }

  // ---- top-level default class applies to members without override --------
  {
    ModelDoc doc = parseModel(cantYaml("", "weld_bond"));
    check_true(doc.model.members[0].joint.has_value(), "top-level default weld_bond applied");
    check_true(doc.memberJointLabel[0] == "weld_bond", "default label = weld_bond");
  }

  // ---- serialize -> parse -> solve round-trip is stable (weld_bond) -------
  {
    ModelDoc doc = parseModel(cantYaml(", joint: weld_bond"));
    Result r1 = solve(doc.model);
    ModelDoc doc2 = parseModel(serializeModel(doc));
    Result r2 = solve(doc2.model);
    double d = 0.0;
    for (std::size_t i = 0; i < r1.displacements.size(); ++i)
      d = std::max(d, std::fabs(r1.displacements[i] - r2.displacements[i]));
    check_near(d, 0.0, 1e-9, "weld_bond serialize->parse round-trip solution stable");
    // JSON report carries the joint class.
    check_true(jsonReport(doc, r1).find("\"joint_class\":\"weld_bond\"") != std::string::npos,
               "JSON report labels joint_class=weld_bond");
  }

  // ---- round-trip of explicit custom rates -------------------------------
  {
    ModelDoc doc = parseModel(cantYaml(", joint: {end1: {ka: 400000}, end2: {krz: 200000000}}"));
    Result r1 = solve(doc.model);
    ModelDoc doc2 = parseModel(serializeModel(doc));
    Result r2 = solve(doc2.model);
    double d = 0.0;
    for (std::size_t i = 0; i < r1.displacements.size(); ++i)
      d = std::max(d, std::fabs(r1.displacements[i] - r2.displacements[i]));
    check_near(d, 0.0, 1e-9, "custom-rate serialize->parse round-trip stable");
  }

  // ---- PAYOFF: weld_bond is SOFTER than rigid on the same model ----------
  {
    Result rigid = solve(parseModel(cantYaml("")).model);            // no joint
    Result weld = solve(parseModel(cantYaml("", "weld_bond")).model);  // weld_bond default
    const double dRigid = std::fabs(rigid.displacements[7]);  // node B u_y
    const double dWeld = std::fabs(weld.displacements[7]);
    check_true(dWeld > dRigid,
               "weld_bond tip deflection > rigid (softer joint) — the payoff sign");
  }

  return finish("test_joint_io");
}
