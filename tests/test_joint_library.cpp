// test_joint_library — the direction-dependent joint-class library
// (data/joints.yaml + joint_library.hpp): it parses, every class resolves, the
// library's weld_bond matches joint.hpp's built-in weldBondEndSprings() (the
// data-driven path agrees with the fallback), the parallel DECOMPOSITION is
// visible (weld_bond.ka ~= adhesive_only.ka + spot_weld_only.ka), coupon-pending
// / rigid DOFs resolve to nullopt, and model_io resolves a class NAME through the
// library. Everything drives the REAL parse/resolve/solve path.

#include <cmath>
#include <string>

#include "loadpath/joint.hpp"
#include "loadpath/joint_library.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

#ifndef LOADPATH_JOINTS_PATH
#error "LOADPATH_JOINTS_PATH must be defined (path to data/joints.yaml)"
#endif

using namespace loadpath;
using namespace lptest;

namespace {
std::string cantYaml(const std::string& jointField) {
  return
      "units: {force: N, length: mm, stress: MPa}\n"
      "materials:\n  - {id: al, E_MPa: 70000, poisson: 0.33}\n"
      "sections:\n  - {id: beam, A_mm2: 1000, Iy_mm4: 3000, Iz_mm4: 3000, J_mm4: 800}\n"
      "nodes:\n  - {id: A, x: 0, y: 0, z: 0}\n  - {id: B, x: 500, y: 0, z: 0}\n"
      "members:\n  - {id: m1, from: A, to: B, section: beam, material: al" +
      jointField + "}\n"
      "supports:\n  - {node: A, fix: [true, true, true, true, true, true]}\n"
      "loads:\n  - {node: B, Fy: 1000}\n";
}
}  // namespace

int main() {
  const JointLibrary lib = loadJointLibraryFile(LOADPATH_JOINTS_PATH);

  // ---- parses + carries all five classes ----------------------------------
  check_true(lib.classes.size() == 5, "library has 5 classes");
  for (const char* name : {"rigid", "weld_bond", "adhesive_only",
                           "spot_weld_only", "rivet_only"})
    check_true(lib.has(name), std::string("library has class ") + name);

  // ---- rigid resolves to an all-rigid (base) joint ------------------------
  check_true(lib.resolve("rigid").allRigid(), "rigid class is all-rigid");

  // ---- weld_bond resolves and MATCHES the built-in weldBondEndSprings() ----
  {
    MemberJoint mj = lib.resolve("weld_bond");
    EndSprings built = weldBondEndSprings();
    check_true(mj.end1.ka.has_value() && mj.end1.krx.has_value() &&
                   mj.end1.kry.has_value() && mj.end1.krz.has_value(),
               "weld_bond has finite ka/krx/kry/krz");
    check_true(!mj.end1.ksy.has_value() && !mj.end1.ksz.has_value(),
               "weld_bond shear held rigid (v1)");
    check_rel(*mj.end1.ka, *built.ka, 1e-3, "library weld_bond ka == built-in");
    check_rel(*mj.end1.krx, *built.krx, 1e-3, "library weld_bond krx == built-in");
    check_rel(*mj.end1.kry, *built.kry, 1e-3, "library weld_bond kry == built-in");
    check_rel(*mj.end1.krz, *built.krz, 1e-3, "library weld_bond krz == built-in");
    // both ends identical (a bonded flange gives at each connected end)
    check_rel(*mj.end2.ka, *mj.end1.ka, 1e-12, "weld_bond end2 == end1");
  }

  // ---- parallel DECOMPOSITION is visible: weld_bond ~= adhesive || fastener -
  {
    MemberJoint wb = lib.resolve("weld_bond");
    MemberJoint ad = lib.resolve("adhesive_only");
    MemberJoint sw = lib.resolve("spot_weld_only");
    check_true(ad.end1.ka.has_value() && sw.end1.ka.has_value(),
               "adhesive_only + spot_weld_only both carry finite axial ka");
    check_rel(*wb.end1.ka, *ad.end1.ka + *sw.end1.ka, 1e-3,
              "weld_bond ka == adhesive_only ka + spot_weld_only ka (springs add)");
    // At the single-weld cell the fastener adds ~0 rotation => weld_bond rot == adhesive rot
    check_rel(*wb.end1.krz, *ad.end1.krz, 1e-9,
              "weld_bond krz == adhesive_only krz (fastener rot = 0 at 1-weld cell)");
  }

  // ---- fastener component: axial finite, rotational coupon-pending (nullopt) -
  {
    const JointClassDef* sw = lib.find("spot_weld_only");
    check_true(sw != nullptr, "spot_weld_only found");
    check_true(sw->ka.spring.has_value(), "spot_weld_only ka is a finite spring");
    check_true(!sw->krz.spring.has_value() && sw->krz.couponRequired,
               "spot_weld_only krz is coupon-pending (nullopt), not a spring");
    check_true(sw->ka.couponRequired, "spot_weld_only ka flagged coupon-required (model-form)");
    // rivet_only ka carries a higher confidence than the fused-nugget weld
    const JointClassDef* rv = lib.find("rivet_only");
    check_true(rv && rv->ka.confidence == "medium", "rivet_only ka confidence = medium");
    const JointClassDef* wb = lib.find("weld_bond");
    check_true(wb && wb->ka.couponRequired, "weld_bond ka flagged coupon-required");
  }

  // ---- model_io resolves a class NAME through the library (data-driven) -----
  {
    // Without a library, an unknown-to-built-in class name would throw; with the
    // library, adhesive_only resolves.
    ModelDoc doc = parseModel(cantYaml(", joint: adhesive_only"), &lib);
    check_true(doc.model.members[0].joint.has_value(),
               "adhesive_only resolves via the library");
    check_true(doc.memberJointLabel[0] == "adhesive_only", "member label = adhesive_only");
    check_rel(*doc.model.members[0].joint->end1.ka, 788268.0, 1e-3,
              "adhesive_only ka from the library");

    // weld_bond via the library equals weld_bond via the built-in fallback
    // (same solved displacements), proving the two paths agree.
    Result viaLib = solve(parseModel(cantYaml(", joint: weld_bond"), &lib).model);
    Result viaBuiltin = solve(parseModel(cantYaml(", joint: weld_bond")).model);
    double d = 0.0;
    for (std::size_t i = 0; i < viaLib.displacements.size(); ++i)
      d = std::max(d, std::fabs(viaLib.displacements[i] - viaBuiltin.displacements[i]));
    check_near(d, 0.0, 1e-6, "library weld_bond solve == built-in weld_bond solve");
  }

  // ---- top-level default class resolves through the library ---------------
  {
    ModelDoc doc = parseModel("joints: adhesive_only\n" + cantYaml(""), &lib);
    check_true(doc.model.members[0].joint.has_value(),
               "top-level default adhesive_only applied via library");
    check_true(dominantJointClass(doc) == "adhesive_only", "dominant class = adhesive_only");
  }

  return finish("test_joint_library");
}
