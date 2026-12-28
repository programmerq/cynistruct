// test_joint_payoff — the headline payoff quantification (joint_payoff.hpp):
// for every load case weld_bond is SOFTER than rigid (correct sign) and both
// metrics are finite; the sensitivity sweep is monotone (stiffer lambda => higher
// stiffness, approaching the rigid asymptote) and the JSON serializes. Drives the
// REAL solve path on the generated 2-door model.

#include <cmath>
#include <string>
#include <vector>

#include "loadpath/frame_gen.hpp"
#include "loadpath/joint_library.hpp"
#include "loadpath/joint_payoff.hpp"
#include "loadpath/model_io.hpp"
#include "test_util.hpp"

#ifndef LOADPATH_JOINTS_PATH
#error "LOADPATH_JOINTS_PATH must be defined (path to data/joints.yaml)"
#endif

using namespace loadpath;
using namespace lptest;

namespace {
bool finitePos(double v) { return std::isfinite(v) && v > 0.0; }
}  // namespace

int main() {
  const JointLibrary lib = loadJointLibraryFile(LOADPATH_JOINTS_PATH);
  const ModelDoc doc = generate2door();  // the generic 2-door fixture

  // ---- payoff: weld_bond <= rigid (softer, correct sign) + finite ----------
  {
    PayoffReport rep = runPayoff(doc, &lib);
    check_true(rep.rows.size() == 5, "payoff covers all 5 cases");
    for (const PayoffRow& r : rep.rows) {
      check_true(finitePos(r.rigid), r.caseName + ": rigid stiffness finite > 0");
      check_true(finitePos(r.weldBond), r.caseName + ": weld_bond stiffness finite > 0");
      check_true(r.weldBond <= r.rigid + 1e-9,
                 r.caseName + ": weld_bond <= rigid (softer joint, correct sign)");
      check_true(r.pctSoftening >= -1e-9,
                 r.caseName + ": % softening non-negative (rigid is the upper bound)");
    }
    // At least one case must show a MEANINGFUL softening (not all numerically flat)
    // — the payoff is real, not round-off.
    bool anyReal = false;
    for (const PayoffRow& r : rep.rows) if (r.pctSoftening > 1.0) anyReal = true;
    check_true(anyReal, "at least one case softens by > 1% (the payoff is real)");

    // JSON serializes and carries the honesty note + a case.
    std::string js = payoffJson(rep);
    check_true(js.find("\"schema\":\"loadpath-joint-payoff/1\"") != std::string::npos,
               "payoff JSON has schema");
    check_true(js.find("pct_softening") != std::string::npos, "payoff JSON has pct_softening");
    check_true(js.find("bending") != std::string::npos, "payoff JSON has the bending case");
  }

  // ---- a caller-chosen case list: order kept, bad lists refused -----------
  {
    const std::vector<LoadCase> picked = parsePayoffCases("bump,torsion");
    check_true(picked.size() == 2 && picked[0] == LoadCase::Bump &&
                   picked[1] == LoadCase::Torsion,
               "--cases bump,torsion parses in order");
    PayoffReport rep = runPayoff(doc, &lib, picked);
    check_true(rep.rows.size() == 2 && rep.rows[0].caseName == "bump" &&
                   rep.rows[1].caseName == "torsion",
               "payoff runs exactly the listed cases, in order");
    for (const char* bad : {"", "bending,", "bending,warp", "torsion,torsion"}) {
      bool threw = false;
      try {
        parsePayoffCases(bad);
      } catch (const std::exception&) {
        threw = true;
      }
      check_true(threw, std::string("--cases '") + bad + "' is refused");
    }
  }

  // ---- built-in fallback (no library) matches library within tolerance -----
  {
    PayoffReport viaLib = runPayoff(doc, &lib);
    PayoffReport viaBuiltin = runPayoff(doc, nullptr);
    check_true(viaLib.rows.size() == viaBuiltin.rows.size(), "same case count");
    for (std::size_t i = 0; i < viaLib.rows.size(); ++i)
      check_rel(viaLib.rows[i].weldBond, viaBuiltin.rows[i].weldBond, 1e-3,
                viaLib.rows[i].caseName + ": library weld_bond == built-in");
  }

  // ---- sensitivity sweep: monotone toward the rigid asymptote --------------
  {
    SweepReport sw = runSweep(doc, &lib);
    check_true(sw.points.size() >= 5, "sweep has several lambda points");
    check_true(finitePos(sw.rigidBending) && finitePos(sw.rigidTorsion),
               "rigid asymptote finite > 0");
    // Monotone non-decreasing in lambda (stiffer rates => stiffer frame).
    for (std::size_t i = 1; i < sw.points.size(); ++i) {
      check_true(sw.points[i].bendingStiffness >= sw.points[i - 1].bendingStiffness - 1e-6,
                 "bending stiffness non-decreasing in lambda");
      check_true(sw.points[i].torsionStiffness >= sw.points[i - 1].torsionStiffness - 1e-6,
                 "torsion stiffness non-decreasing in lambda");
    }
    // Every point is at or below the rigid asymptote (rigid is lambda->infinity).
    for (const SweepPoint& p : sw.points) {
      check_true(p.bendingStiffness <= sw.rigidBending + 1e-6,
                 "sweep bending <= rigid asymptote");
      check_true(p.torsionStiffness <= sw.rigidTorsion + 1e-6,
                 "sweep torsion <= rigid asymptote");
    }
    // The stiffest sampled lambda approaches rigid; the softest is far below it
    // (the mechanism: soft joints grow the reduction). Uses the sorted grid.
    const SweepPoint& soft = sw.points.front();
    const SweepPoint& stiff = sw.points.back();
    check_true(stiff.bendingPctSoft < soft.bendingPctSoft,
               "stiff lambda softens LESS than soft lambda (mechanism sign)");
    check_true(soft.bendingPctSoft > stiff.bendingPctSoft + 5.0,
               "soft lambda reduction is substantially larger (joint-dominated)");

    std::string js = sweepJson(sw);
    check_true(js.find("loadpath-joint-sensitivity/1") != std::string::npos,
               "sweep JSON has schema");
    check_true(js.find("rigid_asymptote") != std::string::npos, "sweep JSON has rigid asymptote");
    check_true(js.find("literature_band_pct") != std::string::npos,
               "sweep JSON references the literature band");
  }

  return finish("test_joint_payoff");
}
