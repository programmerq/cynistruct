// test_loadcases — the three spaceframe stiffness cases on the generic 2-door.
//
// @design 2026-07-20 — runs bending, torsion, and point cases through the real
// solver and asserts each produces finite, sign-sensible numbers: bending and
// point deflect downward under a downward load with a positive N/mm stiffness;
// torsion produces a nonzero twist and a positive N.m/deg stiffness. Also
// confirms each solve is non-singular (returns without the mechanism throw).

#include <cmath>

#include "loadpath/frame_gen.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/report.hpp"
#include "loadpath/yaml_lite.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  ModelDoc doc = generate2door();

  // ---- the report must be given the model that was SOLVED ----------------
  // A case copies the deck and adds its own supports and loads. Reporting
  // against the base deck printed an applied-load total of zero beside real
  // reactions, so the report's own equilibrium pair never balanced on any CLI
  // run. caseDoc() is the fix; this is what keeps it fixed.
  {
    const double load = 6000.0;
    CaseResult cr = runCase(doc, LoadCase::Bending, load);
    yaml::Node j =
        yaml::parse("doc: " + jsonReport(caseDoc(doc, cr), cr.result)).at("doc");
    const auto& rt = j.at("reaction_total").seq();
    const auto& at = j.at("applied_total").seq();
    for (int k = 0; k < 3; ++k)
      check_near(rt[k].asDouble() + at[k].asDouble(), 0.0, 1e-6,
                 "case report balances, component " + std::to_string(k));
    check_rel(at[2].asDouble(), -load, 1e-9,
              "case report applied_total Fz = the case's own load");
    // Reporting against the BASE deck is what used to happen, and it does not
    // balance — so the check above is not vacuous.
    yaml::Node jb =
        yaml::parse("doc: " + jsonReport(doc, cr.result)).at("doc");
    check_true(std::fabs(jb.at("applied_total").seq()[2].asDouble()) < 1e-9,
               "reporting against the base deck loses the case's load entirely");
  }

  // ---- bending ----------------------------------------------------------
  {
    CaseResult cr = runCase(doc, LoadCase::Bending, 6000.0);
    check_true(std::isfinite(cr.deflection) && cr.deflection < 0.0,
               "bending: finite downward deflection");
    check_true(std::isfinite(cr.stiffness) && cr.stiffness > 0.0,
               "bending: positive stiffness [N/mm]");
    check_true(cr.stiffnessUnit == "N/mm", "bending: N/mm unit");
  }

  // ---- torsion ----------------------------------------------------------
  {
    CaseResult cr = runCase(doc, LoadCase::Torsion, 3000.0);
    check_true(std::isfinite(cr.twistDeg) && std::fabs(cr.twistDeg) > 0.0,
               "torsion: finite nonzero twist");
    check_true(std::isfinite(cr.stiffness) && cr.stiffness > 0.0,
               "torsion: positive stiffness [N.m/deg]");
    check_true(cr.stiffnessUnit == "N.m/deg", "torsion: N.m/deg unit");
  }

  // ---- point / jacking --------------------------------------------------
  {
    CaseResult cr = runCase(doc, LoadCase::Point, 4000.0);
    check_true(std::isfinite(cr.deflection) && cr.deflection < 0.0,
               "point: finite downward deflection");
    check_true(std::isfinite(cr.stiffness) && cr.stiffness > 0.0,
               "point: positive stiffness [N/mm]");
  }

  // ---- monotonicity: doubling the bending load doubles the deflection ---
  {
    CaseResult a = runCase(doc, LoadCase::Bending, 2000.0);
    CaseResult b = runCase(doc, LoadCase::Bending, 4000.0);
    check_rel(b.deflection, 2.0 * a.deflection, 1e-9, "linear: 2x load -> 2x deflection");
    check_rel(b.stiffness, a.stiffness, 1e-9, "stiffness load-independent (linear)");
  }

  return finish("test_loadcases");
}
