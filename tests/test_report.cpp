// test_report — the text + JSON report writers over a solved model.
//
// @design 2026-07-20 — solves a real model, emits jsonReport(), then RE-PARSES
// that JSON with yaml_lite's flow parser (JSON is a flow subset) and asserts the
// key numbers survive the round-trip and that global force equilibrium is
// reflected (reaction_total + applied_total == 0 componentwise). The text report
// is smoke-checked for the load-path payload it must carry.

#include <cmath>
#include <string>

#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/yaml_lite.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double L = 800.0, E = 68000.0, nu = 0.33, A = 400.0, P = 1000.0;
  const double yield = 214.0;

  // Axially-loaded bar along +X: node A fixed, tip load Fx = +P (tension).
  Model prog;
  prog.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
  prog.sections = {Section{0, A, 1.0e5, 1.0e5, 2.0e5, std::nullopt, std::nullopt}};
  Material pm; pm.id = 0; pm.E = E; pm.nu = nu;
  prog.materials = {pm};
  Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
  prog.members = {mem};
  BoundaryCondition fix; fix.node = 0; fix.fixed = {1, 1, 1, 1, 1, 1};
  prog.bcs = {fix};
  NodalLoad ld; ld.node = 1; ld.Fx = P;
  prog.loads = {ld};

  ModelDoc doc;
  doc.model = prog;
  doc.nodeLabel = {"A", "B"};
  doc.sectionLabel = {"bar"};
  doc.materialLabel = {"al6063"};
  doc.memberLabel = {"m1"};
  doc.materialYield = {yield};

  Result res = solve(prog);

  // Direct load-path extraction: bar in tension carries +P.
  auto lps = memberLoadPaths(doc, res);
  check_true(lps.size() == 1, "one member load path");
  check_rel(lps[0].axialTension, P, 1e-9, "bar axial tension = P");
  check_rel(lps[0].axialStress, P / A, 1e-9, "axial stress = P/A");
  check_rel(lps[0].utilization, (P / A) / yield, 1e-9, "utilization = (P/A)/yield");

  // ---- JSON round-trip via yaml_lite flow parser -------------------------
  const std::string json = jsonReport(doc, res);
  yaml::Node j = yaml::parse("doc: " + json).at("doc");
  check_true(j.isMap(), "json parses to a map");
  check_true(j.at("schema").asString() == "loadpath-report/1", "schema tag");
  check_rel(j.at("peak_abs_axial").asDouble(), P, 1e-9, "json peak_abs_axial = P");

  const auto& jm = j.at("members").seq();
  check_true(jm.size() == 1, "json has 1 member");
  check_rel(jm[0].at("axial").asDouble(), P, 1e-9, "json member axial = P");
  check_true(jm[0].at("id").asString() == "m1", "json member id label");
  check_rel(jm[0].at("axial_stress").asDouble(), P / A, 1e-9, "json axial_stress");

  // ---- equilibrium reflected: reaction_total + applied_total == 0 --------
  const auto& rt = j.at("reaction_total").seq();
  const auto& at = j.at("applied_total").seq();
  check_true(rt.size() == 6 && at.size() == 6, "totals are 6-vectors");
  for (int k = 0; k < 3; ++k)
    check_near(rt[k].asDouble() + at[k].asDouble(), 0.0, 1e-6,
               "force equilibrium component " + std::to_string(k));
  // The reacted Fx must be -P.
  check_rel(rt[0].asDouble(), -P, 1e-9, "reaction_total Fx = -P");

  // ---- the same equilibrium claim with a SPAN load -----------------------
  // The report used to re-scatter m.loads by hand, so a span load would have
  // gone into reaction_total and not into applied_total: the report would show
  // the structure out of balance while the solver was fine. Same cantilever,
  // load moved onto the member.
  {
    const double w = -0.75;  // N/mm along global -Z
    Model sp = prog;
    sp.loads.clear();
    sp.memberLoads.push_back(MemberLoad{0, 0.0, 0.0, w, false});
    ModelDoc sdoc = doc;
    sdoc.model = sp;
    Result sres = solve(sp);
    yaml::Node sj = yaml::parse("doc: " + jsonReport(sdoc, sres)).at("doc");
    const auto& srt = sj.at("reaction_total").seq();
    const auto& sat = sj.at("applied_total").seq();
    for (int k = 0; k < 3; ++k)
      check_near(srt[k].asDouble() + sat[k].asDouble(), 0.0, 1e-6,
                 "span load: force equilibrium component " + std::to_string(k));
    check_rel(sat[2].asDouble(), w * L, 1e-9,
              "span load: applied_total Fz = w L");
  }

  // ---- text report smoke: carries the load-path payload ------------------
  const std::string txt = textReport(doc, res);
  check_true(txt.find("Load path") != std::string::npos, "text has load-path section");
  check_true(txt.find("peak |axial|") != std::string::npos, "text has peak axial");
  check_true(txt.find("Support reactions") != std::string::npos, "text has reactions");

  return finish("test_report");
}
