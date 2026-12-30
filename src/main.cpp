// main.cpp — thin CLI for the cynistruct load-path solver.
//
// @design 2026-07-20 — WIRING ONLY (AGENTS.md host-main rule): parse args, call
// the unit-tested header helpers (model_io / loadcases / report / svg_view /
// frame_gen), write files, print a summary. No decision logic lives here.
//
// Usage:
//   loadpath <model.yaml> --case bending|torsion|point [--load N] --out <prefix>
//       -> writes <prefix>.txt, <prefix>.json, <prefix>.html; prints a summary.
//   loadpath --solve <model.yaml> [--combination <id>]
//       -> solves the deck's OWN supports and loads (no load case applied) and
//          prints the JSON report to stdout. tools/pynite_compare.py drives it.
//   loadpath --gen-2door <out.yaml>
//       -> regenerates the generic 2-door model file (reproducible generator).

#include <cstdio>
#include <fstream>
#include <string>

#include "loadpath/combinations.hpp"
#include "loadpath/diagnostics.hpp"
#include "loadpath/frame_gen.hpp"
#include "loadpath/joint_library.hpp"
#include "loadpath/joint_payoff.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/buckling.hpp"
#include "loadpath/frequencies.hpp"
#include "loadpath/report.hpp"
#include "loadpath/scenario_cases.hpp"
#include "loadpath/standalone_svg.hpp"
#include "loadpath/svg_view.hpp"

using namespace loadpath;

namespace {

int usage() {
  std::fprintf(stderr,
      "usage: loadpath <model.yaml> --case <case> [opts] --out <prefix>\n"
      "  <case>: bending|torsion|point            (stiffness cases; --load N)\n"
      "          accel|brake|corner|bump          (inertial g-field; --g <g>)\n"
      "          frontal                          (crash analog; --g <g>, ~30)\n"
      "          roofcrush                        (FMVSS 216a analog; --swr <v>)\n"
      "  opts:  --load N   applied load [N] for bending/torsion/point\n"
      "         --g <mag>  g-field magnitude [g] for accel/brake/corner/bump/frontal\n"
      "         --swr <v>  strength-to-weight target for roofcrush (216a: 3.0)\n"
      "         --svg      also write <prefix>_geometry.svg + <prefix>_loadpath.svg\n"
      "         --joints <class>  override member joints: rigid | weld_bond\n"
      "                           (default: whatever the model specifies, else rigid)\n"
      "         --joints-lib <f>  joint-class library YAML (default: built-in rates)\n"
      "       loadpath --payoff <model.yaml> [--cases a,b,..] [--joints-lib f] [--out-dir dir]\n"
      "                           rigid-vs-weld_bond payoff table + sensitivity sweep;\n"
      "                           --cases picks the load cases (default bending,torsion,\n"
      "                           accel,frontal,roofcrush);\n"
      "                           writes <dir>/joint_payoff.json + joint_sensitivity.json\n"
      "       loadpath --diagnose <model.yaml> [--case <case>] [--joints-lib f]\n"
      "                           [--expected-rbm <n>]\n"
      "                           model-completeness diagnostics (well-posed / floating /\n"
      "                           under-constrained / mechanism / indefinite); text + JSON.\n"
      "                           With --case, applies that case's supports+loads first\n"
      "                           (so a well-posed deck reports epsilon).\n"
      "                           --expected-rbm <n>: intended zero-energy mode count\n"
      "                           for a support-free deck (default 6). Separate bodies\n"
      "                           are counted as rigid-body modes already; raise it\n"
      "                           for an intended free hinge (e.g. 7 for one).\n"
      "       loadpath --solve <model.yaml> [--joints-lib f] [--combination <id>]\n"
      "                           solve the deck's own supports + loads as written\n"
      "                           (no load case); print the JSON report to stdout.\n"
      "                           --combination <id>: solve the deck's named load\n"
      "                           combination (its factored load cases) instead.\n"
      "       loadpath --buckling <model.yaml> [--case <case> | --combination <id>]\n"
      "                           [--modes <n>] [--joints-lib f]\n"
      "                           the factors on the load at which the structure\n"
      "                           buckles (linear), lowest first; text + JSON.\n"
      "       loadpath --frequencies <model.yaml> [--no-drumming] [--modes <n>]\n"
      "                           [--joints-lib f]\n"
      "                           natural frequencies in Hz and their shapes, with the\n"
      "                           deck's supports or none; loads ignored; text + JSON.\n"
      "                           --no-drumming: panels carry their mass at their\n"
      "                           corners, leaving the whole structure's own modes.\n"
      "       loadpath --section \"{shape: rect_tube, h_mm: 60, b_mm: 40, t_mm: 3}\"\n"
      "                           print a section's stiffness properties and stress\n"
      "                           factors; the braces take what a deck's sections: do.\n"
      "       loadpath --gen-2door <out.yaml>\n");
  return 2;
}

// Human label for a node id (falls back to the raw id).
std::string peakLabel(const ModelDoc& doc, NodeId id) {
  if (id >= 0 && id < static_cast<NodeId>(doc.nodeLabel.size()))
    return doc.nodeLabel[id];
  return std::to_string(id);
}

// Map a --case token to the LoadCase enum. Returns false on an unknown token.
bool parseLoadCase(const std::string& name, LoadCase& out) {
  return parseLoadCaseName(name, out);
}

bool isScenario(LoadCase c) {
  switch (c) {
    case LoadCase::Accel: case LoadCase::Brake: case LoadCase::Corner:
    case LoadCase::Bump: case LoadCase::Frontal: case LoadCase::RoofCrush:
      return true;
    default: return false;
  }
}

bool writeFile(const std::string& path, const std::string& content) {
  std::ofstream out(path);
  if (!out) { std::fprintf(stderr, "error: cannot write '%s'\n", path.c_str()); return false; }
  out << content;
  return true;
}

// Default per-case load magnitude [N] when --load is not given. Only the
// stiffness cases consult this; scenario cases carry their own g/SWR defaults.
double defaultLoad(LoadCase c) {
  switch (c) {
    case LoadCase::Bending: return 6000.0;
    case LoadCase::Torsion: return 3000.0;
    case LoadCase::Point:   return 4000.0;
    default:                return 1000.0;
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::string modelPath, caseName, outPrefix, genPath, jointsOverride, sectionSpec;
  std::string jointsLib, outDir = "reports", payoffCaseList, combinationId;
  bool haveLoad = false, haveG = false, haveSwr = false;
  bool wantSvg = false, wantPayoff = false, wantDiagnose = false, wantSolve = false, wantBuckling = false, wantFrequencies = false;
  double load = 0.0, gMag = 0.0, swr = 0.0;
  bool noDrumming = false;  // --frequencies: panels ride along
  int modes = 0;        // --buckling, --frequencies: how many; 0 for the default
  int expectedRbm = 6;  // --diagnose: intended zero-energy mode count, support-free deck

  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&](const char* what) -> std::string {
      if (i + 1 >= argc) { std::fprintf(stderr, "error: %s needs a value\n", what); std::exit(usage()); }
      return argv[++i];
    };
    if (a == "--case") caseName = next("--case");
    else if (a == "--out") outPrefix = next("--out");
    else if (a == "--load") { load = std::stod(next("--load")); haveLoad = true; }
    else if (a == "--g") { gMag = std::stod(next("--g")); haveG = true; }
    else if (a == "--swr") { swr = std::stod(next("--swr")); haveSwr = true; }
    else if (a == "--svg") wantSvg = true;
    else if (a == "--joints") jointsOverride = next("--joints");
    else if (a == "--joints-lib") jointsLib = next("--joints-lib");
    else if (a == "--payoff") wantPayoff = true;
    else if (a == "--cases") payoffCaseList = next("--cases");
    else if (a == "--diagnose" || a == "--check") wantDiagnose = true;
    else if (a == "--solve") wantSolve = true;
    else if (a == "--buckling") wantBuckling = true;
    else if (a == "--frequencies") wantFrequencies = true;
    else if (a == "--no-drumming") noDrumming = true;
    else if (a == "--modes") {
      modes = std::stoi(next("--modes"));
      if (modes < 1 || modes > 20) { std::fprintf(stderr, "error: --modes must be 1 to 20\n"); return 2; }
    }
    else if (a == "--combination") combinationId = next("--combination");
    else if (a == "--expected-rbm") expectedRbm = std::stoi(next("--expected-rbm"));
    else if (a == "--out-dir") outDir = next("--out-dir");
    else if (a == "--section") sectionSpec = next("--section");
    else if (a == "--gen-2door") genPath = next("--gen-2door");
    else if (a == "-h" || a == "--help") { usage(); return 0; }
    else if (!a.empty() && a[0] == '-') { std::fprintf(stderr, "error: unknown flag '%s'\n", a.c_str()); return usage(); }
    else modelPath = a;
  }

  // Section calculator: one section entry in, its properties out.
  if (!sectionSpec.empty()) {
    try {
      const yaml::Node e = yaml::parse("s: " + sectionSpec).at("s");
      if (!e.isMap() || !e.has("shape")) throw std::runtime_error("--section needs {shape: ..., ...}");
      const SectionShape s = detail_io::parse_shape(e, "--section");
      std::printf("section %s\n", s.kind.c_str());
      std::printf("  A_mm2:  %.10g\n  Iy_mm4: %.10g\n  Iz_mm4: %.10g\n  J_mm4:  %.10g\n",
                  s.A, s.Iy, s.Iz, s.J);
      std::printf("  bending stress per N.mm:  about y %.6g, about z %.6g MPa\n",
                  std::max(s.support(0, 1), s.support(0, -1)) / s.Iy,
                  std::max(s.support(1, 0), s.support(-1, 0)) / s.Iz);
      std::printf("  torsion shear per N.mm:   %.6g MPa\n", s.shearPerTorque);
      return 0;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  // Reproducible generator mode.
  if (!genPath.empty()) {
    if (!writeFile(genPath, serializeModel(generate2door()))) return 1;
    std::printf("wrote generic 2-door model -> %s\n", genPath.c_str());
    return 0;
  }

  // Payoff mode: rigid-vs-weld_bond table + joint-rate sensitivity sweep. Thin
  // wiring — the decision logic lives in joint_payoff.hpp (AGENTS.md host-main).
  if (wantPayoff) {
    if (modelPath.empty()) { std::fprintf(stderr, "error: --payoff needs a model.yaml\n"); return usage(); }
    try {
      JointLibrary lib;
      bool haveLib = false;
      if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
      ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);
      PayoffReport payoff = runPayoff(doc, haveLib ? &lib : nullptr,
                                      payoffCaseList.empty() ? payoffCases()
                                                             : parsePayoffCases(payoffCaseList));
      SweepReport sweep = runSweep(doc, haveLib ? &lib : nullptr);
      if (!writeFile(outDir + "/joint_payoff.json", payoffJson(payoff))) return 1;
      if (!writeFile(outDir + "/joint_sensitivity.json", sweepJson(sweep))) return 1;
      std::printf("loadpath — joint-model payoff (rigid vs weld_bond)\n");
      std::printf("  model:   %s  (%zu members)\n", modelPath.c_str(), doc.model.members.size());
      std::printf("  joints:  %s\n", haveLib ? jointsLib.c_str() : "(built-in weld_bond rates)");
      std::printf("\n%s\n", payoffTable(payoff).c_str());
      std::printf("  rigid asymptote (lambda->inf): bending %.6g N/mm, torsion %.6g N.m/deg\n",
                  sweep.rigidBending, sweep.rigidTorsion);
      std::printf("  wrote:   %s/joint_payoff.json  %s/joint_sensitivity.json\n",
                  outDir.c_str(), outDir.c_str());
      return 0;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  // Solve mode: the deck exactly as written, JSON on stdout. Thin wiring.
  if (wantSolve) {
    if (modelPath.empty()) { std::fprintf(stderr, "error: --solve needs a model.yaml\n"); return usage(); }
    try {
      JointLibrary lib;
      bool haveLib = false;
      if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
      ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);
      // The report reads its applied totals from doc.model, so a combination
      // replaces it with the factored model before the solve.
      if (!combinationId.empty())
        doc.model = applyCombination(doc.model, findCombination(doc.model, combinationId));
      Result res = solve(doc.model);
      requireTrustworthy(doc, doc.model, res);
      std::printf("%s\n", jsonReport(doc, res).c_str());
      return 0;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  // Buckling mode: the deck as written, one combination, or a load case.
  if (wantBuckling) {
    if (modelPath.empty()) { std::fprintf(stderr, "error: --buckling needs a model.yaml\n"); return usage(); }
    try {
      if (!caseName.empty() && !combinationId.empty()) throw std::runtime_error("give --case or --combination, not both");
      JointLibrary lib;
      bool haveLib = false;
      if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
      ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);
      Result res;
      if (!caseName.empty()) {
        LoadCase which;
        if (!parseLoadCase(caseName, which)) throw std::runtime_error("unknown --case '" + caseName + "'");
        if (!haveLoad) load = defaultLoad(which);
        CaseResult cr;
        if (isScenario(which)) {
          ScenarioParams sp;
          if (haveG) sp.gMag = gMag;
          if (haveSwr) sp.swr = swr;
          cr = runScenario(doc, which, sp);
        } else {
          cr = runCase(doc, which, load);
        }
        doc = caseDoc(doc, cr);
        res = cr.result;
      } else {
        if (!combinationId.empty())
          doc.model = applyCombination(doc.model, findCombination(doc.model, combinationId));
        res = solve(doc.model);
        requireTrustworthy(doc, doc.model, res);
      }
      const Buckling b = buckle(doc.model, res, modes ? static_cast<std::size_t>(modes) : 3);
      std::printf("%s\n%s\n", bucklingText(doc, res, b).c_str(), bucklingJson(doc, res, b).c_str());
      return b.trustworthy() ? 0 : 1;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  // Natural frequencies: the deck's own supports, no loads.
  if (wantFrequencies) {
    if (modelPath.empty()) { std::fprintf(stderr, "error: --frequencies needs a model.yaml\n"); return usage(); }
    if (!caseName.empty() || !combinationId.empty()) {
      std::fprintf(stderr, "error: --frequencies ignores loads, so takes no --case or --combination\n");
      return 2;
    }
    try {
      JointLibrary lib;
      bool haveLib = false;
      if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
      const ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);
      const std::size_t count = modes ? static_cast<std::size_t>(modes) : 6;
      const Vibration v = noDrumming ? bodyFrequencies(doc, count) : vibrate(doc.model, count);
      std::printf("%s\n%s\n", vibrationText(doc, v).c_str(), vibrationJson(doc, v).c_str());
      return v.trustworthy() ? 0 : 1;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  // Diagnostics mode: model-completeness checks (B1/B3/B4/B5). Thin wiring —
  // decision logic lives in diagnostics.hpp (AGENTS.md host-main rule). Optional
  // --case applies that case's supports+loads (via the same builders) so a
  // well-posed deck also reports the post-solve epsilon; without --case the bare
  // (typically unsupported) deck is diagnosed as-is.
  if (wantDiagnose) {
    if (modelPath.empty()) { std::fprintf(stderr, "error: --diagnose needs a model.yaml\n"); return usage(); }
    try {
      JointLibrary lib;
      bool haveLib = false;
      if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
      ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);

      lp::diag::DiagnosticsReport rep;
      if (!caseName.empty()) {
        LoadCase which;
        if (!parseLoadCase(caseName, which)) { std::fprintf(stderr, "error: unknown --case '%s'\n", caseName.c_str()); return usage(); }
        if (!haveLoad) load = defaultLoad(which);
        CaseResult cr;
        if (isScenario(which)) {
          ScenarioParams sp;
          if (haveG) sp.gMag = gMag;
          if (haveSwr) sp.swr = swr;
          cr = runScenario(doc, which, sp, false);  // describe it, do not refuse it
        } else {
          cr = runCase(doc, which, load, false);
        }
        rep = lp::diag::diagnose(cr.model, &doc, &cr.result, expectedRbm);
      } else {
        rep = lp::diag::diagnose(doc.model, &doc, nullptr, expectedRbm);
      }

      std::printf("model:   %s  (%zu nodes, %zu members)%s%s\n", modelPath.c_str(),
                  doc.model.nodes.size(), doc.model.members.size(),
                  doc.archetype.empty() ? "" : "  archetype=", doc.archetype.c_str());
      std::printf("%s", lp::diag::diagnosticsText(rep).c_str());
      std::printf("\n%s\n", lp::diag::diagnosticsJson(rep).c_str());
      return 0;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }

  if (modelPath.empty() || caseName.empty() || outPrefix.empty()) return usage();

  LoadCase which;
  if (caseName == "bending") which = LoadCase::Bending;
  else if (caseName == "torsion") which = LoadCase::Torsion;
  else if (caseName == "point") which = LoadCase::Point;
  else if (caseName == "accel") which = LoadCase::Accel;
  else if (caseName == "brake") which = LoadCase::Brake;
  else if (caseName == "corner") which = LoadCase::Corner;
  else if (caseName == "bump") which = LoadCase::Bump;
  else if (caseName == "frontal") which = LoadCase::Frontal;
  else if (caseName == "roofcrush") which = LoadCase::RoofCrush;
  else { std::fprintf(stderr, "error: unknown --case '%s'\n", caseName.c_str()); return usage(); }

  if (!haveLoad) load = defaultLoad(which);

  try {
    JointLibrary lib;
    bool haveLib = false;
    if (!jointsLib.empty()) { lib = loadJointLibraryFile(jointsLib); haveLib = true; }
    ModelDoc doc = loadModelFile(modelPath, haveLib ? &lib : nullptr);

    // Optional joint-class override (applies to ALL members) — previews the
    // rigid-vs-weld_bond payoff without editing the model file. Default: keep
    // whatever the model specifies. Resolves data-driven from the library when
    // one is given, else joint.hpp's built-in rates.
    if (!jointsOverride.empty()) {
      std::optional<MemberJoint> oj;
      std::string label;
      if (jointsOverride == "rigid") { label = "rigid"; }
      else if (haveLib && lib.has(jointsOverride)) {
        MemberJoint mj = lib.resolve(jointsOverride);
        if (!mj.allRigid()) oj = mj;
        label = jointsOverride;
      } else {
        const JointClass jc = jointClassFromString(jointsOverride);
        if (jc != JointClass::Rigid) oj = jointFromClass(jc);
        label = jointClassName(jc);
      }
      for (std::size_t i = 0; i < doc.model.members.size(); ++i) {
        doc.model.members[i].joint = oj;
        if (i < doc.memberJointLabel.size()) doc.memberJointLabel[i] = label;
        else doc.memberJointLabel.push_back(label);
      }
    }

    // Route to the right builder: stiffness cases via runCase, scenario /
    // crash-analog cases via runScenario (mass-driven).
    CaseResult cr;
    if (isScenario(which)) {
      ScenarioParams sp;
      if (haveG) sp.gMag = gMag;
      if (haveSwr) sp.swr = swr;
      cr = runScenario(doc, which, sp);
    } else {
      cr = runCase(doc, which, load);
    }

    // Report against the model that was actually SOLVED, not the base deck.
    const ModelDoc rdoc = caseDoc(doc, cr);
    const std::string txt = textReport(rdoc, cr.result);
    const std::string json = jsonReport(rdoc, cr.result);
    const std::string html = htmlReport(doc, cr);  // does the swap itself
    if (!writeFile(outPrefix + ".txt", txt)) return 1;
    if (!writeFile(outPrefix + ".json", json)) return 1;
    if (!writeFile(outPrefix + ".html", html)) return 1;
    if (wantSvg) {
      if (!writeFile(outPrefix + "_geometry.svg", standaloneGeometrySvg(doc))) return 1;
      if (!writeFile(outPrefix + "_loadpath.svg", standaloneLoadPathSvg(doc, cr))) return 1;
    }

    const std::string archTag = doc.archetype.empty() ? std::string() : ("  [archetype: " + doc.archetype + "]");
    std::printf("loadpath — %s\n", cr.description.c_str());
    std::printf("  model:     %s%s  (%zu nodes, %zu members)\n", modelPath.c_str(),
                archTag.c_str(), doc.model.nodes.size(), doc.model.members.size());
    std::printf("  joints:    %s\n", dominantJointClass(doc).c_str());
    if (which == LoadCase::Torsion) {
      std::printf("  stiffness: %.6g %s\n", cr.stiffness, cr.stiffnessUnit.c_str());
      std::printf("  twist:     %.6g deg (couple %.6g N over track)\n", cr.twistDeg, cr.appliedLoad);
    } else if (isScenario(which)) {
      std::printf("  total mass:%.6g kg\n", cr.totalMassTonne * 1000.0);
      if (which == LoadCase::RoofCrush) {
        std::printf("  platen:    SWR %.4g x weight -> %.6g N along n=(%.4f,%.4f,%.4f) [5deg/25deg]\n",
                    cr.swr, cr.appliedLoad, cr.platenNormal[0], cr.platenNormal[1], cr.platenNormal[2]);
        std::printf("  peak defl: %.6g mm (roof node %s)\n", cr.peakDeflection, peakLabel(doc, cr.peakNode).c_str());
        std::printf("  stiffness: %.6g %s (elastic);  SWR/mm slope: %.6g /mm\n",
                    cr.stiffness, cr.stiffnessUnit.c_str(), cr.swrSlope);
      } else {
        std::printf("  g-field:   %.4g g along (%.3f,%.3f,%.3f) -> %.6g N total inertial force\n",
                    cr.gMagnitude, cr.gDir[0], cr.gDir[1], cr.gDir[2], cr.totalInertialForce);
        std::printf("  peak defl: %.6g mm (node %s)\n", cr.peakDeflection, peakLabel(doc, cr.peakNode).c_str());
      }
      std::printf("  reaction sum (F): %.6g %.6g %.6g N  (== -applied, equilibrium)\n",
                  cr.reactionForceSum[0], cr.reactionForceSum[1], cr.reactionForceSum[2]);
    } else {
      std::printf("  stiffness: %.6g %s\n", cr.stiffness, cr.stiffnessUnit.c_str());
      std::printf("  deflection:%.6g mm (load %.6g N)\n", cr.deflection, cr.appliedLoad);
    }
    if (!rdoc.model.shells.empty()) {
      std::printf("  peak sheet stress: %s\n", peakSheetLine(shellLoadPaths(rdoc, cr.result)).c_str());
      for (const std::string& line : bucklingSummary(rdoc, checkPanels(rdoc, cr.result)))
        std::printf("  %s\n", line.c_str());
    }
    std::printf("  peak stress: %s\n", peakStressLine(memberLoadPaths(rdoc, cr.result)).c_str());
    std::printf("  wrote:     %s.txt  %s.json  %s.html\n",
                outPrefix.c_str(), outPrefix.c_str(), outPrefix.c_str());
    if (wantSvg)
      std::printf("  wrote:     %s_geometry.svg  %s_loadpath.svg\n",
                  outPrefix.c_str(), outPrefix.c_str());
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
}
