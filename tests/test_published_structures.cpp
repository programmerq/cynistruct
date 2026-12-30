// test_published_structures — the decks in models/published/ against the results
// printed in their sources. Citations and what each deck had to assume are in
// the deck headers; the discussion is docs/published_structures.md.
//
//   (A) NASA CR-4461  four ten-bay trusses, load tested
//   (B) NASA TM-4371  eight-bay truss, load tested
//   (C) NACA TN 872 / 953  riveted monocoque box, torsion tested
//   (E) NASA TP-3007, NACA TN 2637, NACA TN 2581  flat laminates and sandwich
//       plates, tested in compression or under pressure
//   (D) Vieira & Silva  two space frames, another code's results (no test)
//
// Two bars are kept apart. Against the authors' own ANALYSIS the bar is tight.
// Against their MEASUREMENT it is loose, and the difference is printed: it holds
// the test's error and the idealisation's as well as ours. Nothing is fitted to
// either.
//
// Demonstrated failing 2026-12-24 with eleven changes to the decks, listed in
// docs/published_structures.md. A twelfth, removing the cross-frame diagonals in
// (A), passes: neither load works them.
//
// This does NOT validate the solver for vehicle structures. (A) and (B) are
// bolted struts loaded almost purely axially, and (C) is an aircraft box whose
// skin is stood in for by diagonals. No welded joint is tested anywhere here.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <string>

#include "loadpath/buckling.hpp"
#include "loadpath/frequencies.hpp"
#include "loadpath/panel_buckling.hpp"
#include "loadpath/combinations.hpp"
#include "loadpath/model_io.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

const double IN = 25.4, LBF = 4.4482216152605;

struct Solved {
  ModelDoc doc;
  Model model;
  Result r;
  double u(const std::string& node, int dof) const {
    for (std::size_t i = 0; i < doc.nodeLabel.size(); ++i)
      if (doc.nodeLabel[i] == node) return r.displacements[6 * i + static_cast<std::size_t>(dof)];
    check_true(false, "node " + node + " exists");
    return 0.0;
  }
};

ModelDoc deck(const std::string& file) {
  return loadModelFile(std::string(LOADPATH_PUBLISHED_DIR) + "/" + file);
}

Solved run(const ModelDoc& doc, const std::string& combo) {
  Solved s;
  s.doc = doc;
  s.model = applyCombination(doc.model, findCombination(doc.model, combo));
  s.r = solve(s.model);
  check_true(s.r.maxPivotRatio < 1e7, combo + ": well conditioned");
  return s;
}

void setSectionArea(ModelDoc& doc, const std::string& label, double factor) {
  bool found = false;
  for (std::size_t i = 0; i < doc.sectionLabel.size(); ++i)
    if (doc.sectionLabel[i] == label) {
      doc.model.sections[i].A *= factor;
      found = true;
    }
  check_true(found, "section " + label + " exists");
}

// ---- (A) NASA CR-4461, Table 5-3 (p. 5-29) -------------------------------
struct Truss {
  double bendFem[2], bendTest[2];      // tip K1, mid K4: in/lbf
  double torFem[2], torTest[6];        // tip, mid; K1..K6, counter-clockwise: in/in-lbf
};

void cr4461() {
  const Truss t[4] = {
      {{1.21e-3, 4.07e-4}, {1.24e-3, 4.52e-4}, {1.74e-5, 8.71e-6},
       {1.58e-5, 1.59e-5, 1.62e-5, 7.77e-6, 7.94e-6, 7.55e-6}},
      {{3.70e-3, 1.18e-3}, {3.81e-3, 1.24e-3}, {1.68e-5, 8.38e-6},
       {1.60e-5, 1.58e-5, 1.74e-5, 8.42e-6, 8.68e-6, 8.00e-6}},
      {{2.17e-3, 7.05e-4}, {2.34e-3, 7.98e-4}, {1.94e-5, 9.68e-6},
       {1.99e-5, 2.10e-5, 2.07e-5, 1.01e-5, 8.94e-6, 1.16e-5}},
      {{1.51e-3, 4.99e-4}, {1.52e-3, 5.32e-4}, {1.81e-5, 9.07e-6},
       {1.71e-5, 1.61e-5, 1.74e-5, 8.35e-6, 8.43e-6, 8.21e-6}}};
  double bendErr = 0, torErr = 0;
  std::printf("  NASA CR-4461          ours      their FEM  their test   ours/test\n");
  for (int s = 0; s < 4; ++s) {
    const ModelDoc doc = deck("nasa_cr4461_section" + std::to_string(s + 1) + ".yaml");
    const std::string name = "CR-4461 section " + std::to_string(s + 1);
    const Solved b = run(doc, "bending"), q = run(doc, "torsion");
    // Section 4 bending: with the measured longeron stiffness the deck is 1.7%
    // off their FEM; with the nominal 260,300 lb/in of the same Table 3-7 it is
    // within 0.5%, like the other three. Their Section 4 model probably kept the
    // nominal value (inferred; the report does not say).
    ModelDoc asTheirs = doc;
    if (s == 3) setSectionArea(asTheirs, "longeron", 260300.0 / 264236.0);
    const Solved bf = run(asTheirs, "bending");
    const char* station[2] = {"11", "6"};
    for (int i = 0; i < 2; ++i) {
      const std::string at = station[i], where = name + " station " + at;
      const double w = b.u("TL" + at, 2) / IN;
      const double y = std::fabs(q.u("TR" + at, 2)) / IN;
      check_rel(bf.u("TL" + at, 2) / IN, t[s].bendFem[i], 0.005, where + " bending vs FEM");
      check_rel(y, t[s].torFem[i], 0.005, where + " torsion vs FEM");
      const double test = t[s].bendTest[i];
      std::printf("    section %d %s bend  %.3e  %.3e  %.3e   %.3f\n", s + 1, i ? "mid" : "tip", w,
                  t[s].bendFem[i], test, w / test);
      check_true(w / test > 0.87 && w / test < 1.0, where + " bending: up to 13% stiffer than test");
      bendErr += std::fabs(test - w) / test / 8.0;
      double mean = 0;
      for (int k = 0; k < 3; ++k) {
        mean += t[s].torTest[3 * i + k] / 3.0;
        torErr += std::fabs(t[s].torTest[3 * i + k] - y) / t[s].torTest[3 * i + k] / 24.0;
      }
      std::printf("    section %d %s twist %.3e  %.3e  %.3e   %.3f\n", s + 1, i ? "mid" : "tip", y,
                  t[s].torFem[i], mean, y / mean);
    }
  }
  std::printf("    mean error vs test: bending %.1f%% (theirs 5.7%%), torsion %.1f%% (theirs 7.61%%)\n",
              100 * bendErr, 100 * torErr);
  check_near(bendErr, 0.057, 0.01, "CR-4461 mean bending error matches the authors' own (p. 5-28)");
  check_near(torErr, 0.0761, 0.01, "CR-4461 mean torsion error matches the authors' own (p. 5-28)");
}

// ---- (B) NASA TM-4371, p. 9 -----------------------------------------------
void tm4371() {
  const double P = 269.32;
  for (const double E : {10.0, 10.6}) {  // the report gives no modulus
    ModelDoc doc = deck("nasa_tm4371_reference_truss.yaml");
    for (std::size_t i = 0; i < doc.materialLabel.size(); ++i)
      if (doc.materialLabel[i] == "tube") {
        doc.model.materials[i].E *= E / 10.0;
      }
    const Solved s = run(doc, "side");
    const double y = 0.5 * (s.u("bt7", 1) + s.u("bb7", 1)) / IN;
    const double x = 0.5 * (s.u("bt7", 0) + s.u("bb7", 0)) / IN;
    const double slope = -P / y;
    double axial = 0;
    for (std::size_t e = 0; e < s.model.members.size(); ++e) {
      const Member& m = s.model.members[e];
      const Node &a = s.model.nodes[m.fromNode], &b = s.model.nodes[m.toNode];
      const double L = std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) +
                                 (a.z - b.z) * (a.z - b.z));
      const double N = s.r.memberForces[e].fLocal[0];
      axial += N * N * L / (2.0 * s.model.materials[m.material].E * s.model.sections[m.section].A);
    }
    const double work = 0.5 * -P / 2 * LBF * (s.u("ft6", 1) + s.u("fb6", 1));
    std::printf("  NASA TM-4371 (E %.1fe6 psi): %.1f lbf/in (test 445, their FEM 446); "
                "cross drift %.4f in (theirs -0.0178); axial energy %.1f%% (theirs 99%%)\n",
                E, slope, x, 100 * axial / work);
    check_true(slope / 445.0 > 0.99 && slope / 445.0 < 1.065, "TM-4371 slope: 1 to 6% above test");
    check_rel(x, -0.0178, 0.05, "TM-4371 drift across the load from the lacing");
    // They print "99 percent" for a deformed shape that includes gravity; this
    // deck has no self weight, so only "nearly all axial" is comparable.
    // Their Table 1, p. 14: six frequencies measured and computed.
    const Vibration v = vibrate(doc.model, 6);
    check_true(v.trustworthy() && v.rigid == 0, "TM-4371: frequencies converged and complete");
    const double test[6] = {6.79, 7.00, 24.84, 31.88, 33.15, 47.18}, fem[6] = {6.77, 7.02, 24.41, 31.38, 32.93, 46.60};
    for (int k = 0; k < 6; ++k) {
      std::printf("    %d: %6.2f Hz (test %.2f, their FEM %.2f)\n", k + 1, v.modes.at(k).hz, test[k], fem[k]);
      check_rel(v.modes.at(k).hz, test[k], 0.04, "TM-4371 frequency");
    }
    check_true(axial / work > 0.985 && axial / work < 1.0, "TM-4371 strain energy is nearly all axial");
  }
}

// ---- (C) NACA TN 872 p. 19, TN 953 p. 4 -----------------------------------
void tn872() {
  const Solved s = run(deck("naca_tn872_monocoque_box.yaml"), "torsion");
  const double T = 1000.0;                              // in-lbf
  double th[6];
  for (int i = 0; i < 6; ++i) {
    const std::string k = std::to_string(4 * i);
    th[i] = (s.u("TR" + k, 2) - s.u("TL" + k, 2)) / (24.0 * IN);
  }
  const double theory[3] = {1.05e-9, 1.64e-9, 1.79e-9};  // end, second, centre bay
  for (int i = 0; i < 3; ++i) {
    const double rate = (th[i + 1] - th[i]) / 19.0 / T;
    std::printf("  NACA TN 872 bay %d: %.3e rad/in per in-lbf (their theory %.2e)\n", i + 1, rate, theory[i]);
    check_rel(rate, theory[i], 0.0125, "TN 872 bay " + std::to_string(i + 1) + " twist vs theory");
  }
  const double GJ = T * 57.0 / (th[4] - th[1]);          // between bulkheads 1 and 4
  std::printf("  NACA TN 953: %.3g lbf-in^2 between bulkheads 1 and 4 (test 5.40e8), ratio %.3f\n", GJ, GJ / 540e6);
  check_true(GJ / 540e6 > 1.05 && GJ / 540e6 < 1.15, "TN 953: about 10% stiffer than test");
}

// The same box with its skins as sheet. Stresses are TN 872's theory, pp. 20 and
// 22, which it reports as agreeing closely with the measured ones.
void tn872Sheet() {
  const Solved s = run(deck("naca_tn872_monocoque_box_sheet.yaml"), "torsion");
  auto turn = [&](const char* k) {  // bulkheads 1 and 4 are stations 2 and 5
    const std::string a = std::string("n") + k;
    return (s.u(a + "_6_3", 2) - s.u(a + "_0_3", 2)) / (24.0 * IN);
  };
  const double GJ = 1000.0 * 57.0 / (turn("5") - turn("2"));
  std::printf("  NACA TN 953, sheet: %.3g lbf-in^2 (test 5.40e8), ratio %.3f\n", GJ, GJ / 540e6);
  check_near(GJ / 540e6, 1.0, 0.02, "TN 953: sheet box stiffness against the test");
  auto shear = [&](const std::string& id, double t) {  // psi per in-lbf
    for (std::size_t i = 0; i < s.doc.shellLabel.size(); ++i)
      if (s.doc.shellLabel[i] == id)
        return std::fabs(s.r.shellForces[i].mean().N[2]) / (t * IN) / (LBF / IN / IN) / 1000.0;
    check_true(false, "shell " + id + " exists");
    return 0.0;
  };
  const double cover = shear("cover3_2_1.2.2", 0.026), web = shear("web3_1_1.2.2", 0.075);
  std::printf("  NACA TN 872, centre bay shear, psi per in-lbf: cover %.4f (0.0651), web %.4f (0.0329)\n", cover, web);
  check_rel(cover, 0.0651, 0.02, "TN 872 cover shear stress");
  check_rel(web, 0.0329, 0.02, "TN 872 web shear stress");
  // Buckling torque. Covers: TN 872 p. 22, 34,700 in-lbf with simply supported
  // edges, 58,200 clamped, seen at 40,800 near the middle of the box. Webs: TN 953
  // p. 17, 9100 psi, and p. 5, seen at 250,000 in-lbf.
  double box = 1e30, coverT = 1e30, webT = 1e30;
  for (const PanelCheck& c : checkPanels(s.doc, s.r)) {
    const double T = 1000 * c.factor;
    box = std::min(box, T);
    if (c.label.rfind("cover3_", 0) == 0) coverT = std::min(coverT, T);
    if (c.label.rfind("web3_1", 0) == 0) webT = std::min(webT, T);
    if (c.label == "cover3_2_1") check_rel(T, 34700, 0.02, "TN 872 cover buckling, supported edges");
    if (c.label == "web3_1_1") check_rel(T * web, 9100, 0.02, "TN 953 web buckling stress");
  }
  std::printf("  NACA box, estimated buckling, in-lbf: any panel %.0f, middle covers %.0f (seen 40,800), webs %.0f (seen 250,000)\n",
              box, coverT, webT);
  check_true(coverT < 40800 && coverT > 0.7 * 40800, "covers: estimate is below the test, within 30%");
  check_true(webT > 250000 && webT < 1.15 * 250000, "webs: a linear answer is high once the covers have buckled");
}

// Two sheet structures that were tested to buckling. Both decks are coarse enough
// to run here and read a little high for it; docs/published_structures.md has the
// finer meshes.
void buckled() {
  const Solved box = run(deck("naca_tn2414_post_box.yaml"), "bending");
  const Buckling b = buckle(box.doc.model, box.r, 1);
  check_true(b.trustworthy(), "TN 2414: converged and complete");
  const double M = b.modes.at(0).factor;  // million in-lbf
  std::printf("  NACA TN 2414 post-stiffened box: buckles at %.3g million in-lbf (test 2.47, theory 2.52)\n", M);
  check_near(M / 2.47, 1.18, 0.02, "TN 2414 buckling moment on the shipped mesh");
  // p. 2: I = 192.2 in^4, so 1e6 in-lbf strains the cover's middle plane by M c / E I.
  const double sigma = 1e6 * 2.933 / 192.2;
  for (std::size_t i = 0; i < box.doc.shellLabel.size(); ++i)
    if (box.doc.shellLabel[i] == "top3_2.2.2")
      check_rel(-box.r.shellForces[i].mean().N[0] / (0.365 * IN) / (LBF / IN / IN), sigma, 0.02, "TN 2414 cover stress");

  ModelDoc p = deck("naca_tn856_stringer_panel.yaml");
  const Buckling s = buckle(p.model, solve(p.model), 1);
  check_true(s.trustworthy(), "TN 856: converged and complete");
  const double strain = s.modes.at(0).factor;
  std::printf("  NACA TN 856 panels 7-9: buckles at a strain of %.3g e-4 (tests 3.3, 2.5, 2.0; theory 2.5)\n", strain);
  check_true(strain > 2.0 && strain < 3.3, "TN 856: inside the spread of the three tests");
}

// ---- (E) flat laminates and sandwich plates -------------------------------

// NASA TP-3007: six laminates, without a hole and with one 3 in across. `theory` is
// the report's own analysis, Table 8, of the plates without.
struct Laminated {
  const char* name;
  double load, stiff, holeLoad, holeStiff;  // Tables 2 to 7, lbf and lbf/in
  double theoryLoad, theoryShortening;      // Table 8, lbf and in
};

// The holed plate with a hole `d` inches across: each node slides along its ray.
ModelDoc withHole(ModelDoc doc, double d) {
  const double half = 9.5 / 2 * IN;
  for (Node& n : doc.model.nodes) {
    const double size = std::max(std::fabs(n.x), std::fabs(n.y)), r = std::hypot(n.x, n.y) / size;  // r: the ray's slope
    const double out = (size - 1.5 * IN / r) / (half - 1.5 * IN / r);  // 0 at the hole, 1 at the rim
    const double to = (1 - out) * d / 2 * IN / r + out * half;
    n.x *= to / size, n.y *= to / size;
  }
  return doc;
}

void tp3007() {
  const Laminated rows[] = {{"p0", 9256, 2020460, 7689, 1266500, 9272, 0.004556},
                            {"p90", 2292, 133066, 1690, 125131, 2473, 0.014050},
                            {"p0_90", 6950, 955427, 6207, 532187, 6544, 0.005875},
                            {"p30", 10105, 764796, 8894, 675404, 9898, 0.011759},
                            {"p45", 9651, 388964, 8314, 275011, 10962, 0.029268},
                            {"p60", 5790, 202888, 4874, 149485, 5944, 0.027752}};
  struct Answer {
    double load, stiff;
  };
  auto answer = [&](ModelDoc doc, const std::string& laminate) {
    LaminateId id = -1;
    for (std::size_t i = 0; i < doc.laminateLabel.size(); ++i)
      if (doc.laminateLabel[i] == laminate) id = static_cast<LaminateId>(i);
    check_true(id >= 0, "laminate " + laminate + " exists");
    for (Shell& sh : doc.model.shells) sh.laminate = id, sh.t = laminateThickness(findLaminate(doc.model, id));
    const Result r = solve(doc.model);
    double push = 0;  // on the end pushed in by 0.001 in
    for (const BoundaryCondition& bc : doc.model.bcs)
      if (bc.prescribed[0] != 0) push -= r.reactions[6 * static_cast<std::size_t>(bc.node)] / LBF;
    const Buckling b = buckle(doc.model, r, 1);
    check_true(b.trustworthy(), "TP-3007 " + laminate + ": converged and complete");
    return Answer{push * b.modes.at(0).factor, push / 0.001};
  };
  const ModelDoc whole = deck("nasa_tp3007_plate.yaml"), hole = deck("nasa_tp3007_plate_hole.yaml");
  std::printf("  NASA TP-3007, ours / test       whole: load  stiffness    3 in hole: load  stiffness   whole, ours / theirs\n");
  double mean[4] = {};
  for (const Laminated& row : rows) {
    const Answer w = answer(whole, row.name), h = answer(hole, row.name);
    const double got[4] = {w.load / row.load, w.stiff / row.stiff, h.load / row.holeLoad, h.stiff / row.holeStiff};
    const double theirs = w.load / row.theoryLoad, stiff = w.stiff / (row.theoryLoad / row.theoryShortening);
    std::printf("    %-6s %6.0f lbf %8.3f %8.3f %20.3f %8.3f %14.3f %8.3f\n", row.name, w.load, got[0], got[1], got[2], got[3], theirs, stiff);
    for (int k = 0; k < 4; ++k) mean[k] += got[k] / 6;
    const std::string what = std::string("TP-3007 ") + row.name;
    check_near(theirs, 1.015, 0.02, what + ": buckling against the report's analysis; this mesh reads 1 to 3% high");
    check_rel(stiff, 1.0, 0.002, what + ": stiffness against the report's analysis");
    check_near(got[0], 1.0, 0.15, what + ": buckling against the test");
    check_near(got[2], 1.0, 0.10, what + ": buckling with a hole against the test");
  }
  std::printf("    mean %26.3f %8.3f %20.3f %8.3f\n", mean[0], mean[1], mean[2], mean[3]);
  // What a small hole costs has a closed form. The hole's edge moves (1 + n) s a / E1
  // along the load, n = sqrt(2 (sqrt(E1 / E2) - nu12) + E1 / G12), so the plate gives
  // pi a^2 (1 + n) / (W L) more (derived here from the edge stress, Lekhnitskii's 1 + n).
  for (const char* name : {"p0", "p90"}) {
    const bool along = std::string(name) == "p0";
    const double e1 = along ? 18.5 : 1.6, e2 = along ? 1.6 : 18.5, nu = along ? 0.35 : 0.35 * 1.6 / 18.5;
    const double n = std::sqrt(2 * (std::sqrt(e1 / e2) - nu) + e1 / 0.832);
    const double left = 1 / (1 + std::acos(-1.0) * 0.25 * (1 + n) / (9.5 * 9.5));
    const double got = answer(withHole(hole, 1), name).stiff / answer(whole, name).stiff;
    std::printf("    %-6s a 1 in hole leaves %.3f of the stiffness, closed form %.3f\n", name, got, left);
    check_near(got, left, 0.01, std::string("small hole, ") + name);
  }
  ModelDoc soft = whole;
  soft.model.materials[0].ply->G13 /= 2, soft.model.materials[0].ply->G23 /= 2;
  check_near(mean[0], 1.0, 0.05, "TP-3007: mean buckling load against the tests");
  check_near(mean[2], 1.0, 0.05, "TP-3007: mean buckling load with a hole against the tests");
  std::printf("    halving the shear moduli the report does not give: %.4f\n", answer(soft, "p0").load / answer(whole, "p0").load);
}

// One deck stands for every plate of a sandwich table: same mesh, other sizes.
ModelDoc resized(const ModelDoc& doc, double tf, double hc, double a, double b) {
  ModelDoc out = doc;
  double x = 0, y = 0;
  for (const Node& n : doc.model.nodes) x = std::max(x, n.x), y = std::max(y, n.y);
  for (Node& n : out.model.nodes) n.x *= a * IN / x, n.y *= b * IN / y;
  for (NodalLoad& f : out.model.loads) f.Fx *= b * IN / y;  // per length of the loaded end
  std::vector<Ply>& p = out.model.laminates.at(0).plies;
  p.at(0).t = p.at(2).t = tf * IN, p.at(1).t = hc * IN;
  for (Shell& sh : out.model.shells) sh.t = (2 * tf + hc) * IN;
  return out;
}

void sandwiches() {
  // NACA TN 2637, Table 3: one plate of each size. tf, hc, a, b [in], then its
  // theory and the test [lbf/in].
  const double push[][6] = {{0.012, 0.247, 33.00, 39.82, 178, 167}, {0.013, 0.246, 32.44, 39.86, 188, 176},
                            {0.013, 0.243, 23.02, 35.98, 203, 193}, {0.013, 0.247, 19.01, 28.85, 294, 301},
                            {0.013, 0.243, 16.02, 23.84, 377, 379}, {0.014, 0.257, 14.00, 20.80, 516, 558},
                            {0.013, 0.254, 12.01, 18.88, 539, 554}, {0.014, 0.249, 10.99, 16.57, 615, 618}};
  const ModelDoc c = deck("naca_tn2637_sandwich_compression.yaml");
  double mean = 0;
  std::printf("  NACA TN 2637, buckling [lbf/in]: ours, its theory, test\n");
  for (const auto& p : push) {
    const ModelDoc d = resized(c, p[0], p[1], p[2], p[3]);
    const Buckling b = buckle(d.model, solve(d.model), 1);
    check_true(b.trustworthy(), "TN 2637: converged and complete");
    const double N = b.modes.at(0).factor;
    std::printf("    %5.2f x %5.2f in  %6.1f %5.0f %5.0f   ours / theory %.3f, ours / test %.3f\n", p[2], p[3], N, p[4], p[5], N / p[4], N / p[5]);
    mean += N / p[5] / 8;
    check_near(N / p[4], 1.02, 0.025, "TN 2637: buckling against its theory");
    check_near(N / p[5], 1.0, 0.08, "TN 2637: buckling against the test");
  }
  std::printf("    mean, ours / test %.3f\n", mean);
  check_near(mean, 1.0, 0.03, "TN 2637: mean against the tests");

  // NACA TN 2581, Table I, whole: hc, side [in], pressure [psi], test, theory [in].
  const double press[][5] = {{0.514, 44.20, 0.5408, 0.168, 0.171}, {0.390, 44.20, 0.7211, 0.359, 0.377},
                             {0.501, 38.04, 0.7211, 0.123, 0.134}, {0.381, 38.04, 0.6490, 0.189, 0.198},
                             {0.507, 32.04, 0.7211, 0.072, 0.069}, {0.385, 32.04, 0.7211, 0.112, 0.111},
                             {0.503, 28.04, 0.5768, 0.035, 0.034}, {0.388, 28.04, 0.7211, 0.065, 0.066},
                             {0.513, 21.97, 1.803, 0.0460, 0.0422}, {0.390, 21.97, 1.082, 0.0441, 0.0402}};
  const ModelDoc q = deck("naca_tn2581_sandwich_pressure.yaml");
  mean = 0;
  std::printf("  NACA TN 2581, deflection [in]: ours, its theory, test\n");
  for (const auto& p : press) {
    const ModelDoc d = resized(q, 0.032, p[0], p[1], p[1]);
    const Result r = solve(d.model);
    double w = 0;
    for (std::size_t i = 2; i < r.displacements.size(); i += 6) w = std::max(w, std::fabs(r.displacements[i]) / IN * p[2]);
    std::printf("    %5.2f in, core %.3f  %.4f %.4f %.4f   ours / theory %.3f, ours / test %.3f\n", p[1], p[0], w, p[4], p[3], w / p[4], w / p[3]);
    mean += w / p[3] / 10;
    check_near(w / p[4], 0.987, 0.013, "TN 2581: deflection against its theory");
    check_near(w / p[3], 1.0, 0.115, "TN 2581: deflection against the test");
  }
  std::printf("    mean, ours / test %.3f\n", mean);
  check_near(mean, 1.0, 0.03, "TN 2581: mean against the tests");
}

// ---- (D) Vieira & Silva, Tables 13, 14, 16 --------------------------------
struct Row { const char* node; double authors[6], sap[6]; };

// Authors' column: half a unit in the sixth decimal printed (m and rad), with 2%
// slack. SAP2000 column: the same, plus 1e-4 of the frame's largest deflection on
// translations. It needs that: Harrison n2 Y is -0.0221675 here against the
// printed -0.022169 (6.5e-5 relative), and the paper gives neither SAP2000's
// shear modulus nor its shear areas (5/6 A is inferred).
void compare(const Solved& s, const Row& row, bool sap, const std::string& what) {
  for (int d = 0; d < 6; ++d) {
    const double got = s.u(row.node, d) / (d < 3 ? 1000.0 : 1.0);
    double big = 0;
    for (std::size_t i = 0; i < s.doc.nodeLabel.size(); ++i)
      for (int k = 0; k < 3; ++k) big = std::max(big, std::fabs(s.r.displacements[6 * i + k]) / 1000.0);
    const double tol = 0.51e-6 + (sap && d < 3 ? 1e-4 * big : 0.0);
    check_near(got, sap ? row.sap[d] : row.authors[d], tol,
               what + (sap ? " vs SAP2000 " : " vs authors ") + row.node + " dof " + std::to_string(d));
  }
}

void frames(const std::string& file, const std::string& what, std::initializer_list<Row> rows) {
  const ModelDoc doc = deck(file);
  const Solved rigid = run(doc, "elastic");
  ModelDoc shear = doc;                                  // SAP2000 includes shear flexibility
  for (Section& x : shear.model.sections) x.Asy = x.Asz = 5.0 / 6.0 * x.A;
  const Solved flex = run(shear, "elastic");
  for (const Row& row : rows) {
    compare(rigid, row, false, what);
    compare(flex, row, true, what);
  }
  std::printf("  Vieira & Silva, %s: %zu nodes compared with both printed columns\n", what.c_str(), rows.size());
}

}  // namespace

int main() {
  cr4461();
  tm4371();
  tn872();
  tn872Sheet();
  buckled();
  tp3007();
  sandwiches();
  frames("vieira_silva_harrison.yaml", "Harrison frame",
         {{"n2", {0, -.022129, -.007634, -.001945, .000868, -.002676},
           {9.198e-8, -.022169, -.007638, -.001947, .000868, -.002675}},
          {"n3", {.008048, -.000006, -.007636, -.001374, .000449, -.001366},
           {.008046, -5.533e-6, -.007640, -.001375, .000449, -.001366}}});
  frames("vieira_silva_gere_weaver.yaml", "Gere and Weaver frame",
         {{"n1", {-.000001, -.000020, -.000082, -.000541, .000019, -.000640},
           {-1.094e-6, -.00002, -.000082, -.000552, .000019, -.000642}},
          {"n5", {.000234, -.000245, -.000363, .000166, .000234, -.000020},
           {.000235, -.00026, -.000383, .000155, .000233, -.000022}},
          {"n6", {-.001284, -.001972, .000277, .000047, .000037, .000208},
           {-.001299, -.002001, .000289, .000043, .000038, .000209}}});
  return finish("test_published_structures");
}
