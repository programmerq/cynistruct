// test_load_combinations — factored load combinations (combinations.hpp).
//
// The independent witness is superposition. The same 3D frame is written once
// per primary case, with only that case's loads and no case tags at all, and
// solved by the plain solver; the factored sum of those solutions is what a
// combination must reproduce. Nothing on the reference side touches
// combinations.hpp.
//
//   (A) a combination of nodal loads, partial trapezoidal span loads in both
//       frames and a thermal strain equals the factored sum of the separate
//       case solves: displacements, reactions and member end forces;
//   (B) a case the combination does not name contributes nothing;
//   (C) a support settlement is applied once, unscaled: with settlement s,
//       combo = S + sum_k f_k (X_k - S), where S is the settlement alone;
//   (D) refusals: an unlabelled load, an unknown case, a case named twice, a
//       non-finite factor, an unknown combination id, and the YAML shape
//       errors (no id, id twice, no factors, a non-numeric factor);
//   (E) case tags and combinations survive serialize -> parse, and the
//       reparsed deck solves the combination to the same answer.
//
// DEMONSTRATED FAILING (2026-10-18): with applyCombination keeping nodal
// loads in cases the combination does not name, 10 failures across (A), (B)
// and (C); with the member-strain factor left off, 6; with w2 left unscaled,
// 6; with the settlement scaled by the sum of the factors, the 3 (C) rows;
// with the serializer dropping a nodal load's `case:`, (E) aborts on the
// reparsed deck's unlabelled load.
//
// @design 2026-10-18 — load combinations (docs/TODO.md §5).

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

#include "loadpath/combinations.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

// A two-bay 3D frame: columns at the four corners, beams along X and Z, one
// diagonal brace. Fixed bases; a settlement on one base when `settle` != 0.
// `cases` picks which primary cases' loads are written; `tags` writes their
// `case:` fields; `combos` writes the combinations block.
std::string deck(const std::string& cases, bool tags, double settle, bool combos) {
  auto has = [&](const char* c) { return cases.find(c) != std::string::npos; };
  auto tag = [&](const char* c) { return tags ? std::string(", case: ") + c : std::string(); };
  std::string y =
      "materials:\n"
      "  - {id: st, E_MPa: 200000, poisson: 0.3, alpha_per_K: 1.2e-5}\n"
      "sections:\n"
      "  - {id: col, A_mm2: 2400, Iy_mm4: 5.0e6, Iz_mm4: 3.0e6, J_mm4: 4.0e6}\n"
      "  - {id: bm, A_mm2: 1800, Iy_mm4: 4.0e6, Iz_mm4: 1.5e6, J_mm4: 2.5e6}\n"
      "nodes:\n"
      "  - {id: a, x: 0, y: 0, z: 0}\n"
      "  - {id: b, x: 3000, y: 0, z: 0}\n"
      "  - {id: c, x: 0, y: 0, z: 2000}\n"
      "  - {id: d, x: 3000, y: 0, z: 2000}\n"
      "  - {id: e, x: 0, y: 2500, z: 0}\n"
      "  - {id: f, x: 3000, y: 2500, z: 0}\n"
      "  - {id: g, x: 0, y: 2500, z: 2000}\n"
      "  - {id: h, x: 3000, y: 2500, z: 2000}\n"
      "members:\n"
      "  - {id: c1, from: a, to: e, section: col, material: st}\n"
      "  - {id: c2, from: b, to: f, section: col, material: st}\n"
      "  - {id: c3, from: c, to: g, section: col, material: st}\n"
      "  - {id: c4, from: d, to: h, section: col, material: st}\n"
      "  - {id: b1, from: e, to: f, section: bm, material: st}\n"
      "  - {id: b2, from: g, to: h, section: bm, material: st}\n"
      "  - {id: b3, from: e, to: g, section: bm, material: st}\n"
      "  - {id: b4, from: f, to: h, section: bm, material: st}\n"
      "  - {id: br, from: a, to: h, section: bm, material: st}\n"
      "supports:\n"
      "  - {node: a, fix: [true, true, true, true, true, true]}\n"
      "  - {node: c, fix: [true, true, true, true, true, true]}\n"
      "  - {node: d, fix: [true, true, true, true, true, true]}\n";
  if (settle != 0.0)
    y += "  - {node: b, prescribed: {ux: 0, uy: " + std::to_string(settle) +
         ", uz: 0, rx: 0, ry: 0, rz: 0}}\n";
  else
    y += "  - {node: b, fix: [true, true, true, true, true, true]}\n";
  std::string loads, mloads, strains;
  if (has("dead")) {
    loads += "  - {node: g, Fy: -4000" + tag("dead") + "}\n";
    mloads += "  - {member: b1, wy: -2.5" + tag("dead") + "}\n";
    mloads += "  - {member: b3, wy: -1.5, frame: local, a: 200, b: 1700, wy2: -0.5" +
              tag("dead") + "}\n";
  }
  if (has("live")) {
    loads += "  - {node: h, Fy: -6000, Mx: 2.0e5" + tag("live") + "}\n";
    mloads += "  - {member: b2, wy: -1.0, a: 500, b: 2600, wy2: -3.0" + tag("live") + "}\n";
    strains += "  - {member: b4, dT: 35, kappa_y: 2.0e-6" + tag("live") + "}\n";
  }
  if (has("wind")) {
    loads += "  - {node: f, Fx: 9000, Fz: 2500" + tag("wind") + "}\n";
    mloads += "  - {member: c1, wx: 1.2" + tag("wind") + "}\n";
  }
  if (!loads.empty()) y += "loads:\n" + loads;
  if (!mloads.empty()) y += "member_loads:\n" + mloads;
  if (!strains.empty()) y += "member_strains:\n" + strains;
  if (combos)
    y += "combinations:\n"
         "  - {id: uls1, factors: {dead: 1.35, live: 1.5}}\n"
         "  - {id: sls_w, factors: {dead: 1, wind: 0.6}}\n";
  return y;
}

// Largest |a - b| over a vector, relative to the largest |b|.
double relDiff(const Vector& a, const Vector& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    num = std::max(num, std::fabs(a[i] - b[i]));
    den = std::max(den, std::fabs(b[i]));
  }
  return den > 0.0 ? num / den : num;
}

// expected = base + sum_k f_k * (X_k - base), member by member and DOF by DOF.
struct Parts {
  const Result* base;
  std::vector<std::pair<double, const Result*>> terms;
};
Vector combine(const Parts& p, const Vector& (*pick)(const Result&)) {
  Vector out = pick(*p.base);
  for (const auto& t : p.terms) {
    const Vector& x = pick(*t.second);
    const Vector& b = pick(*p.base);
    for (std::size_t i = 0; i < out.size(); ++i) out[i] += t.first * (x[i] - b[i]);
  }
  return out;
}
const Vector& disp(const Result& r) { return r.displacements; }
const Vector& reac(const Result& r) { return r.reactions; }

void compare(const Result& got, const Parts& p, const std::string& tag) {
  check_near(relDiff(got.displacements, combine(p, disp)), 0.0, 1e-11,
             tag + " displacements == factored sum");
  check_near(relDiff(got.reactions, combine(p, reac)), 0.0, 1e-11,
             tag + " reactions == factored sum");
  double worst = 0.0;
  for (std::size_t m = 0; m < got.memberForces.size(); ++m) {
    Vector exp = p.base->memberForces[m].fLocal;
    for (const auto& t : p.terms)
      for (std::size_t i = 0; i < exp.size(); ++i)
        exp[i] += t.first * (t.second->memberForces[m].fLocal[i] -
                             p.base->memberForces[m].fLocal[i]);
    worst = std::max(worst, relDiff(got.memberForces[m].fLocal, exp));
  }
  check_near(worst, 0.0, 1e-10, tag + " member end forces == factored sum");
}

template <typename F>
void refuses(F f, const std::string& what) {
  bool threw = false;
  try {
    f();
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check_true(threw, "refused: " + what);
}

}  // namespace

int main() {
  // (A) and (B): no settlement, so the base solution is zero.
  {
    const Model tagged = parseModel(deck("dead live wind", true, 0.0, true)).model;
    const Result D = solve(parseModel(deck("dead", false, 0.0, false)).model);
    const Result L = solve(parseModel(deck("live", false, 0.0, false)).model);
    const Result W = solve(parseModel(deck("wind", false, 0.0, false)).model);
    const Result Z = solve(parseModel(deck("", false, 0.0, false)).model);

    compare(solveCombination(tagged, findCombination(tagged, "uls1")),
            Parts{&Z, {{1.35, &D}, {1.5, &L}}}, "(A) uls1");
    compare(solveCombination(tagged, findCombination(tagged, "sls_w")),
            Parts{&Z, {{1.0, &D}, {0.6, &W}}}, "(A) sls_w");

    // (B) a combination of dead alone reproduces the dead solve: live and
    // wind are in the deck and must not appear.
    LoadCombination deadOnly{"d", {{"dead", 1.0}}};
    check_near(relDiff(solveCombination(tagged, deadOnly).displacements, D.displacements), 0.0,
               1e-12, "(B) unnamed cases contribute nothing");
    // The deck itself is untouched by applying a combination.
    check_true(tagged.loads.size() == 3 && tagged.memberLoads.size() == 4 &&
                   tagged.memberStrains.size() == 1,
               "(B) the source model keeps every load");
  }

  // (C) settlement on node b, applied once whatever the factors sum to.
  {
    const double s = -2.0;
    const Model tagged = parseModel(deck("dead live wind", true, s, true)).model;
    const Result D = solve(parseModel(deck("dead", false, s, false)).model);
    const Result L = solve(parseModel(deck("live", false, s, false)).model);
    const Result S = solve(parseModel(deck("", false, s, false)).model);
    compare(solveCombination(tagged, findCombination(tagged, "uls1")),
            Parts{&S, {{1.35, &D}, {1.5, &L}}}, "(C) settled uls1");
  }

  // (D) refusals.
  {
    const Model tagged = parseModel(deck("dead live", true, 0.0, false)).model;
    const Model bare = parseModel(deck("dead", false, 0.0, false)).model;
    refuses([&] { applyCombination(bare, {"x", {{"dead", 1.0}}}); }, "an unlabelled load");
    refuses([&] { applyCombination(tagged, {"x", {{"daed", 1.0}}}); }, "an unknown case");
    refuses([&] { applyCombination(tagged, {"x", {{"dead", 1.0}, {"dead", 0.5}}}); },
            "a case named twice");
    refuses([&] {
      applyCombination(tagged, {"x", {{"dead", std::numeric_limits<double>::quiet_NaN()}}});
    }, "a non-finite factor");
    refuses([&] { findCombination(tagged, "uls9"); }, "an unknown combination id");
    const std::string base = deck("dead", true, 0.0, false);
    refuses([&] { parseModel(base + "combinations:\n  - {factors: {dead: 1}}\n"); },
            "a combination with no id");
    refuses([&] {
      parseModel(base + "combinations:\n  - {id: u, factors: {dead: 1}}\n"
                        "  - {id: u, factors: {dead: 2}}\n");
    }, "a combination id defined twice");
    refuses([&] { parseModel(base + "combinations:\n  - {id: u}\n"); },
            "a combination with no factors");
    refuses([&] { parseModel(base + "combinations:\n  - {id: u, factors: {dead: heavy}}\n"); },
            "a non-numeric factor");
  }

  // (E) round trip.
  {
    const ModelDoc doc = parseModel(deck("dead live wind", true, -1.0, true));
    const ModelDoc back = parseModel(serializeModel(doc));
    check_true(back.model.combinations.size() == 2 &&
                   back.model.combinations[0].id == "uls1" &&
                   back.model.combinations[0].factors.size() == 2 &&
                   back.model.combinations[0].factors[1].first == "live" &&
                   back.model.combinations[0].factors[1].second == 1.5,
               "(E) combinations round-trip");
    bool casesKept = back.model.loads.size() == doc.model.loads.size();
    for (std::size_t i = 0; casesKept && i < doc.model.loads.size(); ++i)
      casesKept = back.model.loads[i].loadCase == doc.model.loads[i].loadCase;
    for (std::size_t i = 0; casesKept && i < doc.model.memberLoads.size(); ++i)
      casesKept = back.model.memberLoads[i].loadCase == doc.model.memberLoads[i].loadCase;
    casesKept = casesKept && back.model.memberStrains[0].loadCase == "live";
    check_true(casesKept, "(E) case tags round-trip");
    const Result a = solveCombination(doc.model, findCombination(doc.model, "uls1"));
    const Result b = solveCombination(back.model, findCombination(back.model, "uls1"));
    check_near(relDiff(b.displacements, a.displacements), 0.0, 1e-9,
               "(E) reparsed deck solves uls1 the same");
  }

  return finish("test_load_combinations");
}
