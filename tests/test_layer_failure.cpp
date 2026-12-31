// test_layer_failure.cpp — when a fibre layer first fails (layer_failure.hpp).
//
//   (A) each way of failing alone, together with shear, and which one wins
//   (B) MEASURED: one carbon-epoxy sheet pulled at seven angles to its fibres,
//       Sinclair & Chamis (1977), NASA TP-1081, Tables I and II, p. 13,
//       https://ntrs.nasa.gov/citations/19780005195, through a deck and a solve
//   (C) a cross-ply sheet: the layer that fails first, by hand, in both reports
//   (D) decks refused, and written out and read back
//
// @design 2026-12-31

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "loadpath/layer_failure.hpp"
#include "loadpath/report.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

constexpr double kKsi = 6.894757;  // MPa
const double pi = std::acos(-1.0);

std::string num(double v) {
  char s[40];
  std::snprintf(s, sizeof s, "%.12g", v);
  return s;
}

// A 100 mm square of `plies`, fibres at 0 along (cos, sin) of `angle`, pulled along x
// by 1 MPa over its whole thickness `t`. Supports hold it without straining it.
std::string deck(const std::string& materials, const std::string& plies, double angle, double t) {
  const std::string half = num(0.5 * 100 * t);
  return "units: {force: N, length: mm, stress: MPa}\nmaterials:\n" + materials + "laminates:\n  - {id: skin, plies: [" + plies + "]}\n" +
         "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 100, y: 0, z: 0}\n  - {id: c, x: 100, y: 100, z: 0}\n  - {id: d, x: 0, y: 100, z: 0}\n"
         "shells:\n  - {id: q, nodes: [a, b, c, d], laminate: skin, direction: [" + num(std::cos(angle)) + ", " + num(std::sin(angle)) + ", 0]}\n" +
         "supports:\n  - {node: a, fix: [true, true, true, false, false, false]}\n  - {node: b, fix: [false, true, true, false, false, false]}\n"
         "  - {node: c, fix: [false, false, true, false, false, false]}\n"
         "loads:\n  - {node: a, Fx: -" + half + "}\n  - {node: d, Fx: -" + half + "}\n  - {node: b, Fx: " + half + "}\n  - {node: c, Fx: " + half + "}\n";
}

const char* kTape =
    "  - {id: tape, E1_MPa: 130000, E2_MPa: 10000, poisson12: 0.3, G12_MPa: 5000, G13_MPa: 5000, G23_MPa: 3500,"
    " Xt_MPa: 1500, Xc_MPa: 1200, Yt_MPa: 40, Yc_MPa: 200, S12_MPa: 70}\n";

void refused(const std::string& text, const std::string& why) {
  try {
    parseModel(text);
  } catch (const std::exception& e) {
    return check_true(std::string(e.what()).find(why) != std::string::npos, "refused for its own reason: " + why + ", got " + e.what());
  }
  check_true(false, "refused: " + why);
}

std::string swapped(std::string s, const std::string& a, const std::string& b) {
  const std::size_t at = s.find(a);
  check_true(at != std::string::npos, "test deck has " + a);
  return s.replace(at, a.size(), b);
}

}  // namespace

int main() {
  // ---- (A) ----
  {
    const PlyStrength k{1500, 1200, 40, 200, 70};
    auto is = [&](std::array<double, 3> s, double factor, const std::string& mode) {
      const LayerFailure f = layerFailure(k, s);
      check_rel(f.factor, factor, 1e-12, mode);
      check_true(f.mode == mode, mode + ", not " + f.mode);
    };
    is({750, 0, 0}, 2, "fibres pulled");
    is({-600, 0, 0}, 2, "fibres pressed");
    is({0, 20, 0}, 2, "matrix pulled");
    is({0, -100, 0}, 2, "matrix pressed");
    is({900, 0, 56}, 1, "fibres pulled");    // 0.6 and 0.8
    is({0, 24, -56}, 1, "matrix pulled");    // whichever way the shear goes
    is({0, -120, 56}, 1, "matrix pressed");
    is({-1200, 0, 35}, 1, "fibres pressed");  // shear leaves this one alone
    is({1500, 20, 0}, 1, "fibres pulled");
    is({150, 80, 0}, 0.5, "matrix pulled");
    check_true(!std::isfinite(layerFailure(k, {0, 0, 0}).factor), "no stress, no failure");
  }

  // ---- (B) ----
  {
    // Table I, the laboratory's own values where it has them; pressed strengths are
    // the maker's and nothing here is pressed hard enough to use them.
    const std::string mod1 = "  - {id: tape, E1_MPa: " + num(34900 * kKsi) + ", E2_MPa: " + num(1120 * kKsi) + ", poisson12: 0.27, G12_MPa: " +
                             num(890 * kKsi) + ", G13_MPa: " + num(890 * kKsi) + ", G23_MPa: " + num(500 * kKsi) + ", Xt_MPa: " + num(81.7 * kKsi) +
                             ", Xc_MPa: " + num(66.2 * kKsi) + ", Yt_MPa: " + num(4.0 * kKsi) + ", Yc_MPa: " + num(29 * kKsi) + ", S12_MPa: " + num(8.0 * kKsi) + "}\n";
    const struct { double deg, ksi; } broke[] = {{5, 55.2}, {10, 49.8}, {15, 28.7}, {30, 12.7}, {45, 7.5}, {60, 5.7}, {75, 4.5}};
    double sum = 0, low = 0, high = 0;
    std::printf("  NASA TP-1081, breaking stress [ksi]:\n");
    for (const auto& b : broke) {
      const ModelDoc doc = parseModel(deck(mod1, "{material: tape, t_mm: 1.42}", b.deg * pi / 180, 1.42));
      const std::vector<LayerPeak> p = layerPeaks(doc, solve(doc.model));
      const double c = std::cos(b.deg * pi / 180), s = std::sin(b.deg * pi / 180);
      check_rel(p.at(0).stress[0], c * c, 1e-6, "along the fibres");
      check_rel(p.at(0).stress[1], s * s, 1e-6, "across them");
      check_rel(std::fabs(p.at(0).stress[2]), s * c, 1e-6, "shear");
      const double got = p.at(0).first.factor / kKsi, off = got / b.ksi - 1;
      std::printf("    %2.0f deg: %5.1f, measured %5.1f (%+.0f%%), %s\n", b.deg, got, b.ksi, 100 * off, p[0].first.mode);
      sum += off, low = std::min(low, off), high = std::max(high, off);
      check_true(p[0].first.mode == std::string(b.deg < 12 ? "fibres pulled" : "matrix pulled"), "which way it fails");
    }
    std::printf("    mean %+.0f%%, %+.0f%% to %+.0f%%\n", 100 * sum / 7, 100 * low, 100 * high);
    check_true(low > -0.19 && high < 0.12, "each within what docs/published_structures.md says");
    check_true(std::fabs(sum / 7 + 0.05) < 0.01, "and their mean");
  }

  // ---- (C) ----
  {
    // Half the thickness along the pull and half across: both strain alike, so by
    // hand from the two layers' stiffness, sideways strain included.
    const std::string text0 = deck(kTape, "{material: tape, t_mm: 0.5}, {material: tape, t_mm: 1, angle_deg: 90}, {material: tape, t_mm: 0.5}", 0, 2);
    const ModelDoc doc = parseModel(text0);
    const Result r = solve(doc.model);
    const double d = 1 - 0.3 * 0.3 * 10000 / 130000, q11 = 130000 / d, q22 = 10000 / d, q12 = 0.3 * q22;
    const double a = 0.5 * (q11 + q22), ex = a / (a * a - q12 * q12), ey = -q12 / (a * a - q12 * q12);
    const double pulled = q22 * ex + q12 * ey;  // across the fibres of the middle layer
    const std::vector<LayerPeak> p = layerPeaks(doc, r);
    check_rel(p.at(1).first.factor, 40 / pulled, 1e-6, "the crossways layer cracks at its own strength");
    check_true(p[1].first.mode == std::string("matrix pulled") && p[0].first.factor > p[1].first.factor, "and before the others");
    const std::string text = textReport(doc, r), json = jsonReport(doc, r);
    check_true(text.find("first failure at ") != std::string::npos && text.find("matrix pulled, in skin layer 2, q") != std::string::npos, "text report names it");
    check_true(json.find("\"judged\":true,\"fails_at\":") != std::string::npos && json.find("\"fails_by\":\"matrix pulled\"") != std::string::npos, "so does the JSON");

    Model heavy = doc.model;
    for (NodalLoad& l : heavy.loads) l.Fx *= 1000;
    ModelDoc big = doc;
    big.model = heavy;
    check_true(textReport(big, solve(heavy)).find("FAILS at ") != std::string::npos, "says so when it has failed");

    // A layer without strengths is counted, not passed.
    const std::string foam = "  - {id: foam, E_MPa: 50, poisson: 0.3}\n";
    const ModelDoc some = parseModel(deck(kTape + foam, "{material: tape, t_mm: 1}, {material: foam, t_mm: 5}, {material: tape, t_mm: 1}", 0, 7));
    const Result rs = solve(some.model);
    check_true(textReport(some, rs).find("only 2 of 3 layers give strengths") != std::string::npos, "the core is owned up to");
    check_true(jsonReport(some, rs).find("\"judged\":false,\"fails_at\":null") != std::string::npos, "in the JSON too");
    const ModelDoc none = parseModel(deck(foam, "{material: foam, t_mm: 5}", 0, 5));
    check_true(textReport(none, solve(none.model)).find("not judged: no layer's material gives strengths") != std::string::npos, "none at all");

    // ---- (D) ----
    const ModelDoc again = parseModel(serializeModel(doc));
    const auto &k = again.model.materials.at(0).strength;
    check_true(k && k->Xt == 1500 && k->Xc == 1200 && k->Yt == 40 && k->Yc == 200 && k->S == 70, "every strength comes back");
    refused(swapped(text0, ", Yc_MPa: 200", ""), "Yc_MPa");
    refused(swapped(text0, "Xc_MPa: 1200", "Xc_MPa: -1200"), "Xc_MPa above zero");
    refused(swapped(deck(foam, "{material: foam, t_mm: 5}", 0, 5), "poisson: 0.3", "poisson: 0.3, S12_MPa: 2"), "needs a layer with a grain");
  }
  return finish("test_layer_failure");
}
