// test_panel_buckling.cpp — the closed-form panel check (panel_buckling.hpp).
//
//   (A) plateBucklingFactor against an energy solution written here: deflection
//       as a double sine series, the smallest load that lets the plate bend
//       (Timoshenko's method). One stress at a time, then random mixes.
//   (B) checkPanels on meshed panels: which stress each load gives, elements
//       turned relative to the panel, bays, edges nothing holds.
//   (C) what the reports say, before and after buckling.
// The comparison with the NACA box's measured buckling is in
// test_published_structures.cpp.
//
// @design 2026-12-27

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "loadpath/eigensolver.hpp"
#include "loadpath/panel_buckling.hpp"
#include "loadpath/report.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

constexpr double pi = 3.14159265358979323846;

// Energy solution, simply supported a x b plate, `M` half waves each way.
double energy(double a, double b, double D, const PlateLoad& q, int M = 8) {
  const std::size_t n = static_cast<std::size_t>(M * M);
  // Integrals over 0..1 of (1 - 2t) sin(p pi t) sin(r pi t), and cos(p..) sin(r..).
  auto ramp = [](int p, int r) { return (p + r) % 2 ? 8.0 * p * r / (pi * pi * std::pow(p * p - r * r, 2)) : 0.0; };
  auto cs = [](int p, int r) { return (p + r) % 2 ? 2.0 * r / (pi * (r * r - p * p)) : 0.0; };
  Matrix G(n, n);
  std::vector<double> K(n);
  for (std::size_t i = 0; i < n; ++i) {
    const int m = 1 + int(i) / M, k = 1 + int(i) % M;
    K[i] = D * std::pow(pi, 4) * a * b / 4 * std::pow(m * m / (a * a) + k * k / (b * b), 2);
    for (std::size_t j = 0; j < n; ++j) {
      const int r = 1 + int(j) / M, s = 1 + int(j) % M;
      double g = 0;
      if (m == r) g += std::pow(pi * m / a, 2) * a / 2 * b * (q.bendX * ramp(k, s) + (k == s ? q.x / 2 : 0));
      if (k == s) g += std::pow(pi * k / b, 2) * b / 2 * a * (q.bendY * ramp(m, r) + (m == r ? q.y / 2 : 0));
      g += q.shear * pi * pi * (m * s * cs(m, r) * cs(s, k) + r * k * cs(r, m) * cs(k, s));
      G(i, j) = g;
    }
  }
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) G(i, j) /= std::sqrt(K[i] * K[j]);
  double top = 0;
  for (double v : jacobiEigenSymmetric(G).values) top = std::max(top, v);
  return 1 / top;
}

PlateLoad load(double x, double y, double bx, double by, double s) {
  PlateLoad q;
  q.x = x, q.y = y, q.bendX = bx, q.bendY = by, q.shear = s;
  return q;
}

// A 200 x 100 x 1 steel sheet in X-Y, pulled by `extra`; corners a, b, c, d.
std::string deck(const std::string& panel, const std::string& extra) {
  return "units: {force: N, length: mm, stress: MPa}\n"
         "materials:\n  - {id: m, E_MPa: 200000, poisson: 0.3}\n"
         "sections:\n  - {id: s, shape: round_bar, D_mm: 5}\n"
         "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 200, y: 0, z: 0}\n"
         "  - {id: c, x: 200, y: 100, z: 0}\n  - {id: d, x: 0, y: 100, z: 0}\n"
         "panels:\n  - {id: p, corners: " + panel + ", t_mm: 1, material: m}\n" + extra;
}

// Give every node the displacement of a uniform or bending strain field and
// read the panel back: no loads or supports to get in the way.
PanelCheck strained(const std::string& panel, double exx, double eyy, double gxy, double curve, double fade = 0, double dy = 0) {
  std::string text = deck(panel, "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n");
  if (dy != 0) text.replace(text.find("x: 200, y: 100"), 14, "x: 200, y: " + std::to_string(100 + dy));
  const ModelDoc d = parseModel(text);
  Model m = d.model;
  m.bcs.clear();
  for (const Node& n : m.nodes) {
    BoundaryCondition bc;
    bc.node = n.id;
    bc.fixed = {true, true, n.id != 0, true, true, true};  // the solver wants something free
    const double x = n.x, y = n.y - 50;
    bc.prescribed = {exx * x + fade * x * (x - 200) / 2 + gxy * y / 2 + curve * x * y, eyy * y + gxy * x / 2 - curve * (x * x + 0.3 * y * y) / 2,
                     0, 0, 0, -curve * x};
    m.bcs.push_back(bc);
  }
  return checkPanels(d, solve(m)).at(0);
}

}  // namespace

int main() {
  // ---- (A) one stress at a time
  const double D = 1.7e4;
  auto ratio = [&](double a, double b, const PlateLoad& q) {
    return plateBucklingFactor(a, b, D, q) / energy(a, b, D, q);
  };
  for (double a : {60.0, 100.0, 141.0, 230.0}) {
    const std::string s = ", a = " + std::to_string(int(a)) + ", b = 100";
    check_near(ratio(a, 100, load(3, 0, 0, 0, 0)), 1, 1e-9, "compression along a" + s);
    check_near(ratio(a, 100, load(0, 2, 0, 0, 0)), 1, 1e-9, "compression along b" + s);
    check_near(ratio(a, 100, load(3, 2, 0, 0, 0)), 1, 1e-9, "compression both ways" + s);
    check_near(ratio(a, 100, load(3, -2, 0, 0, 0)), 1, 1e-9, "tension across it helps" + s);
    check_near(ratio(a, 100, load(0, 0, 0, 0, 5)), 0.985, 0.03, "shear" + s);
    check_near(ratio(a, 100, load(0, 0, 9, 0, 0)), 0.97, 0.04, "bending across b" + s);
    check_near(ratio(a, 100, load(0, 0, 0, 9, 0)), 0.97, 0.04, "bending across a" + s);
  }
  check_near(plateBucklingFactor(1e4, 100, D, load(1, 0, 0, 0, 0)) * 1e4 / (pi * pi * D), 4, 1e-3, "long plate, k = 4");
  check_true(std::isinf(plateBucklingFactor(100, 100, D, load(-1, -1, 0, 0, 0))), "tension never buckles");

  // Random mixes: how far the combination rule can overstate the load.
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(-1, 1);
  double two = 0, all = 0, low = 1;
  for (int i = 0; i < 40; ++i) {
    const double a = 100 * std::exp(0.7 * u(rng)), s = 1.5 * u(rng), c = std::fabs(u(rng));
    two = std::max({two, ratio(a, 100, load(c, 0, 0, 0, s)), ratio(a, 100, load(c, 0, 3 * u(rng), 0, 0)),
                    ratio(a, 100, load(0, 0, 3 * u(rng), 0, s))});
    low = std::min(low, ratio(a, 100, load(c, 0, 0, 0, 2 * c)));
    all = std::max(all, ratio(a, 100, load(c, std::fabs(u(rng)), 3 * u(rng), 3 * u(rng), s)));
  }
  std::printf("  estimate / energy solution, worst: two stresses %.3f, all five %.3f\n", two, all);
  check_true(low > 0.85, "compression with shear: not needlessly low either");
  check_true(two < 1.045, "two stresses together: at most 4.5% high");
  check_true(all < 1.18, "every stress together: at most 18% high");

  // ---- (B) reading the panel's load
  const double E = 2e5, nu = 0.3, C = E / (1 - nu * nu), G = E / 2.6;
  for (const char* mesh : {"[a, b, c, d], mesh: [4, 3]", "[b, c, d, a], mesh: [3, 4]"}) {
    const bool turned = mesh[1] == 'b';
    const std::string who = turned ? " (turned)" : "";
    const PanelCheck c = strained(mesh, -1e-4, -5e-5, 3e-4, 0);
    const double nx = C * (1e-4 + nu * 5e-5), ny = C * (5e-5 + nu * 1e-4);
    check_rel(c.load.x, turned ? ny : nx, 1e-9, "compression x" + who);
    check_rel(c.load.y, turned ? nx : ny, 1e-9, "compression y" + who);
    check_rel(c.load.shear, G * 3e-4, 1e-9, "shear" + who);
    check_near(std::fabs(c.load.bendX) + std::fabs(c.load.bendY), 0, 1e-6, "no bending" + who);
    // sigma_x = E * curve * y, y from -50 to 50, nothing across it.
    const PanelCheck b = strained(mesh, 0, 0, 0, 2e-6);
    check_rel(turned ? b.load.bendY : b.load.bendX, E * 2e-6 * 50, 0.02, "in-plane bending" + who);
    check_near(b.load.x + b.load.y, 0, 0.5, "bending is not compression" + who);
    // A 25 mm bay at the squeezed edge: mean 3/4 of the peak, varying by 1/4.
    const PanelCheck half = strained(std::string(mesh) + (turned ? ", bay_mm: [25, 200]" : ", bay_mm: [200, 25]"), 0, 0, 0, 2e-6);
    check_rel(turned ? half.load.y : half.load.x, 0.75 * E * 2e-6 * 50, 0.03, "a bay takes the worst edge" + who);
    check_rel(turned ? half.load.bendY : half.load.bendX, 0.25 * E * 2e-6 * 50, 0.03, "and its share of bending" + who);
  }

  {
    // Elements that lie at an angle to the panel: one corner moved up
    // 60 mm, so the panel's own x leans by atan 0.15 and its elements' by 0 to 0.3.
    const PanelCheck c = strained("[a, b, c, d], mesh: [4, 3]", -1e-4, -5e-5, 3e-4, 0, 0, 60);
    const double cs = std::cos(std::atan(0.15)), sn = std::sin(std::atan(0.15));
    const double sx = -C * (1e-4 + nu * 5e-5), sy = -C * (5e-5 + nu * 1e-4), sxy = G * 3e-4;
    check_rel(c.load.x, -(sx * cs * cs + sy * sn * sn + 2 * sxy * cs * sn), 1e-9, "elements at an angle: compression");
    check_rel(c.load.shear, (sy - sx) * cs * sn + sxy * (cs * cs - sn * sn), 1e-9, "elements at an angle: shear");
    // Compression running from E t f at one end to its opposite at the other.
    const PanelCheck e = strained("[a, b, c, d], mesh: [8, 3]", 0, 0, 0, 0, -1e-6);
    check_rel(e.load.x, C * 1e-6 * 100, 0.02, "stress varying along the panel: the worst end counts");
    // The factor itself, in full: k = (m/2 + 2/m)^2 = 4 on a 2:1 sheet.
    const PanelCheck f = strained("[a, b, c, d], mesh: [4, 3]", -1e-4, 0.3e-4, 0, 0);
    check_rel(f.factor, 4 * pi * pi * E / (12 * (1 - nu * nu)) / 1e4 / (E * 1e-4), 1e-6, "factor on a real sheet");
  }

  // Edges. Supports hold two; the rest need a beam or a sheet at an angle.
  const std::string sup = "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n"
                          "  - {node: d, fix: [true, true, true, true, true, true]}\n";
  auto loose = [&](const std::string& extra, const std::string& panel = "[a, b, c, d], mesh: [2, 1]") {
    const ModelDoc d = parseModel(deck(panel, extra));
    return checkPanels(d, solve(d.model)).at(0).looseEdge;
  };
  auto beam = [](const std::string& from, const std::string& to) {
    return "  - {id: " + from + to + ", from: " + from + ", to: " + to + ", section: s, material: m}\n";
  };
  check_true(loose(sup) == "a-b", "a free edge is named");
  check_true(loose("members:\n" + beam("a", "b") + beam("d", "c") + sup) == "b-c", "beams hold two edges, supports one");
  check_true(loose("members:\n" + beam("a", "b") + beam("d", "c") + beam("b", "c") + sup).empty(), "all held");
  check_true(loose(sup, "[a, b, c, d], mesh: [2, 1], bay_mm: [200, 100]").empty(), "a given bay is taken as held");
  auto neighbour = [&](double z) {  // a second sheet beyond b-c, bent up by z
    std::string s = deck("[a, b, c, d], mesh: [2, 1]", "");
    s.insert(s.find("panels:"), "  - {id: e, x: 300, y: 0, z: " + std::to_string(z) + "}\n  - {id: f, x: 300, y: 100, z: " +
                                    std::to_string(z) + "}\n");
    s += "  - {id: q, corners: [b, e, f, c], mesh: [1, 1], t_mm: 1, material: m}\nmembers:\n" + beam("a", "b") +
         beam("d", "c") + sup;
    const ModelDoc d = parseModel(s);
    return checkPanels(d, solve(d.model)).at(0).looseEdge;
  };
  check_true(neighbour(0) == "b-c", "a flat neighbour holds nothing");
  check_true(neighbour(80).empty(), "a neighbour at an angle does");
  for (const char* bad : {"[200]", "[0, 100]", "[200, x]"})
    check_true([&] {
      try { parseModel(deck(std::string("[a, b, c, d], mesh: [2, 1], bay_mm: ") + bad, sup)); } catch (const std::exception&) { return true; }
      return false;
    }(), std::string("refused: bay_mm ") + bad);

  // ---- (C) reports: the same sheet pushed at 0.9 and 1.1 of its buckling load
  {
    auto pushed = [&](double push) {
      const std::string half = std::to_string(-push / 2);
      ModelDoc d = parseModel(deck("[a, b, c, d], mesh: [4, 2]",
                                   "members:\n" + beam("a", "b") + beam("d", "c") + beam("b", "c") + "loads:\n  - {node: b, Fx: " +
                                       half + "}\n  - {node: c, Fx: " + half + "}\n" + sup));
      return std::make_pair(d, solve(d.model));
    };
    const auto one = pushed(1000);
    const double critical = 1000 * checkPanels(one.first, one.second).at(0).factor;
    for (double f : {0.9, 1.1}) {
      const auto r = pushed(f * critical);
      const std::string text = textReport(r.first, r.second), json = jsonReport(r.first, r.second);
      const bool past = f > 1;
      check_true((text.find("SHEET BUCKLED: 1 of 1") != std::string::npos) == past, "text flags buckling only when past it");
      check_true((text.find("upper bound") != std::string::npos) == past, "text calls the stiffness an upper bound");
      check_true(json.find(past ? "\"buckled\":true" : "\"buckled\":false") != std::string::npos, "JSON flag");
      check_near(checkPanels(r.first, r.second).at(0).factor, 1 / f, 1e-6, "the factor is on the applied load");
    }
    ModelDoc d = one.first;
    d.panels.clear();
    check_true(bucklingSummary(d, checkPanels(d, one.second)).at(0).find("8 sheet elements belong to no panel") == 0,
               "unchecked sheets are owned up to");
  }
  return finish("test_panel_buckling");
}
