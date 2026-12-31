// test_laminate.cpp — layered sheets (laminate.hpp) and everything that reads them.
//
//   (A) the stack's stiffness against hand formulas: one material cut into layers,
//       0/90, a ply off its axis, a sandwich's shear, uneven layers in shear
//   (B) whole sheets against closed forms: an unsymmetric strip that curls, a skew
//       ply that shears under tension, a supported plate and a supported sandwich
//       in deflection, buckling and vibration
//   (C) the 0 direction: the same sheet meshed and numbered three ways
//   (D) stress in each layer
//   (E) the deck: repeat, symmetric, writing back, refusals, and the reports
//
// The supported plates are Navier's: each double sine is exact for a cross-ply
// plate whose normals stay straight but may tilt (first-order shear theory), so
// one wave is three equations in the deflection and two tilts, solved here.
//
// Demonstrated failing 2026-12-30 with 39 changes to the code, listed in
// docs/validation.md; all but one turn this file red, and that one (a layered
// sheet's resistance to being turned, lost) turns test_frequencies.cpp red.
//
// @design 2026-12-30

#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "loadpath/buckling.hpp"
#include "loadpath/frequencies.hpp"
#include "loadpath/laminate.hpp"
#include "loadpath/report.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double E1 = 130e3, E2 = 10e3, nu12 = 0.3, G12 = 5e3, G13 = 4.5e3, G23 = 3e3, rho = 1.6e-9;
enum { kPly, kMetal, kFoam };

Material ply(double e1, double e2, double nu, double g12, double g13, double g23, double density) {
  Material m;
  m.E = e1, m.nu = nu, m.G = g12, m.density = density, m.ply = PlyConstants{e2, g13, g23};
  return m;
}

// Materials: a unidirectional ply, a metal, and a foam that carries only shear.
Model stock() {
  Model m;
  Material metal;
  metal.E = 70e3, metal.nu = 0.3, metal.density = 2.7e-9;
  m.materials = {ply(E1, E2, nu12, G12, G13, G23, rho), metal, ply(1e-3, 1e-3, 0, 1e-3, 40, 20, 1e-10)};
  return m;
}

Laminate stack(std::vector<Ply> p) { return {0, std::move(p)}; }

double at(const ShellStiffness& s, int i, int j) { return s.C[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]; }

// A rectangle a by b along x and y, nx by ny, all of laminate 0.
Model sheet(const Laminate& l, double a, double b, int nx, int ny) {
  Model m = stock();
  m.laminates = {l};
  for (int j = 0; j <= ny; ++j)
    for (int i = 0; i <= nx; ++i) {
      Node p;
      p.id = j * (nx + 1) + i, p.x = a * i / nx, p.y = b * j / ny;
      m.nodes.push_back(p);
    }
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const int k = j * (nx + 1) + i;
      Shell s;
      s.id = j * nx + i, s.nodes = {k, k + 1, k + nx + 2, k + nx + 1}, s.t = laminateThickness(l), s.laminate = 0;
      s.direction = {1, 0, 0};
      m.shells.push_back(s);
    }
  return m;
}

void hold(Model& m, int node, std::array<bool, 6> fix) {
  BoundaryCondition bc;
  bc.node = node, bc.fixed = fix;
  m.bcs.push_back(bc);
}

// Force per length fx, fy along the edge of nodes `e`, spacing h.
void pull(Model& m, const std::vector<int>& e, double h, double fx, double fy) {
  for (std::size_t k = 0; k + 1 < e.size(); ++k)
    for (std::size_t n = k; n < k + 2; ++n) {
      NodalLoad f;
      f.node = e[n], f.Fx = fx * h / 2, f.Fy = fy * h / 2;
      m.loads.push_back(f);
    }
}

// One wave of a supported plate: force per area needed for unit deflection, in
// waves p = m pi / a and q = n pi / b, with inertia at rate w2 = omega^2.
double wave(const ShellStiffness& s, double p, double q, double w2 = 0, double turning = 0) {
  const double Sx = s.S[0][0], Sy = s.S[1][1], D = at(s, 3, 4) + at(s, 5, 5);
  const double a = at(s, 3, 3) * p * p + at(s, 5, 5) * q * q + Sx - w2 * turning, b = D * p * q,
               c = at(s, 5, 5) * p * p + at(s, 4, 4) * q * q + Sy - w2 * turning;
  const double f = Sx * p, g = Sy * q;
  return Sx * p * p + Sy * q * q - (c * f * f - 2 * b * f * g + a * g * g) / (a * c - b * b);
}

struct Plate {
  double deflection, buckling, hz;  // per MPa; N/mm along x; Hz
};

Plate navier(const Model& m, double a, double b) {
  const ShellStiffness s = laminateStiffness(m, m.laminates[0]);
  const SheetMass mass = sheetMass(m, m.shells[0]);
  Plate out{0, 1e300, 0};
  for (int i = 1; i < 80; i += 2)
    for (int j = 1; j < 80; j += 2)
      out.deflection += 16 / (pi * pi * i * j) * std::sin(i * pi / 2) * std::sin(j * pi / 2) / wave(s, i * pi / a, j * pi / b);
  for (int i = 1; i < 9; ++i) out.buckling = std::min(out.buckling, wave(s, i * pi / a, pi / b) / std::pow(i * pi / a, 2));
  double w2 = 0;
  for (int k = 0; k < 50; ++k) w2 = wave(s, pi / a, pi / b, w2, mass.turning) / mass.area;
  out.hz = std::sqrt(w2) / (2 * pi);
  return out;
}

// The same plate by elements: edges held flat, free to slide and to tilt about the edge.
Plate solved(const Laminate& l, double a, double b, int nx, int ny) {
  Plate out{};
  Model held = sheet(l, a, b, nx, ny), squeezed = held;
  for (const Node& n : held.nodes) {
    const bool x = n.x == 0 || n.x == a, y = n.y == 0 || n.y == b;
    hold(held, n.id, {true, true, x || y, x, y, true});
    if (x || y) hold(squeezed, n.id, {n.id == 0, n.id == 0 || n.id == nx, true, x, y, false});
  }
  Model pressed = held;
  for (const Shell& s : pressed.shells) {
    ShellLoad f;
    f.shell = s.id, f.pressure = 1;
    pressed.shellLoads.push_back(f);
  }
  const std::size_t centre = static_cast<std::size_t>((ny / 2) * (nx + 1) + nx / 2);
  out.deflection = solve(pressed).displacements[6 * centre + 2];
  std::vector<int> left, right;
  for (int j = 0; j <= ny; ++j) left.push_back(j * (nx + 1)), right.push_back(j * (nx + 1) + nx);
  pull(squeezed, left, b / ny, 1, 0);
  pull(squeezed, right, b / ny, -1, 0);
  const Buckling f = buckle(squeezed, solve(squeezed), 1);
  check_true(f.trustworthy(), "buckling converged and complete");
  out.buckling = f.modes.at(0).factor;
  const Vibration v = vibrate(held, 1);
  check_true(v.trustworthy(), "vibration converged and complete");
  out.hz = v.modes.at(0).hz;
  return out;
}

void compare(const std::string& what, const Laminate& l, double a, double b, double tol) {
  Model m = sheet(l, a, b, 1, 1);
  const Plate want = navier(m, a, b), coarse = solved(l, a, b, 8, 8), fine = solved(l, a, b, 16, 16);
  const double w[3] = {want.deflection, want.buckling, want.hz}, c[3] = {coarse.deflection, coarse.buckling, coarse.hz},
               f[3] = {fine.deflection, fine.buckling, fine.hz};
  const char* name[3] = {"deflection", "buckling", "frequency"};
  for (int k = 0; k < 3; ++k) {
    const double e8 = c[k] / w[k] - 1, e16 = f[k] / w[k] - 1;
    std::printf("  %-34s %-10s %+.2f%% at 8 across, %+.2f%% at 16\n", what.c_str(), name[k], 100 * e8, 100 * e16);
    check_near(e16, 0, tol, what + " " + name[k]);
    check_true(std::fabs(e16) < 0.35 * std::fabs(e8) || std::fabs(e8) < 1e-3, what + " " + name[k] + " closes in");
  }
}

void refused(const std::string& deck, const std::string& why) {
  try {
    parseModel(deck);
  } catch (const std::exception& e) {
    check_true(std::string(e.what()).find(why) != std::string::npos, "refused for '" + why + "', got: " + e.what());
    return;
  }
  check_true(false, "should refuse: " + why);
}

std::string swapped(std::string s, const std::string& from, const std::string& to) {
  const std::size_t i = s.find(from);
  check_true(i != std::string::npos, "deck text to swap: " + from);
  return i == std::string::npos ? s : s.replace(i, from.size(), to);
}

const char* kDeck =
    "units: {force: N, length: mm, stress: MPa}\n"
    "materials:\n"
    "  - {id: tape, E1_MPa: 130000, E2_MPa: 10000, poisson12: 0.3, G12_MPa: 5000, G13_MPa: 4500, G23_MPa: 3000, density_kg_m3: 1600}\n"
    "  - {id: alloy, E_MPa: 70000, poisson: 0.3}\n"
    "laminates:\n"
    "  - {id: skin, plies: [{material: tape, t_mm: 0.1, angle_deg: 45}, {material: tape, t_mm: 0.2, angle_deg: -45}], repeat: 2, symmetric: true}\n"
    "sections:\n  - {id: s, shape: round_bar, D_mm: 20}\n"
    "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 100, y: 0, z: 0}\n  - {id: c, x: 100, y: 100, z: 0}\n  - {id: d, x: 0, y: 100, z: 0}\n"
    "  - {id: e, x: 200, y: 0, z: 0}\n  - {id: f, x: 200, y: 100, z: 0}\n"
    "panels:\n  - {id: p, corners: [a, b, c, d], mesh: [2, 2], laminate: skin, direction: [0, 1, 0]}\n"
    "  - {id: q, corners: [b, e, f, c], mesh: [2, 2], t_mm: 1, material: alloy}\n"
    "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n  - {node: d, fix: [true, true, true, true, true, true]}\n"
    "loads:\n  - {node: e, Fx: 100}\n  - {node: f, Fx: 100}\n";

}  // namespace

int main() {
  const Model m = stock();
  const double d = 1 - nu12 * nu12 * E2 / E1, Q11 = E1 / d, Q22 = E2 / d, Q12 = nu12 * E2 / d;

  // ---- (A) ----
  {
    const ShellStiffness one = isotropicShell(70e3, 0.3, m.materials[kMetal].shearModulus(), 2.0);
    for (const Laminate& l : {stack({{kMetal, 2, 30}}), stack({{kMetal, 0.3, 0}, {kMetal, 1.2, 77}, {kMetal, 0.5, -20}})}) {
      const ShellStiffness s = laminateStiffness(m, l);
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
          check_near(at(s, i, j), at(one, i, j), 1e-12 * at(one, 0, 0), "one material, however it is cut");
      for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j) check_near(s.S[i][j], one.S[i][j], 1e-10 * one.S[0][0], "5/6 G t in shear");
      check_rel(s.drill, one.drill, 1e-12, "same drilling stiffness");
    }
  }
  {  // 0 below, 90 above.
    const double h = 2;
    const ShellStiffness s = laminateStiffness(m, stack({{kPly, h / 2, 0}, {kPly, h / 2, 90}}));
    check_rel(at(s, 0, 0), (Q11 + Q22) * h / 2, 1e-12, "0/90 A11");
    check_rel(at(s, 0, 1), Q12 * h, 1e-12, "0/90 A12");
    check_rel(at(s, 0, 3), (Q22 - Q11) * h * h / 8, 1e-12, "0/90 B11: stretching bends it");
    check_rel(at(s, 1, 4), (Q11 - Q22) * h * h / 8, 1e-12, "0/90 B22");
    check_rel(at(s, 3, 0), at(s, 0, 3), 1e-12, "B is symmetric");
    check_rel(at(s, 3, 3), (Q11 + Q22) * h * h * h / 24, 1e-12, "0/90 D11");
    check_rel(at(s, 5, 5), G12 * h * h * h / 12, 1e-12, "0/90 D66");
    const ShellStiffness t = laminateStiffness(m, stack({{kPly, 0.5, 0}, {kPly, 1, 90}, {kPly, 0.5, 0}}));
    check_rel(at(t, 3, 3), (Q11 * 7 + Q22) / 12, 1e-12, "0/90/0 D11, stiff layers outside");
  }
  for (double angle : {20.0, -50.0}) {  // Textbook modulus of a ply pulled off its axis.
    const double c = std::cos(angle * pi / 180), s = std::sin(angle * pi / 180);
    const Matrix inv = detail_laminate::compliance(laminateStiffness(m, stack({{kPly, 1, angle}})));
    check_rel(inv(0, 0), std::pow(c, 4) / E1 + std::pow(s, 4) / E2 + c * c * s * s * (1 / G12 - 2 * nu12 / E1), 1e-12,
              "off-axis pull");
    check_rel(inv(0, 2), c * s * (2 * c * c / E1 - 2 * s * s / E2 + (2 * nu12 / E1 - 1 / G12) * (c * c - s * s)), 1e-12,
              "off-axis pull shears it");
    check_rel(inv(2, 2), 4 * c * c * s * s * (1 / E1 + 1 / E2 + 2 * nu12 / E1) + std::pow(c * c - s * s, 2) / G12, 1e-12,
              "off-axis shear");
  }
  {
    const double tf = 0.05, hc = 20;
    const ShellStiffness s = laminateStiffness(m, stack({{kMetal, tf, 0}, {kFoam, hc, 0}, {kMetal, tf, 0}}));
    check_rel(s.S[0][0], 40 * (hc + tf) * (hc + tf) / hc, 1e-4, "sandwich shear, along");
    check_rel(s.S[1][1], 20 * (hc + tf) * (hc + tf) / hc, 1e-4, "sandwich shear, across");
    const ShellStiffness r = laminateStiffness(m, stack({{kMetal, tf, 0}, {kFoam, hc, 90}, {kMetal, tf, 0}}));
    check_rel(r.S[0][0], s.S[1][1], 1e-4, "core turned a quarter");
    const ShellStiffness e = laminateStiffness(m, stack({{kMetal, tf, 0}, {kFoam, hc, 45}, {kMetal, tf, 0}}));
    // Stiffness in one direction with the strain across it free to follow.
    check_rel(e.S[0][0], 30 * (hc + tf) * (hc + tf) / hc, 1e-4, "core turned an eighth");
    check_rel(e.S[0][1], 10 * (hc + tf) * (hc + tf) / hc, 1e-4, "and its two directions couple");
  }
  {  // Uneven layers, no sideways contraction: a beam's own shear formula, summed in slices.
    Model q = stock();
    q.materials = {ply(100e3, 1e3, 0, 3e3, 7e3, 2e3, 0), ply(5e3, 1e3, 0, 3e3, 1e3, 2e3, 0)};
    const std::vector<Ply> p = {{0, 0.4, 0}, {1, 1.1, 0}, {0, 0.2, 0}};
    const int n = 20000;
    const double h = 1.7, dz = h / n;
    double A = 0, B = 0, D = 0, energy = 0, below = 0;
    auto layer = [&](double z) { return z < 0.4 - h / 2 ? 0 : z < 1.5 - h / 2 ? 1 : 0; };
    auto Ez = [&](double z) { return layer(z) ? 5e3 : 100e3; };
    for (int k = 0; k < n; ++k) {
      const double z = -h / 2 + (k + 0.5) * dz;
      A += Ez(z) * dz, B += Ez(z) * z * dz, D += Ez(z) * z * z * dz;
    }
    const double axis = B / A, EI = D - B * B / A;
    for (int k = 0; k < n; ++k) {
      const double z = -h / 2 + (k + 0.5) * dz, half = Ez(z) * (z - axis) * dz / 2;
      below += half;
      energy += below * below / (EI * EI) / (layer(z) ? 1e3 : 7e3) * dz;
      below += half;
    }
    check_rel(laminateStiffness(q, stack(p)).S[0][0], 1 / energy, 1e-3, "uneven layers in shear");
  }
  {  // A skew stack: bending along x also changes the in-plane shear of its layers,
     // which takes shear stress the other way. Summed in slices from plyStresses().
    const Laminate l = stack({{kPly, 0.6, 30}, {kPly, 0.9, -45}, {kPly, 0.4, 10}});
    const int n = 4000;
    double energy[2][2] = {};
    double t[2][2] = {};  // {xz, yz} for a unit force through the thickness along x, y
    std::vector<PlyStress> rate[2];
    for (std::size_t q = 0; q < 2; ++q) {
      ShellResultants r;
      r.M[q] = 1;
      rate[q] = plyStresses(m, l, 0, r);
    }
    for (std::size_t k = 0; k < 3; ++k) {
      const double a = l.plies[k].angleDeg * pi / 180, c = std::cos(a), v = std::sin(a), dz = l.plies[k].t / n;
      for (int i = 0; i < n; ++i) {
        double half[2][2];
        for (std::size_t q = 0; q < 2; ++q) {
          double e[3];
          for (std::size_t j = 0; j < 3; ++j)
            e[j] = rate[q][2 * k].s[j] + (rate[q][2 * k + 1].s[j] - rate[q][2 * k].s[j]) * (i + 0.5) / n;
          const double xx = c * c * e[0] + v * v * e[1] - 2 * c * v * e[2], yy = v * v * e[0] + c * c * e[1] + 2 * c * v * e[2],
                       xy = c * v * (e[0] - e[1]) + (c * c - v * v) * e[2];
          half[0][q] = -(q ? xy : xx) * dz / 2, half[1][q] = -(q ? yy : xy) * dz / 2;
        }
        for (int r = 0; r < 2; ++r) for (int q = 0; q < 2; ++q) t[r][q] += half[r][q];
        double g[2][2];  // the same, along and across the fibres
        for (int q = 0; q < 2; ++q) g[0][q] = c * t[0][q] + v * t[1][q], g[1][q] = -v * t[0][q] + c * t[1][q];
        for (int p = 0; p < 2; ++p)
          for (int q = 0; q < 2; ++q) energy[p][q] += (g[0][p] * g[0][q] / G13 + g[1][p] * g[1][q] / G23) * dz;
        for (int r = 0; r < 2; ++r) for (int q = 0; q < 2; ++q) t[r][q] += half[r][q];
      }
    }
    for (const auto& row : t) for (double v : row) check_near(v, 0, 1e-9, "no shear stress on the top face");
    const ShellStiffness s = laminateStiffness(m, l);
    const double det = energy[0][0] * energy[1][1] - energy[0][1] * energy[1][0];
    check_rel(s.S[0][0], energy[1][1] / det, 1e-5, "skew stack in shear, along x");
    check_rel(s.S[1][1], energy[0][0] / det, 1e-5, "skew stack in shear, along y");
    check_rel(s.S[0][1], -energy[0][1] / det, 1e-5, "skew stack in shear, coupled");
  }

  // ---- (B) ----
  {  // 0/90 with no sideways contraction, pulled along: it curls, tip up by k L^2 / 2.
    const double L = 100, h = 1, N = 0.1;
    Model s = sheet(stack({{0, h / 2, 0}, {0, h / 2, 90}}), L, 10, 10, 1);
    s.materials[0].nu = 0;
    const double A = (E1 + E2) * h / 2, B = (E2 - E1) * h * h / 8, D = (E1 + E2) * h * h * h / 24;
    hold(s, 0, {true, true, true, true, true, true});
    hold(s, 11, {true, false, true, true, true, true});
    pull(s, {10, 21}, 10, N, 0);
    const Result r = solve(s);
    const double k = N * B / (B * B - A * D);
    check_rel(r.displacements[6 * 10 + 2], -k * L * L / 2, 1e-6, "an unsymmetric strip curls when pulled");
    check_rel(r.displacements[6 * 10], N * L / (A - B * B / D), 1e-6, "and stretches more than its layers alone");
  }
  {  // One skew ply under plain tension: a uniform strain, shear included.
    Model s = sheet(stack({{kPly, 1, 25}}), 60, 40, 3, 2);
    const Matrix inv = detail_laminate::compliance(laminateStiffness(s, s.laminates[0]));
    hold(s, 0, {true, true, true, true, true, true});
    hold(s, 3, {false, false, true, false, false, false});
    hold(s, 8, {false, false, true, false, false, false});
    pull(s, {0, 4, 8}, 20, -10, 0);
    pull(s, {3, 7, 11}, 20, 10, 0);
    const Result r = solve(s);
    // A free body turns; elongations and the skew of the two diagonals do not see that.
    auto u = [&](int n, int k) { return r.displacements[static_cast<std::size_t>(6 * n + k)]; };
    const double ex = (u(3, 0) - u(0, 0)) / 60, ey = (u(8, 1) - u(0, 1)) / 40;
    const double skew = (u(8, 0) - u(0, 0)) / 40 + (u(3, 1) - u(0, 1)) / 60;
    check_rel(ex, 10 * inv(0, 0), 1e-6, "skew ply, stretch");
    check_rel(ey, 10 * inv(1, 0), 1e-6, "skew ply, contraction");
    check_rel(skew, 10 * inv(2, 0), 1e-6, "skew ply, shear");
  }
  compare("0/90/90/0 plate, 400 x 200", stack({{kPly, 0.5, 0}, {kPly, 0.5, 90}, {kPly, 0.5, 90}, {kPly, 0.5, 0}}), 400, 200, 0.012);
  compare("sandwich, 400 x 300", stack({{kMetal, 0.5, 0}, {kFoam, 15, 0}, {kMetal, 0.5, 0}}), 400, 300, 0.012);
  {  // Without the core's shear the sandwich would be far stiffer, so the row above tests it.
    const Model s = sheet(stack({{kMetal, 0.5, 0}, {kFoam, 15, 0}, {kMetal, 0.5, 0}}), 400, 300, 1, 1);
    ShellStiffness stiff = laminateStiffness(s, s.laminates[0]);
    const double soft = wave(stiff, pi / 400, pi / 300);
    stiff.S[0][0] *= 1e6, stiff.S[1][1] *= 1e6;
    check_true(wave(stiff, pi / 400, pi / 300) > 1.5 * soft, "the core's shear matters here");
    check_rel(sheetMass(s, s.shells[0]).area, 2 * 0.5 * 2.7e-9 + 15 * 1e-10, 1e-12, "mass of every layer");
    check_rel(sheetMass(s, s.shells[0]).turning,
              (2.7e-9 * (std::pow(8.0, 3) - std::pow(7.5, 3)) + 1e-10 * std::pow(7.5, 3)) * 2 / 3, 1e-12, "and where it sits");
    check_rel(shellSelfMassTonne(s, s.shells[0]), 400 * 300 * (2.7e-9 + 1.5e-9), 1e-12, "mass of the sheet");
    check_rel(selfWeightShellLoads(s, {0, 0, -9810})[0].wz, -9810 * (2.7e-9 + 1.5e-9), 1e-12, "its own weight");
  }

  {  // A symmetric plate that only bends has nothing to buckle it but rounding.
    Model s = sheet(stack({{kPly, 0.5, 0}, {kPly, 0.5, 45}, {kPly, 0.5, 45}, {kPly, 0.5, 0}}), 300, 200, 6, 4);
    for (int j = 0; j < 5; ++j) hold(s, 7 * j, {true, true, true, true, true, true});
    NodalLoad f;
    f.node = 6, f.Fz = 1;
    s.loads.push_back(f);
    const Result r = solve(s);
    double N = 0;
    for (const ShellForce& e : r.shellForces) for (const ShellResultants& p : e.at) for (double v : p.N) N = std::max(N, std::fabs(v));
    std::printf("  bent only: in-plane force up to %.1g N/mm, all rounding\n", N);
    check_true(N > 0, "there is rounding to ignore");
    check_true(buckle(s, r, 1).modes.empty(), "so it does not buckle");
    s.loads[0].Fx = -1e-6;  // a real push, a millionth of the bending load
    check_true(!buckle(s, solve(s), 1).modes.empty(), "a real push still counts, however small");
  }

  // ---- (C) ----
  {
    // A skew stack held at one edge, pressed: tip corners. Then with each element
    // numbered from another corner, then with x along another way in space.
    const Laminate l = stack({{kPly, 0.5, 30}, {kPly, 0.5, 0}, {kPly, 0.5, 75}});
    auto tip = [&](int first, bool tilt, bool given) {
      Model s = sheet(l, 100, 100, 4, 4);
      const double r3 = 1 / std::sqrt(3.0), r2 = 1 / std::sqrt(2.0), r6 = 1 / std::sqrt(6.0);
      const Mat3 R = tilt ? Mat3{Vec3{r3, r3, r3}, Vec3{r2, -r2, 0}, Vec3{r6, r6, -2 * r6}}
                          : Mat3{Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
      for (Node& n : s.nodes) {
        const double x = n.x, y = n.y;
        n.x = x * R[0][0] + y * R[1][0], n.y = x * R[0][1] + y * R[1][1], n.z = x * R[0][2] + y * R[1][2];
      }
      for (Shell& e : s.shells) {
        std::rotate(e.nodes.begin(), e.nodes.begin() + first, e.nodes.end());
        // A direction leaning out of the sheet is laid flat on it.
        e.direction = {};
        if (given) for (std::size_t k = 0; k < 3; ++k) e.direction[k] = 5 * R[0][k] + 3 * R[2][k];
        ShellLoad f;
        f.shell = e.id, f.pressure = 0.001;
        s.shellLoads.push_back(f);
      }
      for (int j = 0; j < 5; ++j) hold(s, 5 * j, {true, true, true, true, true, true});
      const Result r = solve(s);
      const double* u = &r.displacements[6 * 24];
      return u[0] * R[2][0] + u[1] * R[2][1] + u[2] * R[2][2];
    };
    const double plain = tip(0, false, true);
    for (int first : {1, 2, 3}) check_rel(tip(first, false, true), plain, 1e-9, "numbering the element otherwise");
    check_rel(tip(2, true, true), plain, 1e-9, "turned in space");
    check_rel(tip(0, false, false), plain, 1e-12, "no direction: node 1 to node 2");
    check_true(std::fabs(tip(1, false, false) / plain - 1) > 0.05, "so then the numbering does matter");
    // Turning the 0 direction by 25 degrees is turning every layer by 25.
    auto swung = [&](double by, double layers) {
      Laminate k = l;
      for (Ply& p : k.plies) p.angleDeg += layers;
      Model s = sheet(k, 100, 100, 4, 4);
      for (Shell& e : s.shells) {
        e.direction = {std::cos(by * pi / 180), std::sin(by * pi / 180), 0};
        ShellLoad f;
        f.shell = e.id, f.pressure = 0.001;
        s.shellLoads.push_back(f);
      }
      for (int j = 0; j < 5; ++j) hold(s, 5 * j, {true, true, true, true, true, true});
      return solve(s).displacements[6 * 24 + 2];
    };
    // Not exactly: the shear stiffness assumes how the moments change along the
    // laminate's own axes (laminate.hpp). Off by 1.5e-5 here.
    check_rel(swung(25, 0), swung(0, 25), 1e-4, "a slanting 0 direction");
    check_true(std::fabs(swung(-25, 0) / swung(25, 0) - 1) > 0.05, "and which way it slants matters");
    bool bare = false;
    try {
      Model s = sheet(l, 10, 10, 1, 1);
      s.shells[0].laminate.reset();
      hold(s, 0, {true, true, true, true, true, true});
      solve(s);
    } catch (const std::exception& e) {
      bare = std::string(e.what()).find("put it in a laminate") != std::string::npos;
    }
    check_true(bare, "a ply is not a plain sheet");
    bool threw = false;
    try {
      Model s = sheet(l, 10, 10, 1, 1);
      s.shells[0].direction = {0, 0, 1};
      hold(s, 0, {true, true, true, true, true, true});
      solve(s);
    } catch (const std::exception& e) {
      threw = std::string(e.what()).find("along its normal") != std::string::npos;
    }
    check_true(threw, "a direction square to the sheet is refused");
  }

  // ---- (D) ----
  {
    ShellResultants r;
    r.N = {100, 0, 0};
    Model q = stock();
    q.materials[kPly].nu = 0;
    const std::vector<PlyStress> s = plyStresses(q, stack({{kPly, 0.5, 0}, {kPly, 1, 90}, {kPly, 0.5, 0}}), 0, r);
    const double e = 100 / (E1 + E2);
    check_true(s.size() == 6 && s[2].ply == 1 && !s[2].top && s[3].top, "two faces of each layer");
    check_rel(s[0].s[0], E1 * e, 1e-12, "0 ply takes the load along its fibres");
    check_rel(s[2].s[1], E2 * e, 1e-12, "90 ply takes it across them");
    check_near(s[2].s[0], 0, 1e-9, "and nothing along them");
    r.N = {}, r.M = {60, 0, 0};
    const std::vector<PlyStress> b = plyStresses(m, stack({{kMetal, 3, 0}}), 0, r);
    check_rel(b[1].s[0], 6 * 60 / 9.0, 1e-12, "bending: tension on the +normal face");
    check_rel(b[0].s[0], -6 * 60 / 9.0, 1e-12, "compression on the other");
    // Whatever the angles, the layers' stresses add up to the force they came from.
    r.N = {30, -12, 7}, r.M = {5, 3, -2};
    const Laminate l = stack({{kPly, 0.4, 35}, {kPly, 0.9, -70}, {kMetal, 0.3, 10}});
    const double turn = 0.4;
    double N[3] = {}, M[3] = {}, z = -0.8;
    const std::vector<PlyStress> p = plyStresses(m, l, turn, r);
    for (std::size_t k = 0; k < 3; ++k) {
      const double a = turn + l.plies[k].angleDeg * pi / 180, c = std::cos(a), n = std::sin(a), t = l.plies[k].t;
      double lo[3], hi[3];
      for (int f = 0; f < 2; ++f) {
        const auto& v = p[2 * k + static_cast<std::size_t>(f)].s;
        double* out = f ? hi : lo;
        out[0] = c * c * v[0] + n * n * v[1] - 2 * c * n * v[2];
        out[1] = n * n * v[0] + c * c * v[1] + 2 * c * n * v[2];
        out[2] = c * n * (v[0] - v[1]) + (c * c - n * n) * v[2];
      }
      for (int i = 0; i < 3; ++i) {
        N[i] += t * (lo[i] + hi[i]) / 2;
        M[i] += t * (lo[i] * (2 * z + (z + t)) + hi[i] * (z + 2 * (z + t))) / 6;
      }
      z += t;
    }
    for (std::size_t i = 0; i < 3; ++i) {
      check_rel(N[i], r.N[i], 1e-10, "layer stresses add up to the force");
      check_rel(M[i], r.M[i], 1e-10, "and to the moment");
    }
  }

  // ---- (E) ----
  {
    const ModelDoc doc = parseModel(kDeck);
    const std::vector<Ply>& p = doc.model.laminates.at(0).plies;
    std::string angles;
    for (const Ply& k : p) angles += std::to_string(static_cast<int>(k.angleDeg)) + " ";
    check_true(angles == "45 -45 45 -45 -45 45 -45 45 ", "repeat, then mirror: " + angles);
    check_near(p.at(4).t, 0.2, 0, "a layer's thickness goes with it");
    check_near(doc.model.shells.at(0).t, 1.2, 1e-12, "the sheet's thickness is its layers'");
    check_near(doc.model.shells[0].direction[1], 1, 0, "the direction given");
    const Result r = solve(doc.model);
    const ModelDoc again = parseModel(serializeModel(doc));
    const Result r2 = solve(again.model);
    double worst = 0, big = 0;
    for (std::size_t i = 0; i < r.displacements.size(); ++i)
      worst = std::max(worst, std::fabs(r.displacements[i] - r2.displacements[i])), big = std::max(big, std::fabs(r.displacements[i]));
    check_true(big > 0 && worst <= 1e-9 * big, "written out and read back it solves the same");

    const Material &w = doc.model.materials[0], &b0 = again.model.materials[0];
    check_true(w.E == b0.E && w.nu == b0.nu && w.G == b0.G && w.density == b0.density && w.ply->E2 == b0.ply->E2 &&
                   w.ply->G13 == b0.ply->G13 && w.ply->G23 == b0.ply->G23 && w.ply->G13 != w.ply->G23,
               "every constant of the ply comes back");

    const std::string text = textReport(doc, r), json = jsonReport(doc, r);
    for (const char* want : {"skin layer 2, tape at -45.0 deg", "not judged: no layer's material gives strengths", "peel, core crushing and face wrinkling are not checked",
                             "1 laminated panels have no estimate; --buckling works out", "lowest 1 of 1"})
      check_true(text.find(want) != std::string::npos, std::string("text report says: ") + want);
    for (const char* want : {"\"von_mises\":null", "\"layers\":[{\"laminate\":\"skin\",\"layer\":1", "\"estimated\":false"})
      check_true(json.find(want) != std::string::npos, std::string("json report has: ") + want);
    check_true(peakSheetLine(shellLoadPaths(doc, r)).find("in q.") != std::string::npos, "peak stress is over plain sheets only");
    // The peaks are of every layer of every element.
    const std::vector<LayerPeak> peaks = layerPeaks(doc, r);
    std::vector<std::array<double, 3>> most(8), least(8);
    for (std::size_t i = 0; i < 4; ++i)
      for (const ShellResultants& f : r.shellForces[i].at)
        for (const PlyStress& s : plyStresses(doc.model, doc.model.laminates[0], laminateAngle(r.shellForces[i].axes, {0, 1, 0}), f))
          for (std::size_t c = 0; c < 3; ++c)
            most[s.ply][c] = std::max(most[s.ply][c], s.s[c]), least[s.ply][c] = std::min(least[s.ply][c], s.s[c]);
    check_true(peaks.size() == 8, "one row for each layer");
    bool negative = false;
    for (std::size_t k = 0; k < 8; ++k)
      for (std::size_t c = 0; c < 3; ++c) {
        const double want = most[k][c] > -least[k][c] ? most[k][c] : least[k][c];
        negative = negative || (want < 0 && most[k][c] > 0);
        check_rel(peaks.at(k).stress[c], want, 1e-12, "largest stress in the layer, with its sign");
      }
    check_true(negative, "some layer's largest is compression where it also has tension");
    ModelDoc bare = doc;
    for (Shell& sh : bare.model.shells) sh.laminate = 0;
    check_true(peakSheetLine(shellLoadPaths(bare, r)) == "laminates only: see the layer stresses", "no plain sheet to rank");
    const Buckling b = buckle(doc.model, r, 1);
    check_true(bucklingText(doc, r, b).find("1 laminated panels: whether their mesh") != std::string::npos, "buckling says what it did not check");
    check_true(bucklingJson(doc, r, b).find("\"unchecked_panels\":1") != std::string::npos, "in json too");
    check_true(vibrate(doc.model, 1).massless == 4, "plain sheet without a density counted");

    // A panel with no direction takes its first side for all its elements.
    const ModelDoc side = parseModel(swapped(kDeck, ", direction: [0, 1, 0]", ""));
    check_near(side.model.shells[3].direction[0], 100, 0, "a panel's own first side");
    check_true(side.model.shells[4].direction[0] == 0, "plain sheet has no direction");

    refused(swapped(kDeck, "G13_MPa: 4500, ", ""), "G13_MPa");
    refused(swapped(kDeck, "E1_MPa: 130000,", "E1_MPa: 130000, G_MPa: 1,"), "also G_MPa");
    refused(swapped(kDeck, "poisson12: 0.3", "poisson12: 4"), "poisson^2 < E1 / E2");
    refused(swapped(kDeck, "t_mm: 0.1", "t_mm: 0"), "thickness > 0");
    refused(swapped(kDeck, "material: tape", "material: silk"), "unknown material 'silk'");
    refused(swapped(kDeck, "repeat: 2", "repeat: 0"), "repeat must be");
    refused(swapped(kDeck, "laminate: skin,", "laminate: skin, t_mm: 1,"), "leave them out");
    refused(swapped(kDeck, "laminate: skin,", "laminate: wool,"), "unknown laminate 'wool'");
    refused(swapped(kDeck, "[0, 1, 0]", "[0, 0, 0]"), "not all zero");
    refused(swapped(kDeck, "t_mm: 1, material: alloy", "t_mm: 1, material: tape"), "has a grain");
    refused(swapped(kDeck, "t_mm: 1, material: alloy", "t_mm: 1, material: alloy, direction: [1, 0, 0]"), "no laminate");
    refused(std::string(kDeck) + "members:\n  - {id: rod, from: a, to: e, section: s, material: tape}\n", "for laminates only");
  }
  return finish("test_laminate");
}
