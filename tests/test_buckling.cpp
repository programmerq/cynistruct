// test_buckling.cpp — the linear buckling solve (buckling.hpp).
//
//   (A) columns against closed forms: Euler's end conditions, both planes, at an
//       angle on a skew support, sprung and hinged ends, load along the length,
//       twisting
//   (B) plates against the textbook coefficients, on two meshes; sheet columns
//   (C) the count of missed modes, tension, scaling, refusals, stubs left whole,
//       wording
// Shown failing 2026-12-30: with no stub rule, and with the larger radius of gyration
// in it, one stub check each.
// Plate rows are what the element gives, held to 0.003: a coarse mesh reads high.
//
// @design 2026-12-27

#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "loadpath/buckling.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double E = 2e5, nu = 0.3;

// A column of length L along `dir`, squeezed by 1 N; far end guided along it.
Model column(const Vec3& dir, double L, double Iy, double Iz, double J, bool turn1, bool turn2, bool sway) {
  Model m;
  m.materials.push_back(Material{});
  m.materials[0].E = E, m.materials[0].nu = nu;
  Section s;
  s.A = 100, s.Iy = Iy, s.Iz = Iz, s.J = J;
  m.sections.push_back(s);
  const double n = vnorm(dir);
  Node a, b;
  b.id = 1, b.x = L * dir[0] / n, b.y = L * dir[1] / n, b.z = L * dir[2] / n;
  m.nodes = {a, b};
  Member mem;
  mem.toNode = 1;
  m.members.push_back(mem);
  Vec3 x = {dir[0] / n, dir[1] / n, dir[2] / n}, y = std::fabs(x[2]) < 0.9 ? vcross({0, 0, 1}, x) : vcross({1, 0, 0}, x);
  const double ny = vnorm(y);
  for (double& v : y) v /= ny;
  BoundaryCondition p, q;
  p.node = 0, q.node = 1;
  p.frame = q.frame = Mat3{x, y, vcross(x, y)};
  p.fixed = {true, true, true, true, !turn1, !turn1};
  q.fixed = {false, !sway, !sway, true, !turn2, !turn2};
  m.bcs = {p, q};
  NodalLoad f;
  f.node = 1, f.Fx = -x[0], f.Fy = -x[1], f.Fz = -x[2];
  m.loads.push_back(f);
  return m;
}

double first(const Model& m) {
  const Buckling b = buckle(m, solve(m), 1);
  check_true(b.trustworthy(), "converged and complete");
  return b.modes.empty() ? 0.0 : b.modes[0].factor;
}

double root(const std::function<double(double)>& f, double lo, double hi) {
  const bool up = f(hi) > 0;
  for (int i = 0; i < 100; ++i) {
    const double x = 0.5 * (lo + hi);
    ((f(x) > 0) == up ? hi : lo) = x;
  }
  return lo;
}

// Rectangular plate a x b x t in X-Y, w = 0 on the edges, under unit force per
// length. Returns k in N_cr = k pi^2 D / b^2.
double plate(double a, double b, double t, int nx, int ny, bool shear, bool clamped) {
  Model m;
  m.materials.push_back(Material{});
  m.materials[0].E = E, m.materials[0].nu = nu;
  auto at = [&](int i, int j) { return i * (ny + 1) + j; };
  for (int i = 0; i <= nx; ++i)
    for (int j = 0; j <= ny; ++j) {
      Node n;
      n.id = at(i, j), n.x = a * i / nx, n.y = b * j / ny;
      m.nodes.push_back(n);
      if (i % nx && j % ny) continue;
      BoundaryCondition bc;
      bc.node = n.id;
      bc.fixed = {i == 0 && j == 0, j == 0 && (i == 0 || i == nx), true, clamped, clamped, false};
      m.bcs.push_back(bc);
    }
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j)
      m.shells.push_back({static_cast<ShellId>(m.shells.size()), {at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)}, t, 0});
  auto push = [&](int n, double fx, double fy) {
    NodalLoad f;
    f.node = n, f.Fx = fx, f.Fy = fy;
    m.loads.push_back(f);
  };
  for (int j = 0; j < ny; ++j)
    for (int k = j; k < j + 2; ++k) {
      const double f = b / ny / 2;
      push(at(0, k), shear ? 0 : f, shear ? -f : 0);
      push(at(nx, k), shear ? 0 : -f, shear ? f : 0);
    }
  for (int i = 0; shear && i < nx; ++i)
    for (int k = i; k < i + 2; ++k) push(at(k, 0), -a / nx / 2, 0), push(at(k, ny), a / nx / 2, 0);
  return first(m) * b * b * 12 * (1 - nu * nu) / (pi * pi * E * t * t * t);
}

void row(const std::string& name, double ratio, double known) {
  std::printf("  %-46s %.4f\n", name.c_str(), ratio);
  check_near(ratio, known, 0.003, name);
}

}  // namespace

int main() {
  // ---- (A)
  const double L = 1000, Iy = 1000, Iz = 2300, EI = E * Iy, euler = pi * pi * EI / (L * L);
  const Vec3 along = {1, 0, 0}, askew = {1, 2, 2};
  for (const Vec3& d : {along, askew}) {
    const std::string s = d[1] == 0 ? "" : " (at an angle)";
    check_rel(first(column(d, L, Iy, Iz, 1500, true, true, false)), euler, 0.001, "pinned column" + s);
    check_rel(first(column(d, L, Iy, Iz, 1500, false, true, true)), euler / 4, 0.001, "cantilever column" + s);
    check_rel(first(column(d, L, Iy, Iz, 1500, false, true, false)), 2.04575 * euler, 0.004, "fixed and pinned" + s);
    check_rel(first(column(d, L, Iy, Iz, 1500, false, false, false)), 4 * euler, 0.01, "fixed column" + s);
  }
  {
    const Model m = column(along, L, Iy, Iz, 1500, true, true, false);
    const Buckling b = buckle(m, solve(m), 3);
    check_near(double(b.below), 2, 0, "the count finds two factors below the third");
    check_rel(b.modes.at(1).factor, euler * Iz / Iy, 0.001, "second factor: the stiff plane");
    check_rel(b.modes.at(2).factor, euler * 4, 0.01, "third: two half waves");
    // The bow is Iy's plane, local z (here global y), and is found inside the one member.
    const std::size_t mid = 3;  // nodes 2, 3, 4 were added; 3 is half way
    check_near(std::fabs(b.modes[0].shape[6 * mid + 1]), 1, 1e-6, "the middle moves most");
    check_near(std::fabs(b.modes[0].shape[6 * mid + 2]), 0, 1e-6, "and only in the weak plane");
    check_near(std::fabs(b.modes[0].shape[6 * 2 + 1]), std::sqrt(0.5), 1e-3, "in a half sine wave");
  }
  {
    // A cantilever on a skew support: its tip moves square to its length.
    const Model m = column(askew, L, Iy, Iz, 1500, false, true, true);
    const Vector s = buckle(m, solve(m), 1).modes.at(0).shape;
    const double size = std::sqrt(s[6] * s[6] + s[7] * s[7] + s[8] * s[8]);
    check_true(size > 0.99, "the tip moves most");
    check_near((s[6] + 2 * s[7] + 2 * s[8]) / 3 / size, 0, 1e-9, "and sideways, in global axes");
  }
  // Springs k at both ends of a built-in column: tan(u/2) = -u EI / (k L).
  for (double k : {0.0, 2.0, 20.0}) {
    Model m = column(along, L, Iy, Iz, 1500, false, false, false);
    MemberJoint j;
    j.end1.kry = j.end2.kry = k * EI / L;
    m.members[0].joint = j;
    const double u = k == 0 ? pi : root([&](double x) { return std::sin(x / 2) * k + x * std::cos(x / 2); }, pi, 2 * pi);
    check_rel(first(m), u * u * EI / (L * L), 0.006, "sprung ends, k L / EI = " + std::to_string(int(k)));
  }
  {
    // Its own weight: q L = 7.837 EI / L^2 on a cantilever (Bessel function root).
    Model m = column({0, 0, 1}, L, Iy, Iz, 1500, false, true, true);
    m.loads.clear();
    MemberLoad w;
    w.wz = -1 / L;
    m.memberLoads.push_back(w);
    check_rel(first(m), 7.8373 * EI / (L * L), 0.01, "load spread along the column");
  }
  {
    // Twisting: P (Iy + Iz) / A = G J at any length, so several factors coincide.
    const Model m = column(along, 100, 4e5, 5e5, 90, false, false, false);
    const Buckling b = buckle(m, solve(m), 3);
    const double p = E / 2.6 * 90 * 100 / 9e5;
    check_true(b.trustworthy(), "coincident factors are all found");
    for (const BucklingMode& mode : b.modes) check_rel(mode.factor, p, 1e-6, "twisting column");
  }

  // ---- (B)
  std::printf("  our coefficient / textbook\n");
  row("supported square, compression, 8 across", plate(100, 100, 1, 8, 8, false, false) / 4, 1.0206);
  row("supported square, compression, 16 across", plate(100, 100, 1, 16, 16, false, false) / 4, 1.0033);
  row("supported square, shear, 8 across", plate(100, 100, 1, 8, 8, true, false) / 9.32, 1.1422);
  row("supported square, shear, 16 across", plate(100, 100, 1, 16, 16, true, false) / 9.32, 1.0309);
  row("clamped square, shear, 16 across", plate(100, 100, 1, 16, 16, true, true) / 14.64, 1.0566);
  row("supported 3:1, compression, 8 across", plate(300, 100, 1, 24, 8, false, false) / 4, 1.0208);
  row("same, a tenth as thick", plate(300, 100, 0.1, 24, 8, false, false) / 4, 1.0219);
  {
    // A square sheet tube, squeezed: each wall is a supported plate. Then a long
    // one, which bows as a whole.
    auto tube = [&](double side, double length, double t, int around, int up) {
      Model m;
      m.materials.push_back(Material{});
      m.materials[0].E = E, m.materials[0].nu = nu;
      const int n = 4 * around;
      for (int k = 0; k <= up; ++k)
        for (int i = 0; i < n; ++i) {
          const double s = side * (i % around) / around;
          const double xy[4][2] = {{s, 0}, {side, s}, {side - s, side}, {0, side - s}};
          Node p;
          p.id = k * n + i, p.x = xy[i / around][0] - side / 2, p.y = xy[i / around][1] - side / 2, p.z = length * k / up;
          m.nodes.push_back(p);
          if (k % up == 0) {
            BoundaryCondition bc;
            bc.node = p.id;
            bc.fixed = {true, true, false, false, false, false};
            m.bcs.push_back(bc);
            NodalLoad f;
            f.node = p.id, f.Fz = (k ? -1.0 : 1.0) / n;
            m.loads.push_back(f);
          }
          if (k < up) m.shells.push_back({p.id, {p.id, k * n + (i + 1) % n, (k + 1) * n + (i + 1) % n, (k + 1) * n + i}, t, 0});
        }
      BoundaryCondition hold;  // along its length, at the middle, for balance only
      hold.node = up / 2 * n;
      hold.fixed[2] = true;
      m.bcs.push_back(hold);
      return first(m);
    };
    row("square tube, walls buckle, 8 across", tube(100, 300, 1, 8, 24) * 1e4 * 12 * (1 - nu * nu) / (pi * pi * E * 4 * 400), 1.0026);
    const double I = 2.0 / 3 * 1000 * 1;  // 2 t s^3 / 3
    row("long square tube, bows as a column", tube(10, 1000, 1, 2, 60) * 1e6 / (pi * pi * E * I), 0.999);
  }

  // ---- (C)
  {
    Model m = column(along, L, Iy, Iz, 1500, true, true, false);
    const double one = first(m);
    m.loads[0].Fx *= 4;
    check_rel(first(m), one / 4, 1e-9, "four times the load, a quarter of the factor");
    m.loads[0].Fx *= -1;
    check_true(buckle(m, solve(m)).modes.empty(), "a pulled column never buckles");
    m.loads[0].Fx = 0;
    const Buckling none = buckle(m, solve(m));
    check_true(none.modes.empty() && none.trustworthy(), "nor does an unloaded one");
    bool threw = false;
    try { buckle(m, solve(m), 0); } catch (const std::exception&) { threw = true; }
    check_true(threw, "zero modes refused");
  }
  {
    // Stubs stay whole: under ten radii of gyration, the smaller one. Here that is 1.
    auto pieces = [](double len) { return cutMembers(column({1, 0, 0}, len, 1000, 100, 1500, true, true, false), 4).model.members.size(); };
    check_true(pieces(9.9) == 1, "a stub is not cut up");
    check_true(pieces(10.1) == 4, "a longer member is, judged on its weak side");
  }
  {
    // countNegative against the eigenvalues, on a matrix with some of each.
    const std::size_t n = 9;
    Skyline a(std::vector<std::size_t>(n, 0));
    Matrix d(n, n);
    std::size_t below = 0;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j) {
        const double v = std::sin(double(3 * i + 7 * j + 1)) + (i == j ? 0.5 : 0);
        a.add(i, j, v);
        d(i, j) = d(j, i) = v;
      }
    for (double v : jacobiEigenSymmetric(d).values) below += v < 0;
    check_true(below > 1 && below < n - 1, "the test matrix is indefinite");
    check_near(double(a.countNegative()), double(below), 0, "negative pivots count negative eigenvalues");
  }
  {
    // A taper is left whole and said so; wording either side of buckling.
    const std::string deck =
        "units: {force: N, length: mm, stress: MPa}\n"
        "materials:\n  - {id: m, E_MPa: 200000, poisson: 0.3}\n"
        "sections:\n  - {id: s, A_mm2: 100, Iy_mm4: 1000, Iz_mm4: 2000, J_mm4: 1500}\n"
        "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 1000, y: 0, z: 0}\n"
        "members:\n  - {id: strut, from: a, to: b, section: s, material: m}\n"
        "supports:\n  - {node: a, fix: [true, true, true, true, false, false]}\n"
        "  - {node: b, fix: [false, true, true, true, false, false]}\n"
        "loads:\n  - {node: b, Fx: -1000}\n";
    auto text = [](const std::string& s) {
      const ModelDoc d = parseModel(s);
      const Result r = solve(d.model);
      const Buckling b = buckle(d.model, r);
      return bucklingText(d, r, b) + bucklingJson(d, r, b);
    };
    auto with = [&](const std::string& from, const std::string& to) {
      std::string s = deck;
      return text(s.replace(s.find(from), from.size(), to));
    };
    const std::string fine = text(deck);
    check_true(fine.find("member strut") != std::string::npos, "the bowed member is named");
    check_true(fine.find("BUCKLED") == std::string::npos, "not past its first factor");
    check_true(fine.find("no lower factor was missed") != std::string::npos, "and says it was checked");
    check_true(fine.find("\"trustworthy\":true") != std::string::npos, "in the JSON too");
    check_true(with("Fx: -1000", "Fx: -3000").find("BUCKLED") != std::string::npos, "past it");
    check_true(with("material: m}\nsup", "material: m, section_end: s}\nsup").find("1 tapered") != std::string::npos,
               "a taper left whole is owned up to");
    // A supported sheet squeezed end to end, 2 then 8 elements across.
    auto sheet = [&](const std::string& mesh) {
      return text("units: {force: N, length: mm, stress: MPa}\nmaterials:\n  - {id: m, E_MPa: 200000, poisson: 0.3}\n"
                  "sections:\n  - {id: s, shape: round_bar, D_mm: 20}\n"
                  "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 100, y: 0, z: 0}\n"
                  "  - {id: c, x: 100, y: 100, z: 0}\n  - {id: d, x: 0, y: 100, z: 0}\n"
                  "panels:\n  - {id: skin, corners: [a, b, c, d], mesh: " + mesh + ", t_mm: 0.5, material: m}\n"
                  "members:\n  - {id: l, from: a, to: b, section: s, material: m}\n  - {id: r, from: d, to: c, section: s, material: m}\n"
                  "  - {id: e, from: b, to: c, section: s, material: m}\n"
                  "loads:\n  - {node: b, Fx: -500}\n  - {node: c, Fx: -500}\nsupports:\n"
                  "  - {node: a, fix: [true, true, true, true, true, true]}\n  - {node: d, fix: [true, true, true, true, true, true]}\n");
    };
    const std::string rough = sheet("[2, 2]"), finer = sheet("[8, 8]");
    check_true(rough.find("MESH TOO COARSE: 1 panels, skin") != std::string::npos, "a coarse panel is called out");
    check_true(rough.find("\"coarse_panels\":1") != std::string::npos, "in the JSON too");
    check_true(finer.find("MESH TOO COARSE") == std::string::npos, "eight across is enough");
  }
  return finish("test_buckling");
}
