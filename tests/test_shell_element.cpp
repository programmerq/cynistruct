// test_shell_element — shell_element.hpp through the real solver.
//
//   (A) one badly shaped, warped element: six free motions, no others
//   (B) patch tests: constant strain and constant curvature, exactly
//   (C) the problems of MacNeal & Harder 1985, doi:10.1016/0168-874X(85)90003-4
//   (D) a beam and a sheet sharing nodes: in-plane moment, and an offset
//       stiffener against composite-beam theory
//   (E) loads, supports, reports and bad input
//   (F) panels: meshing, shared edges, members that follow them
//
// (C) prints a table of answer / published answer. The numbers beside each call
// are what this element gives, good or bad, held to 0.002: they record its
// accuracy, they do not claim it. The bad ones are the element's known limits.
// Demonstrated failing 2026-12-27; the changes are listed in docs/validation.md.

#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "loadpath/eigensolver.hpp"
#include "loadpath/case_checks.hpp"
#include "loadpath/combinations.hpp"
#include "loadpath/mass_model.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

const double kPi = units::pi;

Material material(double E, double nu) {
  Material m;
  m.E = E;
  m.nu = nu;
  return m;
}

// An nx by ny sheet whose node positions come from f(i/nx, j/ny). Node (i, j)
// is j * (nx + 1) + i.
struct Sheet {
  Model m;
  int nx, ny;
  int at(int i, int j) const { return j * (nx + 1) + i; }
};

Sheet sheet(int nx, int ny, double E, double nu, double t, const std::function<Vec3(double, double)>& f) {
  Sheet s{{}, nx, ny};
  s.m.materials.push_back(material(E, nu));
  for (int j = 0; j <= ny; ++j)
    for (int i = 0; i <= nx; ++i) {
      const Vec3 p = f(double(i) / nx, double(j) / ny);
      s.m.nodes.push_back({s.at(i, j), p[0], p[1], p[2]});
    }
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      s.m.shells.push_back({j * nx + i, {s.at(i, j), s.at(i + 1, j), s.at(i + 1, j + 1), s.at(i, j + 1)}, t, 0});
  return s;
}

void fix(Model& m, int node, const char* dofs) {  // e.g. "xyzXYZ", capitals rotate
  BoundaryCondition bc;
  bc.node = node;
  for (const char* c = dofs; *c; ++c) bc.fixed[std::string("xyzXYZ").find(*c)] = true;
  m.bcs.push_back(bc);
}

// Print a ratio and hold it to what the element is known to give.
void row(const std::string& name, double ratio, double known) {
  std::printf("  %-46s %.4f\n", name.c_str(), ratio);
  check_near(ratio, known, 0.002, name);
}

double maxDiff(const Vector& a, const Vector& b) {
  double d = a.size() == b.size() ? 0 : 1e300;
  for (std::size_t i = 0; i < a.size() && i < b.size(); ++i) d = std::max(d, std::fabs(a[i] - b[i]));
  return d;
}

template <class F>
bool throws(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

// The five-element patch: 0.24 x 0.12, four inner nodes, every outer DOF set
// from `field` and every inner one free.
Model patch(const std::function<std::array<double, 6>(double, double)>& field) {
  Model m;
  m.materials.push_back(material(1e6, 0.25));
  const double xy[8][2] = {{0, 0}, {.24, 0}, {.24, .12}, {0, .12}, {.04, .02}, {.18, .03}, {.16, .08}, {.08, .08}};
  for (int i = 0; i < 8; ++i) m.nodes.push_back({i, xy[i][0], xy[i][1], 0});
  const int q[5][4] = {{0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}, {4, 5, 6, 7}};
  for (int e = 0; e < 5; ++e) m.shells.push_back({e, {q[e][0], q[e][1], q[e][2], q[e][3]}, 0.001, 0});
  for (int i = 0; i < 4; ++i) {
    BoundaryCondition bc;
    bc.node = i;
    bc.fixed = {true, true, true, true, true, true};
    bc.prescribed = field(xy[i][0], xy[i][1]);
    m.bcs.push_back(bc);
  }
  return m;
}

// Straight cantilever 6 x 0.2 x 0.1, six elements. skew: 0 rectangles,
// 1 trapezoids, 2 parallelograms, inner edges at 45 degrees.
double beam(int skew, int dof) {
  Sheet s = sheet(6, 1, 1e7, 0.3, 0.1, [&](double a, double b) {
    const int i = int(std::lround(6 * a));
    double x = 6 * a;
    if (i > 0 && i < 6 && skew > 0) x += (skew == 2 || i % 2 ? 1 : -1) * 0.2 * (b - 0.5);
    return Vec3{x, 0.2 * b, 0};
  });
  for (int j = 0; j < 2; ++j) {
    fix(s.m, s.at(0, j), "xyzXYZ");
    NodalLoad l;
    l.node = s.at(6, j);
    (dof == 0 ? l.Fx : dof == 1 ? l.Fy : l.Fz) = dof == 3 ? (j ? 5.0 : -5.0) : 0.5;
    s.m.loads.push_back(l);
  }
  const Result r = solve(s.m);
  auto u = [&](int j, int d) { return r.displacements[std::size_t(6 * s.at(6, j) + d)]; };
  return dof == 3 ? (u(1, 2) - u(0, 2)) / 0.2 : 0.5 * (u(0, dof) + u(1, dof));
}

double curvedBeam(int dof) {
  Sheet s = sheet(6, 1, 1e7, 0.25, 0.1, [](double a, double b) {
    const double r = 4.12 + 0.2 * b, th = kPi / 2 * a;
    return Vec3{r * std::cos(th), r * std::sin(th), 0};
  });
  for (int j = 0; j < 2; ++j) {
    fix(s.m, s.at(0, j), "xyzXYZ");
    NodalLoad l;
    l.node = s.at(6, j);
    (dof == 1 ? l.Fy : l.Fz) = 0.5;
    s.m.loads.push_back(l);
  }
  const Result r = solve(s.m);
  return 0.5 * (r.displacements[std::size_t(6 * s.at(6, 0) + dof)] + r.displacements[std::size_t(6 * s.at(6, 1) + dof)]);
}

// 12 long, 1.1 wide, twisted 90 degrees; load across (dof 1) or along (dof 2)
// the root width.
double twistedBeam(int n, double t, int dof) {
  Sheet s = sheet(6 * n, n, 29e6, 0.22, t, [](double a, double b) {
    const double w = 1.1 * (b - 0.5), th = kPi / 2 * a;
    return Vec3{12 * a, w * std::cos(th), w * std::sin(th)};
  });
  for (int j = 0; j <= n; ++j) fix(s.m, s.at(0, j), "xyzXYZ");
  NodalLoad l;
  l.node = s.at(6 * n, n / 2);
  (dof == 1 ? l.Fy : l.Fz) = 1;
  s.m.loads.push_back(l);
  return solve(s.m).displacements[std::size_t(6 * l.node + dof)];
}

// Quarter of a 2 x b plate, n x n, centre at the origin.
double plate(int n, double b, bool clamped, bool point) {
  Sheet s = sheet(n, n, 1.7472e7, 0.3, 1e-4, [&](double p, double q) { return Vec3{p, q * b / 2, 0}; });
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i) {
      std::string d = "xyZ";
      if (i == 0) d += "Y";
      if (j == 0) d += "X";
      if (i == n) d += clamped ? "zXY" : "zX";
      if (j == n) d += clamped ? "zXY" : "zY";
      fix(s.m, s.at(i, j), d.c_str());
    }
  if (point) s.m.loads.push_back({0, 0, 0, 1e-4});
  else
    for (const Shell& sh : s.m.shells) s.m.shellLoads.push_back({sh.id, 1e-4});
  return solve(s.m).displacements[2];
}

double roof(int n) {
  const double R = 25;
  Sheet s = sheet(n, n, 4.32e8, 0, 0.25, [&](double a, double b) {
    const double th = 40 * kPi / 180 * b;
    return Vec3{25 * a, R * std::sin(th), R * std::cos(th)};  // a = 0 is mid-length
  });
  for (int k = 0; k <= n; ++k) {
    fix(s.m, s.at(0, k), "xYZ");
    fix(s.m, s.at(n, k), "yz");
    fix(s.m, s.at(k, 0), "yXZ");
  }
  // A node named twice keeps both: the solver ORs the fixed flags.
  for (const Shell& sh : s.m.shells) s.m.shellLoads.push_back({sh.id, 0, 0, 0, -90});
  return -solve(s.m).displacements[std::size_t(6 * s.at(0, n) + 2)];
}

// Quarter hemisphere with an 18 degree hole, pulled along x and pushed along y.
double hemisphere(int n) {
  Sheet s = sheet(n, n, 6.825e7, 0.3, 0.04, [](double a, double b) {
    const double lon = kPi / 2 * a, lat = 72 * kPi / 180 * b;
    return Vec3{10 * std::cos(lat) * std::cos(lon), 10 * std::cos(lat) * std::sin(lon), 10 * std::sin(lat)};
  });
  for (int j = 0; j <= n; ++j) {
    fix(s.m, s.at(0, j), "yXZ");
    fix(s.m, s.at(n, j), "xYZ");
  }
  fix(s.m, s.at(0, 0), "z");
  s.m.loads.push_back({s.at(0, 0), 1, 0, 0});
  s.m.loads.push_back({s.at(n, 0), 0, -1, 0});
  return solve(s.m).displacements[0];
}

}  // namespace

int main() {
  // ---- (A)
  {
    const std::array<Vec3, 4> p = {{{0, 0, 3}, {50, 8, -2}, {61, 44, 4}, {-6, 33, 0}}};
    const ShellGeometry g = shellGeometry(p);
    const ShellMatrices sm = shellLocalStiffness(g, isotropicShell(2e5, 0.3, 2e5 / 2.6, 4));
    const Matrix T = shellTransform(g), k = globalStiffness(sm.k, T);
    double big = 0;
    for (std::size_t i = 0; i < 24; ++i) big = std::max(big, k(i, i));
    check_true(k.max_abs_diff(k.transpose()) <= 1e-9 * big, "symmetric");
    for (int mode = 0; mode < 6; ++mode) {
      Vector d(24, 0.0);
      for (std::size_t n = 0; n < 4; ++n) {
        if (mode < 3) { d[6 * n + std::size_t(mode)] = 1; continue; }
        Vec3 w = {0, 0, 0};
        w[std::size_t(mode - 3)] = 1;
        const Vec3 u = vcross(w, p[n]);
        for (std::size_t c = 0; c < 3; ++c) { d[6 * n + c] = u[c]; d[6 * n + 3 + c] = w[c]; }
      }
      const Vector f = k * d;
      for (double v : f) check_near(v, 0, 1e-8 * big, "rigid motion is free");
    }
    // Lengths scaled so translations and rotations compare.
    Matrix ks = k;
    for (std::size_t i = 0; i < 24; ++i)
      for (std::size_t j = 0; j < 24; ++j) ks(i, j) *= (i % 6 > 2 ? 0.02 : 1) * (j % 6 > 2 ? 0.02 : 1);
    int zero = 0;
    for (double v : jacobiEigenSymmetric(ks).values) zero += std::fabs(v) < 1e-9 * big;
    check_near(zero, 6, 0, "exactly six zero-energy motions");
  }

  // ---- (B) Table 2 of the paper: stresses 1333, 1333, 400 and +-0.667, 0.200.
  {
    const Model m = patch([](double x, double y) {
      return std::array<double, 6>{1e-3 * (x + y / 2), 1e-3 * (y + x / 2), 0, 0, 0, 0};
    });
    const Result r = solve(m);
    for (std::size_t n = 4; n < 8; ++n) {
      const double x = m.nodes[n].x, y = m.nodes[n].y;
      check_rel(r.displacements[6 * n], 1e-3 * (x + y / 2), 1e-9, "membrane patch u");
      check_rel(r.displacements[6 * n + 1], 1e-3 * (y + x / 2), 1e-9, "membrane patch v");
      check_near(r.displacements[6 * n + 5], 0, 1e-12, "membrane patch rotation");
    }
    for (const ShellForce& s : r.shellForces)
      for (const ShellResultants& q : s.at)
        check_rel(planeVonMises(q.N[0], q.N[1], q.N[2]) / 0.001,
                  planeVonMises(4000.0 / 3, 4000.0 / 3, 400), 1e-9, "membrane patch stress");
  }
  {
    const Model m = patch([](double x, double y) {
      return std::array<double, 6>{0, 0, 1e-3 * (x * x + x * y + y * y) / 2, 1e-3 * (y + x / 2), -1e-3 * (x + y / 2), 0};
    });
    const Result r = solve(m);
    for (std::size_t n = 4; n < 8; ++n) {
      const double x = m.nodes[n].x, y = m.nodes[n].y;
      check_rel(r.displacements[6 * n + 2], 1e-3 * (x * x + x * y + y * y) / 2, 1e-7, "bending patch w");
      check_rel(r.displacements[6 * n + 3], 1e-3 * (y + x / 2), 1e-7, "bending patch rx");
    }
    for (const ShellForce& s : r.shellForces)
      check_rel(s.peakVonMises(0.001), planeVonMises(2.0 / 3, 2.0 / 3, 0.2), 1e-6, "bending patch stress");
  }

  // Pure bending in the sheet's own plane, one element deep: stress M y / I along
  // it and none across it.
  {
    Sheet s = sheet(6, 1, 2e5, 0.3, 2, [](double a, double b) { return Vec3{60 * a, 10 * b, 0}; });
    fix(s.m, s.at(0, 0), "xyzXYZ");
    fix(s.m, s.at(0, 1), "xz");
    s.m.loads.push_back({s.at(6, 0), 100});
    s.m.loads.push_back({s.at(6, 1), -100});
    for (const ShellForce& f : solve(s.m).shellForces)
      for (std::size_t g = 0; g < 4; ++g) {
        const double y = (g < 2 ? -5 : 5) / std::sqrt(3.0), sigma = -1000 * y / (2 * 1000 / 12.0);
        // The two fixed drilling rotations at node 0 disturb the first element.
        if (f.id == 0) continue;
        check_near(f.at[g].N[0] / 2, sigma, 0.02 * std::fabs(sigma), "in-plane bending stress");
        check_near(f.at[g].N[1] / 2, 0, 0.02 * std::fabs(sigma), "no stress across the sheet");
      }
  }

  // ---- (C)
  std::printf("  MacNeal-Harder problem                         ours / published\n");
  const char* shapes[] = {"rectangles", "trapezoids", "parallelograms"};
  const double known[3][4] = {{0.9957, 0.9929, 0.9801, 0.9407},
                              {0.9993, 0.0512, 0.9632, 0.8842},
                              {0.9992, 0.6294, 0.978, 0.8491}};
  const char* pulls[] = {"extension", "in-plane shear", "out-of-plane shear", "twist"};
  const double ref[] = {3e-5, 0.1081, 0.4321, 0.03208};
  for (int k = 0; k < 3; ++k)
    for (int d = 0; d < 4; ++d)
      row(std::string("beam, ") + shapes[k] + ", " + pulls[d], beam(k, d) / ref[d], known[k][d]);
  row("curved beam, in-plane", curvedBeam(1) / 0.08734, 0.887);
  row("curved beam, out-of-plane", curvedBeam(2) / 0.5022, 0.9422);
  for (int k = 0; k < 3; ++k) {
    const int n = 2 << k;
    const double in[] = {0.9994, 1.0008, 1.0015}, out[] = {1.0039, 1.002, 1.0019};
    row("twisted beam " + std::to_string(6 * n) + " long, in-plane", twistedBeam(n, 0.32, 2) / 0.005424, in[k]);
    row("twisted beam " + std::to_string(6 * n) + " long, out-of-plane", twistedBeam(n, 0.32, 1) / 0.001754, out[k]);
  }
  for (int k = 0; k < 2; ++k) {
    const int n = 4 << k;
    const std::string s = ", " + std::to_string(n) + " x " + std::to_string(n);
    row("square plate, supported, pressure" + s, plate(n, 2, false, false) / 4.062, k ? 0.9988 : 0.9949);
    row("square plate, supported, point" + s, plate(n, 2, false, true) / 11.60, k ? 0.9982 : 0.9947);
    row("square plate, clamped, pressure" + s, plate(n, 2, true, false) / 1.26, k ? 1.0013 : 0.9926);
    row("square plate, clamped, point" + s, plate(n, 2, true, true) / 5.60, k ? 0.9919 : 0.965);
    row("1:5 plate, supported, pressure" + s, plate(n, 10, false, false) / 12.97, k ? 0.9948 : 0.9779);
    row("1:5 plate, clamped, pressure" + s, plate(n, 10, true, false) / 2.56, k ? 1.0012 : 0.9699);
    row("1:5 plate, supported, point" + s, plate(n, 10, false, true) / 16.96, k ? 0.977 : 0.9276);
    row("1:5 plate, clamped, point" + s, plate(n, 10, true, true) / 7.23, k ? 0.9462 : 0.8254);
    row("Scordelis-Lo roof" + s, roof(n) / 0.3024, k ? 1.0048 : 1.0449);
    row("hemisphere" + s, hemisphere(n) / 0.0940, k ? 0.9428 : 0.5828);
  }
  row("hemisphere, 16 x 16", hemisphere(16) / 0.0940, 0.9875);
  row("Scordelis-Lo roof, 16 x 16", roof(16) / 0.3024, 0.9975);

  // ---- (D) An in-plane arm on the tip of a sheet cantilever carries a moment
  // into the sheet. Sheet: 200 x 40 x 2; arm 60 beyond it, nearly rigid; force
  // across the arm's tip. Ended at ONE node the joint has no size, and a moment
  // at a point turns an elastic sheet without limit as the mesh is refined. Run
  // 40 into the sheet, through its nodes, the joint has a size and settles.
  std::printf("  arm on a sheet: joint turn / turn of the sheet's end\n");
  double before = 0;
  for (int lap = 0; lap < 2; ++lap)
    for (int n : {2, 4, 8, 16}) {
      Sheet s = sheet(5 * n, n, 2e5, 0.3, 2, [](double a, double b) { return Vec3{200 * a, 40 * (b - 0.5), 0}; });
      for (int k = 0; k <= n; ++k) fix(s.m, s.at(0, k), "xyzXYZ");
      const int root = s.at(5 * n, n / 2), tip = int(s.m.nodes.size());
      s.m.nodes.push_back({tip, 260, 0, 0});
      s.m.sections.push_back({0, 1e5, 1e9, 1e9, 1e9, {}, {}});
      for (int k = 0; k <= lap * n; ++k) {
        Member arm;
        arm.id = k;
        arm.fromNode = root - k;
        arm.toNode = k ? root - k + 1 : tip;
        s.m.members.push_back(arm);
      }
      s.m.loads.push_back({tip, 0, 10, 0});
      const Result r = solve(s.m);
      auto u = [&](int node, int d) { return r.displacements[std::size_t(6 * node + d)]; };
      const double turn = u(root, 5) / (10 * 160 * 180.0 / (2e5 * 2 * 64000 / 12.0));
      std::printf("    %-44s %.3f\n", (std::string(lap ? "run in 40 mm, " : "one node, ") + std::to_string(n) + " deep").c_str(), turn);
      if (lap) check_near(turn, 1.08, 0.01, "an arm run into the sheet settles");
      else check_true(turn > 3 * before && turn > 6, "an arm at one node softens with every refinement");
      before = turn;
    }
  // A strip 50 x 2 with a 10 x 20 bar under it, centre 11 below the strip's, as
  // a cantilever. Composite section by hand; no Poisson effect.
  {
    const double A1 = 100, A2 = 200, yc = A2 * 11 / (A1 + A2);
    const double I = 50 * 8 / 12.0 + A1 * yc * yc + 10 * 8000 / 12.0 + A2 * (11 - yc) * (11 - yc);
    for (int n : {8, 16}) {
      Sheet s = sheet(n, 2, 7e4, 0, 2, [](double a, double b) { return Vec3{1000 * a, 50 * (b - 0.5), 0}; });
      for (int j = 0; j < 3; ++j) {
        fix(s.m, s.at(0, j), "xyzXYZ");
        s.m.loads.push_back({s.at(n, j), 0, 0, -10});
      }
      s.m.sections.push_back({0, A2, 20 * 1000 / 12.0, 10 * 8000 / 12.0, 5000, {}, {}});
      for (int i = 0; i < n; ++i) {
        Member b;
        b.id = i;
        b.fromNode = s.at(i, 1);
        b.toNode = s.at(i + 1, 1);
        b.offset = std::array<double, 3>{0, 0, -11};
        s.m.members.push_back(b);
      }
      const Result r = solve(s.m);
      const double d = -r.displacements[std::size_t(6 * s.at(n, 1) + 2)];
      row("offset stiffener, " + std::to_string(n) + " long", d / (30 * 1e9 / (3 * 7e4 * I)), 1.0);
      // Bar and strip carry equal and opposite forces: M (area moment) / I.
      const double N = r.memberForces[0].axialTension;
      row("  bar force at the root", N / (-30 * (1000 - 500.0 / n) * A2 * (11 - yc) / I), 0.998);
    }
  }

  // ---- (E)
  {
    // A tilted sheet, pressure plus a global load, as a deck.
    const std::string deck =
        "units: {force: N, length: mm, stress: MPa}\n"
        "materials:\n  - {id: m, E_MPa: 200000, poisson: 0.3, density_kg_m3: 8000, yield_MPa: 200}\n"
        "sections:\n  - {id: s, shape: round_bar, D_mm: 5}\n"
        "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 40, y: 0, z: 30}\n"
        "  - {id: c, x: 40, y: 60, z: 30}\n  - {id: d, x: 0, y: 60, z: 0}\n"
        "members:\n  - {id: k, from: a, to: b, section: s, material: m, offset_mm: [3, 0, -4]}\n"
        "shells:\n  - {id: p, nodes: [a, b, c, d], t_mm: 2, material: m}\n"
        "shell_loads:\n  - {shell: p, pressure: 0.01, case: air}\n  - {shell: all, wz: -0.002, case: dead}\n"
        "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n"
        "  - {node: d, fix: [true, true, true, true, true, true]}\n"
        "combinations:\n  - {id: both, factors: {air: 2, dead: 3}}\n";
    const ModelDoc d = parseModel(deck);
    const Result r = solve(d.model);
    const auto w = globalWrench(d.model, r.reactions);
    // Area 50 x 60; normal (-0.6, 0, 0.8).
    check_near(w[0], 0.01 * 3000 * 0.6, 1e-9, "pressure acts along the normal");
    check_near(w[2], -(0.01 * 3000 * 0.8 - 0.002 * 3000), 1e-9, "global load acts down");
    requireTrustworthy(d, d.model, r);
    const auto w2 = globalWrench(d.model, solveCombination(d.model, d.model.combinations[0]).reactions);
    check_near(w2[2], -(2 * 0.01 * 3000 * 0.8 - 3 * 0.002 * 3000), 1e-9, "combination factors shell loads");
    const ModelDoc back = parseModel(serializeModel(d));
    check_near(maxDiff(solve(back.model).displacements, r.displacements), 0, 0, "deck round trip");
    const double bar = kPi / 4 * 25 * 50;
    check_rel(buildMassModel(d.model).total(), 8e-9 * (3000 * 2 + bar), 1e-12, "mass");
    check_true(textReport(d, r).find("peak sheet stress") != std::string::npos, "text report has the sheet");
    const yaml::Node js = yaml::parse("r: " + jsonReport(d, r)).at("r").at("shells").seq()[0];
    check_rel(js.at("von_mises").asDouble(), r.shellForces[0].peakVonMises(2), 1e-9, "JSON has the sheet");
    // The same sheet held by supports whose axes are turned.
    Model turned = d.model;
    for (BoundaryCondition& bc : turned.bcs) bc.frame = {{{0.8, 0, 0.6}, {0, 1, 0}, {-0.6, 0, 0.8}}};
    check_near(maxDiff(solve(turned).displacements, r.displacements), 0, 1e-9 * std::fabs(r.displacements[8]),
               "turned support axes change nothing when all are fixed");

    auto refuse = [&](const std::string& from, const std::string& to, const std::string& what) {
      std::string bad = deck;
      bad.replace(bad.find(from), from.size(), to);
      check_true(throws([&] { solve(parseModel(bad).model); }), "refused: " + what);
    };
    refuse("[a, b, c, d]", "[a, c, b, d]", "nodes out of order");
    refuse("[a, b, c, d]", "[a, b, c]", "three nodes");
    refuse("[a, b, c, d]", "[a, b, b, d]", "a repeated node");
    refuse("t_mm: 2", "t_mm: 0", "no thickness");
    refuse("shell: p", "shell: q", "a load on no shell");
  }

  // ---- (F) panels: two sheets at right angles sharing edge b-c, a stiffener
  // along it with a hinge at one end, and one along an edge no panel has.
  {
    const std::string deck =
        "units: {force: N, length: mm, stress: MPa}\n"
        "materials:\n  - {id: m, E_MPa: 200000, poisson: 0.3, density_kg_m3: 8000}\n"
        "sections:\n  - {id: s, shape: round_bar, D_mm: 5}\n"
        "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 40, y: 0, z: 0}\n"
        "  - {id: c, x: 40, y: 60, z: 0}\n  - {id: d, x: 0, y: 60, z: 0}\n"
        "  - {id: e, x: 40, y: 0, z: 30}\n  - {id: f, x: 40, y: 60, z: 30}\n"
        "panels:\n  - {id: floor, corners: [a, b, c, d], mesh: [2, 3], t_mm: 2, material: m}\n"
        "  - {id: wall, corners: [c, b, e, f], mesh: [3, 1], t_mm: 1, material: m}\n"
        "members:\n  - {id: lip, from: c, to: b, section: s, material: m, joint: {end2: {krx: 0}}}\n"
        "  - {id: tie, from: d, to: f, section: s, material: m}\n"
        "member_loads:\n  - {member: lip, wz: -1}\n"
        "shell_loads:\n  - {panel: wall, pressure: 0.5}\n"
        "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n"
        "  - {node: d, fix: [true, true, true, true, true, true]}\n";
    const ModelDoc d = parseModel(deck);
    const Model& m = d.model;
    check_near(double(m.nodes.size()), 12 + 4, 0, "shared edge nodes are made once");
    check_near(double(m.shells.size()), 9, 0, "shells");
    check_near(double(m.members.size()), 4, 0, "the lip is split and the tie is not");
    check_true(d.memberLabel[0] == "lip.1" && d.nodeLabel[std::size_t(m.members[0].fromNode)] == "c" &&
                   d.nodeLabel[std::size_t(m.members[2].toNode)] == "b", "pieces run the way the member did");
    check_true(!m.members[0].joint && !m.members[1].joint && m.members[2].joint && m.members[2].joint->end2.krx,
               "the hinge stays at the far end only");
    for (std::size_t i = 1; i < 3; ++i)
      check_true(m.members[i].fromNode == m.members[i - 1].toNode, "pieces join up");
    bool inside = false;
    for (std::size_t i = 0; i < m.nodes.size(); ++i)
      if (d.nodeLabel[i] == "floor.1.2") inside = m.nodes[i].x == 20 && std::fabs(m.nodes[i].y - 40) < 1e-12;
    check_true(inside, "an inner node is where its name says");
    const Result r = solve(m);
    const auto w = globalWrench(m, r.reactions);
    // Wall normal: (b - c) x (e - b) = -y cross +z = -x.
    check_near(w[0], 0.5 * 60 * 30, 1e-6, "panel pressure");
    check_near(w[2], 60, 1e-6, "a split member keeps its whole load");
    auto refuse = [&](const std::string& from, const std::string& to, const std::string& what) {
      std::string bad = deck;
      bad.replace(bad.find(from), from.size(), to);
      check_true(throws([&] { parseModel(bad); }), "refused: " + what);
    };
    refuse("mesh: [3, 1]", "mesh: [2, 1]", "a shared edge divided two ways");
    refuse("mesh: [3, 1]", "mesh: [3, 0]", "no elements");
    refuse("mesh: [3, 1]", "mesh: [2.5, 1]", "part of an element");
    refuse("wall, corners: [c, b, e, f]", "wall, corners: [c, b, b, f]", "a repeated corner");
    refuse("panel: wall", "panel: roof", "a load on no panel");
    refuse("wz: -1", "wz: -1, a: 5", "a part-length load on a split member");
    refuse("joint: {end2: {krx: 0}}", "section_end: s", "a taper along a meshed edge");
  }
  return finish("test_shell_element");
}
