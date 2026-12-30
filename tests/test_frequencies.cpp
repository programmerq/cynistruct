// test_frequencies.cpp — natural frequencies (frequencies.hpp).
//
//   (A) beams against closed forms: end conditions, both planes, stretching,
//       twisting, taper, a tip mass, a free beam, a skew support
//   (B) sheets: a supported plate, a free one, stretching, a sheet with a beam
//   (C) rigid motions, mechanisms, refusals, missing density, wording
//
// Bending is Euler and Bernoulli's: w = (beta L)^2 sqrt(E I / (rho A L^4)), with
// beta L the root of each end condition's own equation, solved here.
//
// @design 2026-12-27

#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "loadpath/frequencies.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double E = 2e5, nu = 0.3, rho = 7.85e-9, L = 1000, A = 200, Iy = 4000, Iz = 9000, J = 6000;

double root(const std::function<double(double)>& f, double lo, double hi) {
  const bool up = f(hi) > 0;
  for (int i = 0; i < 100; ++i) {
    const double x = 0.5 * (lo + hi);
    ((f(x) > 0) == up ? hi : lo) = x;
  }
  return lo;
}

const std::array<bool, 6> kClamped = {true, true, true, true, true, true}, kFree = {};

// A beam along `dir` in `n` equal members; supports are in its own axes.
Model beam(const Vec3& dir, int n, std::array<bool, 6> first, std::array<bool, 6> last) {
  Model m;
  Material mat;
  mat.E = E, mat.nu = nu, mat.density = rho;
  m.materials = {mat};
  Section s;
  s.A = A, s.Iy = Iy, s.Iz = Iz, s.J = J;
  m.sections = {s};
  const double len = vnorm(dir);
  const Vec3 x = {dir[0] / len, dir[1] / len, dir[2] / len};
  Vec3 y = std::fabs(x[2]) < 0.9 ? vcross({0, 0, 1}, x) : vcross({1, 0, 0}, x);
  const double ny = vnorm(y);
  for (double& v : y) v /= ny;
  for (int i = 0; i <= n; ++i) {
    Node p;
    p.id = i, p.x = L * i / n * x[0], p.y = L * i / n * x[1], p.z = L * i / n * x[2];
    m.nodes.push_back(p);
  }
  for (int i = 0; i < n; ++i) {
    Member q;
    q.id = i, q.fromNode = i, q.toNode = i + 1;
    m.members.push_back(q);
  }
  const std::pair<int, std::array<bool, 6>> ends[2] = {{0, first}, {n, last}};
  for (const auto& e : ends) {
    if (e.second == kFree) continue;
    BoundaryCondition bc;
    bc.node = e.first, bc.fixed = e.second, bc.frame = Mat3{x, y, vcross(x, y)};
    m.bcs.push_back(bc);
  }
  return m;
}

Vibration run(const Model& m, std::size_t count) {
  Vibration v = vibrate(m, count);
  check_true(v.trustworthy(), "converged and complete");
  check_true(v.modes.size() == count, "as many as asked");
  return v;
}

double bend(double betaL, double I, double AA = A) {
  return betaL * betaL * std::sqrt(E * I / (rho * AA)) / (L * L) / (2 * pi);
}

// A square sheet, side a, thickness t, n by n.
Model sheet(int n, double a, double t) {
  Model m;
  Material mat;
  mat.E = E, mat.nu = nu, mat.density = rho;
  m.materials = {mat};
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i) {
      Node p;
      p.id = j * (n + 1) + i, p.x = a * i / n, p.y = a * j / n;
      m.nodes.push_back(p);
    }
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i) {
      Shell s;
      const int k = j * (n + 1) + i;
      s.id = j * n + i, s.nodes = {k, k + 1, k + n + 2, k + n + 1}, s.t = t;
      m.shells.push_back(s);
    }
  return m;
}

const char* kDeck =
    "units: {force: N, length: mm, stress: MPa}\nmaterials:\n  - {id: m, E_MPa: 200000, poisson: 0.3, density_kg_m3: 7850}\n"
    "  - {id: ghost, E_MPa: 200000, poisson: 0.3}\nsections:\n  - {id: s, shape: round_bar, D_mm: 20}\n"
    "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 1000, y: 0, z: 0}\n  - {id: c, x: 1000, y: 500, z: 0}\n"
    "members:\n  - {id: one, from: a, to: b, section: s, material: m}\n  - {id: two, from: b, to: c, section: s, material: m}\n";

}  // namespace

int main() {
  // ---- (A) beams ----
  const std::vector<Vec3> ways = {{1, 0, 0}, {0, 0, 1}, {1, 2, 3}};
  auto cantilever = [](double x) { return std::cos(x) * std::cosh(x) + 1; };
  auto freeEnds = [](double x) { return std::cos(x) * std::cosh(x) - 1; };
  const double c1 = root(cantilever, 1, 3), c2 = root(cantilever, 4, 5), f1 = root(freeEnds, 4, 5.5);
  for (const Vec3& way : ways) {
    const Vibration c = run(beam(way, 1, kClamped, kFree), 4);
    check_rel(c.modes[0].hz, bend(c1, Iy), 1e-4, "cantilever, weak way");
    check_rel(c.modes[1].hz, bend(c1, Iz), 1e-4, "cantilever, strong way");
    check_rel(c.modes[2].hz, bend(c2, Iy), 2e-3, "cantilever, second, weak way");
    check_rel(c.modes[3].hz, bend(c2, Iz), 2e-3, "cantilever, second, strong way");
    const Vibration s = run(beam(way, 2, {true, true, true, true, false, false}, {false, true, true, true, false, false}), 2);
    check_rel(s.modes[0].hz, bend(pi, Iy), 1e-4, "pinned ends, on a skew support");
    check_rel(s.modes[1].hz, bend(pi, Iz), 1e-4, "pinned ends, strong way");
    const Vibration f = run(beam(way, 1, kFree, kFree), 2);
    check_true(f.rigid == 6, "a free beam has six rigid motions");
    check_rel(f.modes[0].hz, bend(f1, Iy), 3e-3, "free beam");
    check_rel(f.modes[1].hz, bend(f1, Iz), 3e-3, "free beam, strong way");
  }
  {  // Only sliding, then only turning: quarter waves. Spread mass reads high by (pi/2n)^2/24.
    const std::array<bool, 6> slide = {false, true, true, true, true, true}, turn = {true, true, true, false, true, true};
    Model m = beam({1, 2, 3}, 4, kClamped, slide);
    for (Model* p : {&m}) {
      for (int i = 1; i < 4; ++i) {
        BoundaryCondition bc = p->bcs[1];
        bc.node = i;
        p->bcs.push_back(bc);
      }
    }
    const double high = 1 + std::pow(pi / 32, 2) / 24;
    Model t = m;
    for (BoundaryCondition& bc : t.bcs)
      if (bc.node) bc.fixed = turn;
    // Members are cut in four and their inner nodes are not held, so look for each wave.
    auto nearest = [](const Model& x, double hz) {
      const Vibration v = run(x, 20);
      double best = 0;
      for (const VibrationMode& k : v.modes)
        if (std::fabs(k.hz - hz) < std::fabs(best - hz)) best = k.hz;
      return best;
    };
    const double sound = std::sqrt(E / rho) / (4 * L), twist = std::sqrt(E / (2 * (1 + nu)) * J / (rho * (Iy + Iz))) / (4 * L);
    check_rel(nearest(m, sound), sound * high, 1e-5, "stretching along the beam");
    check_rel(nearest(t, twist), twist * high, 1e-5, "twisting about it");
  }
  {  // Built-in ends that give, spring k each: tan u + tanh u = -4 u EI / (k L), u = beta L / 2.
    for (double ratio : {0.02, 2.0, 50.0}) {  // k L / E I
      Model m = beam({1, 2, 3}, 1, kClamped, kClamped);
      MemberJoint j;
      j.end1.kry = j.end2.kry = ratio * E * Iy / L;
      j.end1.krz = j.end2.krz = ratio * E * Iz / L;
      m.members[0].joint = j;
      const double u = root([&](double x) { return std::tan(x) + std::tanh(x) + 4 * x / ratio; }, pi / 2 + 1e-9, 2.4);
      const Vibration v = run(m, 2);
      check_rel(v.modes[0].hz, bend(2 * u, Iy), 2e-3, "ends that give");
      check_rel(v.modes[1].hz, bend(2 * u, Iz), 2e-3, "ends that give, strong way");
    }
  }
  {  // A heavy tip: w^2 = 3 E I / (L^3 (M + 33/140 m)), good to 0.1% when M is ten times m.
    Model m = beam({1, 0, 0}, 1, kClamped, kFree);
    const double own = rho * A * L, tip = 10 * own;
    m.masses.push_back({1, tip});
    const Vibration v = run(m, 2);
    check_rel(v.modes[0].hz, std::sqrt(3 * E * Iy / (L * L * L * (tip + 33.0 / 140 * own))) / (2 * pi), 1e-3, "tip mass");
    check_rel(v.modes[1].hz, std::sqrt(3 * E * Iz / (L * L * L * (tip + 33.0 / 140 * own))) / (2 * pi), 1e-3, "tip mass, strong way");
    check_rel(v.mass, own + tip, 1e-12, "mass reported");
  }
  {  // A taper's mass: total, and where its middle lies.
    const Matrix m = beamMass(rho, A, 3 * A, L, 40);
    double sum = 0, first = 0, turn = 0;
    for (std::size_t j = 0; j < 12; ++j) sum += m(1, j) * (j % 6 == 1) + m(7, j) * (j % 6 == 1);
    for (std::size_t j : {0u, 6u}) first += m(6, j), turn += m(3, j + 3) + m(9, j + 3);
    check_rel(sum, 2 * rho * A * L, 1e-12, "taper: total mass");
    check_rel(first / sum, 7.0 / 12, 1e-12, "taper: mean position");
    check_rel(turn, 40 * sum, 1e-12, "taper: twisting inertia");
    // Turning about its own end as a rigid bar: rho A L^3 (1/3 + 2/4).
    double swing = 0;
    const Vector rigid = {0, 0, 0, 0, 0, 1, 0, L, 0, 0, 0, 1};
    for (std::size_t i = 0; i < 12; ++i)
      for (std::size_t j = 0; j < 12; ++j) swing += rigid[i] * m(i, j) * rigid[j];
    check_rel(swing, rho * A * L * L * L * (1.0 / 3 + 0.5), 1e-12, "taper: swinging about its end");
  }

  // ---- (B) sheets ----
  {
    const double a = 1000, t = 10, D = E * t * t * t / 12 / (1 - nu * nu);
    double before = 0;
    for (int n : {8, 16}) {
      Model m = sheet(n, a, t);
      for (int k = 0; k < (n + 1) * (n + 1); ++k) {
        const bool ex = k % (n + 1) == 0 || k % (n + 1) == n, ey = k / (n + 1) == 0 || k / (n + 1) == n;
        BoundaryCondition bc;
        bc.node = k;
        bc.fixed = {true, true, ex || ey, ey, ex, true};  // edges held down, hard; no motion in plane
        if (!ex) bc.fixed[4] = false;
        if (!ey) bc.fixed[3] = false;
        if (ex && !ey) bc.fixed[3] = true, bc.fixed[4] = false;
        if (ey && !ex) bc.fixed[4] = true, bc.fixed[3] = false;
        m.bcs.push_back(bc);
      }
      const Vibration v = run(m, 3);
      const double exact = 2 * pi * pi * std::sqrt(D / (rho * t)) / (a * a) / (2 * pi);
      const double off = v.modes[0].hz / exact - 1;
      std::printf("  supported plate, %2d across: %+.2f%%, then %.3f and %.3f times the first (2.5)\n", n, 100 * off,
                  v.modes[1].hz / v.modes[0].hz, v.modes[2].hz / v.modes[0].hz);
      check_true(off > 0 && off < 1.28 / (n * n), "supported plate");  // 2% at 8 across
      check_rel(v.modes[1].hz, v.modes[2].hz, 1e-6, "its second and third are a pair");
      if (before != 0) check_true(std::fabs(off) < 0.3 * std::fabs(before), "four times nearer on half the mesh size");
      before = off;
    }
    const Vibration v = run(sheet(8, a, t), 1);
    check_true(v.rigid == 6, "a free sheet has six rigid motions");
    // Rigid motion: the sheet's mass, and its inertia about its own centre line.
    const std::array<Vec3, 4> p = {Vec3{0, 0, 0}, Vec3{200, 0, 0}, Vec3{200, 100, 0}, Vec3{0, 100, 0}};
    const Matrix q = shellMass(shellGeometry(p), {rho * t, rho * t * t * t / 12, true});
    double push = 0, tip = 0;
    const double y[4] = {-50, -50, 50, 50}, own = rho * t * 200 * 100;
    for (std::size_t i = 0; i < 4; ++i)
      for (std::size_t j = 0; j < 4; ++j)
        push += q(6 * i, 6 * j), tip += y[i] * q(6 * i + 2, 6 * j + 2) * y[j] + q(6 * i + 3, 6 * j + 3);
    check_rel(push, own, 1e-12, "sheet mass");
    check_rel(tip, own * (100.0 * 100 + t * t) / 12, 1e-12, "sheet inertia, its thickness counted");
  }
  {  // A strip carrying a beam: both masses, both stiffnesses.
    const int n = 10;
    Model m = beam({1, 0, 0}, n, kClamped, kFree);
    const double w = 10, t = 4;
    for (int i = 0; i <= n; ++i)
      for (int side : {-1, 1}) {
        Node p = m.nodes[i];
        p.id = 100 * (side + 2) + i, p.y = side * w / 2;
        m.nodes.push_back(p);
      }
    for (int i = 0; i < n; ++i)
      for (int side : {-1, 1}) {
        Shell s;
        s.id = static_cast<ShellId>(m.shells.size()), s.t = t;
        const int o = 100 * (side + 2);
        if (side < 0) s.nodes = {o + i, o + i + 1, i + 1, i};
        else s.nodes = {i, i + 1, o + i + 1, o + i};
        m.shells.push_back(s);
      }
    for (int side : {-1, 1}) {
      BoundaryCondition bc = m.bcs[0];
      bc.node = 100 * (side + 2);
      m.bcs.push_back(bc);
    }
    const Vibration v = run(m, 1);
    // The first shape is sideways, where the beam is weaker and the strip is deep.
    const double I = Iy + t * w * w * w / 12, mass = A + w * t;
    check_rel(v.modes[0].hz, bend(c1, I, mass), 5e-3, "a strip and a beam sharing nodes");
  }

  {  // Foil: a held sheet stays right however thin, and a free one says when it is not.
    for (double t : {1.0, 0.1}) {
      Model m = sheet(12, 1000, t);
      for (int j = 0; j <= 12; ++j) {
        BoundaryCondition bc;
        bc.node = 13 * j, bc.fixed = kClamped;
        m.bcs.push_back(bc);
      }
      const double per = std::sqrt(E / (12 * (1 - nu * nu) * rho)) / 1e6 / (2 * pi);
      static double ratio = 0;
      const double hz = run(m, 1).modes[0].hz / (per * t);
      if (ratio == 0) ratio = hz;
      check_rel(hz, ratio, 1e-3, "a cantilevered sheet's frequency goes as its thickness");
    }
    const double thick = run(sheet(12, 1000, 1.0), 1).modes[0].hz, thin = run(sheet(12, 1000, 0.1), 1).modes[0].hz;
    check_rel(thin * 10, thick, 1e-4, "and a free sheet's too");
    check_true(!vibrate(sheet(12, 1000, 0.01), 1).trustworthy(), "a free foil's frequency is not vouched for");
  }

  // ---- (C) rigid motions, refusals, words ----
  {
    Model m = beam({1, 0, 0}, 2, {true, true, true, true, false, false}, kFree);
    const Vibration v = run(m, 3);
    check_true(v.rigid == 2, "a beam on one hinge swings two ways");
    auto text = [](const std::string& more, std::string deck = kDeck) {
      const ModelDoc d = parseModel(deck + more);
      const Vibration q = vibrate(d.model, 3);
      return vibrationText(d, q) + vibrationJson(d, q);
    };
    const std::string held = "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n";
    const std::string hung = "supports:\n  - {node: a, fix: [true, true, true, true, true, false]}\n";
    check_true(text("").find("nothing holds this structure: 6 rigid motions") != std::string::npos, "free body");
    check_true(text("").find("\"rigid_motions\":6") != std::string::npos, "in the JSON too");
    check_true(text(hung).find("MECHANISM: 1 motions") != std::string::npos, "a hinge is a mechanism");
    const std::string fine = text(held);
    check_true(fine.find("MECHANISM") == std::string::npos && fine.find("nothing holds") == std::string::npos, "held is neither");
    check_true(fine.find("no lower frequency was missed") != std::string::npos, "says it was checked");
    check_true(fine.find("NO DENSITY") == std::string::npos, "every member has mass");
    std::string ghost = kDeck;
    ghost.replace(ghost.rfind("material: m"), 11, "material: ghost");
    check_true(text(held, ghost).find("NO DENSITY: 1 members") != std::string::npos, "a member with no density is owned up to");
    auto refuses = [](const Model& x, std::size_t count, const char* why) {
      try {
        vibrate(x, count);
      } catch (const std::exception&) {
        return check_true(true, why);
      }
      check_true(false, why);
    };
    Model none = m;
    none.materials[0].density.reset();
    refuses(none, 3, "no mass at all is refused");
    refuses(m, 0, "no modes is refused");
    refuses(m, 21, "too many modes is refused");
    Model loose = m;
    Node far;
    far.id = 77, far.y = 500;
    loose.nodes.push_back(far);
    BoundaryCondition bc;
    bc.node = 77, bc.fixed = kClamped;
    loose.bcs.push_back(bc);
    loose.masses.push_back({77, 1e-3});
    refuses(loose, 3, "a mass on a node nothing joins is refused");
  }
  return finish("test_frequencies");
}
