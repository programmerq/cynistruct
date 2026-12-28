// test_section_shape — section_shape.hpp: dimensions in, properties out.
//
//   (A) rectangular tube against the tables of EN 10210-2
//   (B) solid rectangle in torsion against tabulated coefficients
//   (C) thin_wall against sections with an exact answer
//   (D) a section turned off its principal axes is refused, and the advice in
//       the refusal puts the same metal back in the same place
//   (E) dimensions that describe no section are refused
//   (F) decks: parsing, writing back, typos
//
// Demonstrated failing 2026-12-25; the changes are listed in docs/validation.md.

#include <cmath>
#include <string>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/section_shape.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

SectionShape rectTube(double h, double b, double t, double r = 0.0, double rIn = 0.0) {
  SectionShape s;
  s.kind = "rect_tube";
  s.h = h; s.b = b; s.t = t; s.r = r; s.rIn = rIn;
  return resolveShape(s);
}

SectionShape thin(std::vector<std::array<double, 2>> pts, double t, bool closed) {
  SectionShape s;
  s.kind = "thin_wall";
  s.points = std::move(pts); s.t = t; s.closed = closed;
  return resolveShape(s);
}

template <class F>
std::string refusal(F f) {
  try { f(); } catch (const std::exception& e) { return e.what(); }
  return "";
}

void refused(const SectionShape& s, const std::string& what) {
  check_true(!refusal([&] { resolveShape(s); }).empty(), "refused: " + what);
}

ModelDoc parse(const std::string& section) {
  return parseModel("units: {force: N, length: mm, stress: MPa}\n"
                    "materials:\n  - {id: m, E_MPa: 1000, poisson: 0.3}\n"
                    "sections:\n  - " + section + "\n"
                    "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 1, y: 0, z: 0}\n"
                    "members:\n  - {id: k, from: a, to: b, section: s, material: m}\n");
}

}  // namespace

int main() {
  // ---- (A) EN 10210-2:2006 Table B.3 (r = 1.5 t, r_in = t): A cm2, Iyy, Izz
  // cm4, It cm4, Ct cm3, each to half a unit in the last digit printed. The
  // table's yy axis is the strong one, which is local z here.
  struct Row { double h, b, t, A, hA, I1, h1, I2, h2, J, hJ, C, hC; };
  const Row rows[] = {{50, 30, 2.6, 3.82, .005, 12.2, .05, 5.38, .005, 12.1, .05, 5.90, .005},
                      {50, 30, 3.2, 4.60, .005, 14.2, .05, 6.20, .005, 14.2, .05, 6.80, .005},
                      {60, 40, 4.0, 7.19, .005, 32.8, .05, 17.0, .05, 36.7, .05, 13.7, .05},
                      {200, 100, 10, 54.9, .05, 2664, .5, 869, .5, 2156, .5, 295, .5}};
  for (const Row& w : rows) {
    const SectionShape s = rectTube(w.h, w.b, w.t, 1.5 * w.t, w.t);
    const std::string n = "RHS " + std::to_string(w.h) + " x " + std::to_string(w.t);
    check_near(s.A / 1e2, w.A, w.hA, n + " A");
    check_near(s.Iz / 1e4, w.I1, w.h1, n + " strong I");
    check_near(s.Iy / 1e4, w.I2, w.h2, n + " weak I");
    check_near(s.J / 1e4, w.J, w.hJ, n + " J");
    check_near(1.0 / s.shearPerTorque / 1e3, w.C, w.hC, n + " torsion modulus");
  }

  // ---- (B) J = k2 w t^3, tau = T / (k1 w t^2)
  const double k[][3] = {{1, .208, .141}, {1.5, .231, .196}, {2, .246, .229}, {3, .267, .263}, {10, .312, .312}};
  for (const auto& c : k)
    for (const bool upright : {true, false}) {
      SectionShape s;
      s.kind = "rect_bar";
      s.h = upright ? 7.0 * c[0] : 7.0;
      s.b = upright ? 7.0 : 7.0 * c[0];
      s = resolveShape(s);
      const double wt2 = c[0] * 7.0 * 49.0;
      check_near(1.0 / s.shearPerTorque / wt2, c[1], 6e-4, "bar k1 at " + std::to_string(c[0]));
      check_near(s.J / (wt2 * 7.0), c[2], 6e-4, "bar k2 at " + std::to_string(c[0]));
      check_rel(upright ? s.Iz : s.Iy, 7.0 * std::pow(7.0 * c[0], 3) / 12.0, 1e-12, "bar strong axis");
    }

  // ---- (C) thin_wall
  const SectionShape box = thin({{0, 0}, {56, 0}, {56, 36}, {0, 36}}, 4, true), rt = rectTube(60, 40, 4);
  check_rel(box.A, rt.A, 1e-12, "mitred box area is exact");
  check_rel(box.J, rt.J, 1e-12, "box J");
  check_rel(box.Iz, rt.Iz, 0.01, "box Iz");
  check_rel(box.Iy, rt.Iy, 0.01, "box Iy");
  check_rel(box.support(1, 0), 30, 1e-12, "box reaches its outer face");
  check_rel(box.support(1, 1), 50, 1e-12, "box reaches its outer corner");
  // A 720-sided ring. Rectangles leave out the wedges between them, so I and J
  // are short by order (t/D)^2 = 4e-4.
  std::vector<std::array<double, 2>> ring;
  for (int i = 0; i < 720; ++i)
    ring.push_back({5.0 + 49 * std::cos(i * units::pi / 360), -3.0 + 49 * std::sin(i * units::pi / 360)});
  const SectionShape poly = thin(ring, 2, true);
  SectionShape tube;
  tube.kind = "round_tube"; tube.D = 100; tube.t = 2;
  tube = resolveShape(tube);
  check_rel(poly.A, tube.A, 1e-4, "ring A");
  check_rel(poly.Iy, tube.Iy, 4e-4, "ring I");
  check_rel(poly.J, tube.J, 2e-3, "ring J");
  check_rel(poly.support(0.6, 0.8), 50, 1e-4, "ring outer radius");
  check_rel(poly.shearPerTorque, tube.shearPerTorque, 0.02, "ring shear");
  // A channel, web along y at z = 0, flanges to z = 40. By hand, centreline:
  // A = t(80 + 2*40); centroid z = 2*40*20/160 = 10.
  const SectionShape ch = thin({{0, 40}, {0, 0}, {80, 0}, {80, 40}}, 2, false);
  check_rel(ch.A, 320, 1e-12, "channel A");
  check_rel(ch.Iz, 2.0 * (80 * 80 * 80 / 12.0) + 2 * (80 * 1600.0 + 40 * 8 / 12.0), 1e-12, "channel Iz");
  check_rel(ch.Iy, 160 * 100 + 80 * 8 / 12.0 + 2 * (80 * 100 + 2 * 64000 / 12.0), 1e-12, "channel Iy");
  check_rel(ch.J, 160 * 8 / 3.0, 1e-12, "channel J");
  check_rel(ch.support(0, 1), 30, 1e-12, "channel flange tips");
  check_rel(ch.support(0, -1), 11, 1e-12, "channel back of web");

  // ---- (D) an angle, unequal legs, as a deck would first give it
  const std::vector<std::array<double, 2>> L = {{0, 0}, {50, 0}, {50, 30}};
  const std::string why = refusal([&] { thin(L, 2, false); });
  const std::size_t a1 = why.find("points by "), a2 = why.find("roll_deg ");
  check_true(a1 != std::string::npos && a2 != std::string::npos, "angle refused with advice");
  if (a1 != std::string::npos && a2 != std::string::npos) {
    const double turn = std::stod(why.substr(a1 + 10)) * units::pi / 180;
    double roll = std::stod(why.substr(a2 + 9)) * units::pi / 180;
    std::vector<std::array<double, 2>> T;
    for (const auto& p : L)
      T.push_back({p[0] * std::cos(turn) - p[1] * std::sin(turn), p[0] * std::sin(turn) + p[1] * std::cos(turn)});
    check_true(refusal([&] { thin(T, 2, false); }).empty(), "accepted once turned as advised");
    const Vec3 o = {0, 0, 0}, x = {1, 0.3, 0.2};
    const Mat3 R0 = directionCosines(o, x), R1 = directionCosines(o, x, nullptr, &roll);
    for (std::size_t i = 0; i < L.size(); ++i)
      for (int c = 0; c < 3; ++c)
        check_near(T[i][0] * R1[1][c] + T[i][1] * R1[2][c], L[i][0] * R0[1][c] + L[i][1] * R0[2][c], 1e-4,
                   "advised roll puts the metal back");
  }

  // ---- (E)
  SectionShape s;
  s.kind = "round_tube"; s.D = 20; s.t = 10; refused(s, "tube wall reaches the centre");
  s.t = -1; refused(s, "negative wall");
  s = SectionShape(); s.kind = "rect_tube"; s.h = 40; s.b = 20; s.t = 2; s.r = 11; refused(s, "corner radius too big");
  s.r = 0; s.rIn = 9; refused(s, "inner radius too big");
  s = SectionShape(); s.kind = "blob"; refused(s, "unknown shape");
  check_true(!refusal([&] { thin({{0, 0}, {10, 10}, {10, 0}, {0, 10}}, 1, true); }).empty(), "crossed walls");
  check_true(!refusal([&] { thin({{0, 0}, {0, 0}}, 1, false); }).empty(), "repeated point");
  check_true(!refusal([&] { thin({{0, 0}, {10, 0}, {10, 1}, {0, 1}}, 4, true); }).empty(), "cell filled by its walls");

  // ---- (F)
  const ModelDoc d = parse("{id: s, shape: rect_tube, h_mm: 60, b_mm: 40, t_mm: 4, r_mm: 6, r_in_mm: 4, Asy_mm2: 300}");
  const Section& sec = d.model.sections[0];
  check_rel(sec.Iz, rectTube(60, 40, 4, 6, 4).Iz, 1e-15, "deck shape reaches the solver");
  check_true(sec.Asy.has_value() && *sec.Asy == 300, "shear area may sit beside a shape");
  for (const char* t : {"{id: s, shape: rect_tube, h_mm: 60, b_mm: 40, t_mm: 4, r_mm: 6, r_in_mm: 4}",
                        "{id: s, shape: round_tube, D_mm: 25.4, t_mm: 2}", "{id: s, shape: round_bar, D_mm: 12}",
                        "{id: s, shape: rect_bar, h_mm: 5, b_mm: 9}",
                        "{id: s, shape: thin_wall, t_mm: 2, points_mm: [[0, 40], [0, 0], [80, 0], [80, 40]]}",
                        "{id: s, shape: thin_wall, t_mm: 2, closed: true, points_mm: [[0, 0], [50, 0], [50, 50], [0, 50]]}"}) {
    const ModelDoc x = parse(t);
    const std::string out = serializeModel(x);
    const ModelDoc y = parseModel(out);
    check_true(out.find("shape: ") != std::string::npos, "shape written back");
    check_true(x.model.sections[0].J == y.model.sections[0].J && x.model.sections[0].Iy == y.model.sections[0].Iy,
               std::string("round trip ") + t);
  }
  ModelDoc edited = d;
  edited.model.sections[0].Iy *= 2;
  check_true(shapeOf(edited, edited.model.sections[0]) == nullptr, "an edited section loses its shape");
  check_rel(parseModel(serializeModel(edited)).model.sections[0].Iy, 2 * sec.Iy, 1e-9, "and is written as numbers");
  check_true(!refusal([&] { parse("{id: s, shape: round_tube, D_mm: 20, t_mm: 1, r_mm: 2}"); }).empty(), "stray key");
  check_true(!refusal([&] { parse("{id: s, shape: round_tube, D_mm: 20, t_mm: 1, A_mm2: 2}"); }).empty(), "shape and numbers");
  check_true(!refusal([&] { parse("{id: s, shape: round_tube, D_mm: 20}"); }).empty(), "missing wall");
  return finish("test_section_shape");
}
