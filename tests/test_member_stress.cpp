// test_member_stress — member_stress.hpp and what the reports print from it.
//
// Every case is a beam with a closed-form answer, solved by the real solver:
//   (A) biaxial bending, axial force and torsion together on a rectangular tube
//   (B) an uneven channel, both ways up, where a wrong sign picks the wrong fibre
//   (C) the peak inside the span, under uniform and partial triangular loads
//   (D) sections without a shape, and tapered members, report nothing
//   (E) the smaller end's area is used for a tapered member's axial stress
//
// Demonstrated failing 2026-12-25; the changes are listed in docs/validation.md.

#include <cmath>
#include <string>

#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

const std::string HEAD =
    "units: {force: N, length: mm, stress: MPa}\n"
    "materials:\n  - {id: m, E_MPa: 200000, poisson: 0.3, yield_MPa: 250}\n";

// A 1000 mm member along +X from `a`: local y is global Z, local z is -Y.
ModelDoc beam(const std::string& sections, const std::string& member, const std::string& rest) {
  return parseModel(HEAD + "sections:\n" + sections +
                    "nodes:\n  - {id: a, x: 0, y: 0, z: 0}\n  - {id: b, x: 1000, y: 0, z: 0}\n"
                    "members:\n  - {id: k, from: a, to: b, section: s, material: m" + member + "}\n" + rest);
}
MemberLoadPath path(const ModelDoc& d) { return memberLoadPaths(d, solve(d.model))[0]; }

const std::string FIX = "supports:\n  - {node: a, fix: [true, true, true, true, true, true]}\n";
const std::string PIN =
    "supports:\n  - {node: a, fix: [true, true, true, true, false, false]}\n"
    "  - {node: b, fix: [false, true, true, false, false, false]}\n";
const std::string CHANNEL =
    "  - {id: s, shape: thin_wall, t_mm: 2, points_mm: [[0, 40], [0, 0], [80, 0], [80, 40]]}\n";

}  // namespace

int main() {
  // ---- (A) tip Fx, Fy, Fz, Mx on a sharp-cornered 60 (up) x 40 x 4 tube
  {
    const std::string sec = "  - {id: s, shape: rect_tube, h_mm: 60, b_mm: 40, t_mm: 4}\n";
    const ModelDoc d = beam(sec, "", FIX + "loads:\n  - {node: b, Fx: 5000, Fy: 200, Fz: -400, Mx: 90000}\n");
    const MemberLoadPath p = path(d);
    const double A = 736, Iup = (40 * 216000.0 - 32 * 140608.0) / 12, Iside = (60 * 64000.0 - 52 * 32768.0) / 12;
    const double sigma = 5000 / A + 400e3 * 30 / Iup + 200e3 * 20 / Iside;
    const double Am = 56 * 36, per = 184, J = 4 * Am * Am * 4 / per + per * 64 / 3;
    const double tau = 90000 * (4 + 2 * Am / per) / J;
    check_true(p.stress.known, "shape gives a stress");
    check_rel(p.stress.normal, sigma, 1e-9, "axial + biaxial bending");
    check_rel(p.stress.torsion, tau, 1e-9, "torsion shear");
    check_rel(p.stress.vonMises, std::sqrt(sigma * sigma + 3 * tau * tau), 1e-9, "von Mises");
    check_rel(p.combinedUtilization(), p.stress.vonMises / 250, 1e-12, "share of yield");
    check_near(p.stress.x, 0, 1e-9, "at the root");
    check_rel(p.utilization, 5000 / A / 250, 1e-9, "axial utilization is unchanged");
    const std::string js = jsonReport(d, solve(d.model));
    const yaml::Node m = yaml::parse("doc: " + js).at("doc").at("members").seq()[0];
    check_rel(m.at("von_mises").asDouble(), p.stress.vonMises, 1e-9, "JSON von_mises");
    check_true(textReport(d, solve(d.model)).find("% of yield") != std::string::npos, "text report has the peak");
  }

  // ---- (B) channel bent sideways: 30 mm to the flange tips, 11 mm to the web
  for (const double Fy : {100.0, -100.0}) {
    const ModelDoc d = beam(CHANNEL, "", FIX + "loads:\n  - {node: b, Fx: 1600, Fy: " + std::to_string(Fy) + "}\n");
    const double I = 160 * 100 + 80 * 8 / 12.0 + 2 * (80 * 100 + 2 * 64000 / 12.0), axial = 1600 / 320.0;
    // Pushed towards +Y the -Y side is in tension, and that is local +z: the
    // flange tips.
    const double tips = axial + (Fy > 0 ? 1 : -1) * 100e3 * 30 / I;
    check_rel(path(d).stress.normal, tips, 1e-9, Fy > 0 ? "tips in tension" : "tips in compression");
    // The same channel opening upwards. Pushed down, its top is in tension:
    // the flange tips again.
    const ModelDoc up = beam("  - {id: s, shape: thin_wall, t_mm: 2, points_mm: [[40, 0], [0, 0], [0, 80], [40, 80]]}\n", "",
                             FIX + "loads:\n  - {node: b, Fx: 1600, Fz: " + std::to_string(-Fy) + "}\n");
    check_rel(path(up).stress.normal, tips, 1e-9, Fy > 0 ? "upright tips in tension" : "upright tips in compression");
  }

  // ---- (C) span loads
  const std::string tube = "  - {id: s, shape: round_tube, D_mm: 50, t_mm: 3}\n";
  const double W = units::pi / 64 * (std::pow(50, 4) - std::pow(44, 4)) / 25;
  {
    const MemberLoadPath p = path(beam(tube, "", PIN + "member_loads:\n  - {member: k, wz: -2}\n"));
    check_rel(std::fabs(p.stress.normal), 2 * 1e6 / 8 / W, 1e-9, "w L^2 / 8 at mid-span");
    check_near(p.stress.x, 500, 1e-9, "at mid-span");
  }
  {
    // Triangular, 0 at x = 200 to 3 N/mm at x = 800: total 900 N acting at 600.
    const ModelDoc d = beam(tube, "", PIN + "member_loads:\n  - {member: k, a: 200, b: 800, wz: 0, wz2: -3}\n");
    const double Ra = 900 * 0.4, s = std::sqrt(2 * Ra * 600 / 3);  // zero shear at 200 + s
    const double M = Ra * (200 + s) - 3 * s * s * s / 6 / 600;
    const MemberLoadPath p = path(d);
    check_rel(std::fabs(p.stress.normal), M / W, 1e-4, "peak under a partial triangle");
    check_near(p.stress.x, 200 + s, 5.0, "where shear is zero");
  }
  {
    // Cut at the far end, the resultants must be the solver's own end forces,
    // on a sloping, rolled member with global and local loads.
    ModelDoc d = beam(tube, ", roll_deg: 35", FIX +
        "member_loads:\n  - {member: k, wx: 1, wy: 2, wz: -3}\n"
        "  - {member: k, a: 100, b: 700, wx: 0.5, wy: 1, wz: 2, wx2: -1, wy2: 3, wz2: 0.2, frame: local}\n"
        "loads:\n  - {node: b, Fx: 300, Fy: -200, Fz: 150, My: 40000, Mz: -70000}\n");
    d.model.nodes[1].y = 400;
    d.model.nodes[1].z = -250;
    const Vector f = solve(d.model).memberForces[0].fLocal;
    const double L = std::sqrt(1e6 + 160000 + 62500), roll = *d.model.members[0].roll;
    const Mat3 R = directionCosines({0, 0, 0}, {1000, 400, -250}, nullptr, &roll);
    const auto end = sectionForces(f, d.model.memberLoads, 0, R, L, L);
    check_near(end[0], f[6], 1e-6, "N at the far end");
    check_near(end[1], f[10], 1e-3, "My at the far end");
    check_near(end[2], f[11], 1e-3, "Mz at the far end");
  }

  // ---- (D), (E)
  {
    const std::string two = "  - {id: s, shape: round_bar, D_mm: 40}\n  - {id: e, shape: round_bar, D_mm: 20}\n";
    const std::string pull = FIX + "loads:\n  - {node: b, Fx: 1000}\n";
    const MemberLoadPath p = path(beam(two, ", section_end: e", pull));
    check_true(!p.stress.known, "no combined stress for a tapered member");
    check_rel(p.axialStress, 1000 / (units::pi * 100), 1e-9, "tapered axial stress uses the small end");
    const ModelDoc bare = beam("  - {id: s, A_mm2: 100, Iy_mm4: 1000, Iz_mm4: 1000, J_mm4: 2000}\n", "", pull);
    check_true(!path(bare).stress.known, "no combined stress from bare numbers");
    const std::string js = jsonReport(bare, solve(bare.model));
    check_true(js.find("\"von_mises\":null") != std::string::npos, "JSON says null, not zero");
    check_true(textReport(bare, solve(bare.model)).find("not computed") != std::string::npos, "text says not computed");
  }
  return finish("test_member_stress");
}
