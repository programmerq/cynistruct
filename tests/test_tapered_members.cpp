// test_tapered_members — tapered members (tapered.hpp, Member::sectionEnd).
//
// Three independent witnesses:
//   (A) a "taper" between two identical sections is the prismatic element:
//       stiffness with and without shear deformation, partial trapezoidal span
//       loads in both planes and along the axis, and initial strains, against
//       beam_element.hpp, span_load.hpp and member_strain.hpp;
//   (B) closed-form tapered cantilevers solved through YAML: tip deflection
//       under a tip force for Iz linear, parabolic and cubic (integrals of
//       (L-x)^2 / I(x), worked by hand below), axial stretch for A linear
//       (PL ln(A1/A0) / E(A1-A0)), and twist for J linear;
//   (C) a fixed-fixed tapered member under a partial span load and an initial
//       curvature, against the same member cut into 400 prismatic pieces with
//       their mid-length sections (converges at O(h^2); 1e-4 asked);
//   (D) self-weight on a tapered member is a trapezoidal load whose total is
//       rho g L (A0 + A1) / 2;
//   (E) YAML: section_end and taper_iy/taper_iz round-trip; refusals for an
//       unknown section_end, a taper_* without section_end, and an unknown
//       variation name.
//
// DEMONSTRATED FAILING (2026-10-18): with My(x) = My + Vz (L - x) (the x-z
// coupling sign flipped), 13 failures: every (A) row and (C); with Iy and Iz
// always varied linearly whatever the variation named, 3: the parabolic and
// cubic (B) rows and (C); with the span load's moment resultant about i
// dropped, 6: the four (A) span-load rows, (C) and (D)'s root moment; with
// the strain's free tip deflection given the wrong sign, 3: the two (A)
// strain rows and (C); with the self-weight w2 left off a tapered member, the
// 2 (D) load rows.
//
// @design 2026-10-18 — tapered members (docs/TODO.md §2).

#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "loadpath/mass_model.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/tapered.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

double relDiffM(const Matrix& a, const Matrix& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t r = 0; r < a.rows(); ++r)
    for (std::size_t c = 0; c < a.cols(); ++c) {
      num = std::max(num, std::fabs(a(r, c) - b(r, c)));
      den = std::max(den, std::fabs(b(r, c)));
    }
  return num / den;
}
double relDiffV(const Vector& a, const Vector& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    num = std::max(num, std::fabs(a[i] - b[i]));
    den = std::max(den, std::fabs(b[i]));
  }
  return den > 0.0 ? num / den : num;
}

// One-member YAML deck along X, fixed at A, tip load at B.
std::string cantilever(const std::string& secA, const std::string& secB,
                       const std::string& taper, const std::string& load) {
  return "materials:\n"
         "  - {id: st, E_MPa: 200000, poisson: 0.3}\n"
         "sections:\n"
         "  - " + secA + "\n"
         "  - " + secB + "\n"
         "nodes:\n"
         "  - {id: A, x: 0, y: 0, z: 0}\n"
         "  - {id: B, x: 2500, y: 0, z: 0}\n"
         "members:\n"
         "  - {id: m, from: A, to: B, section: s0, material: st, section_end: s1" + taper + "}\n"
         "supports:\n"
         "  - {node: A, fix: [true, true, true, true, true, true]}\n"
         "loads:\n"
         "  - {node: B" + load + "}\n";
}

template <typename F>
bool throwsWith(F f, const std::string& needle) {
  try {
    f();
  } catch (const std::runtime_error& e) {
    return std::string(e.what()).find(needle) != std::string::npos;
  }
  return false;
}

}  // namespace

int main() {
  // ---- (A) identical end sections == the prismatic element ------------------
  for (bool shear : {false, true}) {
    const std::string tag = shear ? " [Timoshenko]" : " [Euler-Bernoulli]";
    ElementProps p{70000.0, 26000.0, 1800.0, 900.0, 2.4e6, 1.1e6, 1.6e6,
                   shear ? 600.0 : 0.0, shear ? 450.0 : 0.0};
    for (int ny = 1; ny <= 3; ++ny) {
      const TaperedProps tp{p, p, ny, 4 - ny};
      check_near(relDiffM(taperedLocalStiffness(tp), localStiffness(p)), 0.0, 1e-12,
                 "(A) stiffness == prismatic, n = " + std::to_string(ny) + tag);
    }
    const TaperedProps tp{p, p, 2, 3};
    const std::array<double, 3> q1{0.7, -1.3, 2.1}, q2{-0.4, 0.9, 0.3};
    check_near(relDiffV(taperedSpanLoadLocal(tp, 250.0, 1400.0, q1, q2),
                        linearSpanLoadLocal(p, 250.0, 1400.0, q1, q2)),
               0.0, 1e-12, "(A) partial trapezoidal span load == prismatic" + tag);
    check_near(relDiffV(taperedSpanLoadLocal(tp, 0.0, p.L, q1, q1),
                        linearSpanLoadLocal(p, 0.0, p.L, q1, q1)),
               0.0, 1e-12, "(A) full uniform span load == prismatic" + tag);
    check_near(relDiffV(taperedStrainLocal(tp, 3.0e-4, -2.0e-6, 5.0e-6),
                        initialStrainLocal(p, 3.0e-4, -2.0e-6, 5.0e-6)),
               0.0, 1e-12, "(A) initial strain == prismatic" + tag);
  }

  // ---- (B) closed-form tapered cantilevers ---------------------------------
  {
    const double E = 200000.0, G = E / 2.6, L = 2500.0, P = 1000.0;
    const double I0 = 8.0e6, I1 = 1.5e6;  // Iz at A and B
    const double A0 = 3000.0, A1 = 1200.0, J0 = 4.0e6, J1 = 1.0e6;
    char s0[160], s1[160];
    std::snprintf(s0, sizeof s0, "{id: s0, A_mm2: %.17g, Iy_mm4: 5e6, Iz_mm4: %.17g, J_mm4: %.17g}",
                  A0, I0, J0);
    std::snprintf(s1, sizeof s1, "{id: s1, A_mm2: %.17g, Iy_mm4: 5e6, Iz_mm4: %.17g, J_mm4: %.17g}",
                  A1, I1, J1);
    // On a member along X the default triad puts local y along global +Z, so
    // a global Fz = P bends about local z: w = P/E int (L-x)^2 / Iz(x) dx.
    // With s(x) = Iz^(1/n) linear, c = (s1 - s0)/L, (L - x) = (s1 - s)/c and
    // dx = ds/c, so w = P/(E c^3) int_{s0}^{s1} (s1 - s)^2 / s^n ds:
    //   n = 1: s1^2 ln(s1/s0) - 2 s1 (s1 - s0) + (s1^2 - s0^2)/2
    //   n = 2: s1^2 (1/s0 - 1/s1) - 2 s1 ln(s1/s0) + (s1 - s0)
    //   n = 3: s1^2 (1/s0^2 - 1/s1^2)/2 - 2 s1 (1/s0 - 1/s1) + ln(s1/s0)
    for (int n = 1; n <= 3; ++n) {
      const double a = std::pow(I0, 1.0 / n), b = std::pow(I1, 1.0 / n), c = (b - a) / L;
      double integral = 0.0;
      if (n == 1) integral = b * b * std::log(b / a) - 2.0 * b * (b - a) + 0.5 * (b * b - a * a);
      if (n == 2) integral = b * b * (1.0 / a - 1.0 / b) - 2.0 * b * std::log(b / a) + (b - a);
      if (n == 3)
        integral = 0.5 * b * b * (1.0 / (a * a) - 1.0 / (b * b)) - 2.0 * b * (1.0 / a - 1.0 / b) +
                   std::log(b / a);
      const double w = P / (E * c * c * c) * integral;
      static const char* const name[4] = {"", "linear", "parabolic", "cubic"};
      const ModelDoc d =
          parseModel(cantilever(s0, s1, std::string(", taper_iz: ") + name[n], ", Fz: 1000"));
      const Result r = solve(d.model);
      check_rel(r.displacements[8], w, 1e-10,
                std::string("(B) tip w, Iz ") + name[n] + " = closed form");
    }
    {
      const Result r = solve(parseModel(cantilever(s0, s1, "", ", Fx: 1000")).model);
      check_rel(r.displacements[6], P * L * std::log(A1 / A0) / (E * (A1 - A0)), 1e-10,
                "(B) tip stretch, A linear = PL ln(A1/A0) / E(A1-A0)");
    }
    {
      const Result r = solve(parseModel(cantilever(s0, s1, "", ", Mx: 1.0e6")).model);
      check_rel(r.displacements[9], 1.0e6 * L * std::log(J1 / J0) / (G * (J1 - J0)), 1e-10,
                "(B) tip twist, J linear = TL ln(J1/J0) / G(J1-J0)");
    }
  }

  // ---- (C) fixed-fixed tapered member vs 400 prismatic pieces ---------------
  {
    const int pieces = 400;
    const double L = 3000.0;
    Section sa{0, 2500.0, 6.0e6, 2.5e6, 3.0e6, std::nullopt, std::nullopt};
    Section sb{1, 1400.0, 1.2e6, 0.9e6, 0.8e6, std::nullopt, std::nullopt};
    Material mat; mat.id = 0; mat.E = 200000.0; mat.nu = 0.3;
    auto sectionAt = [&](double t, int nIy, int nIz) {
      auto lin = [&](double a, double b) { return a + (b - a) * t; };
      auto pw = [&](double a, double b, int n) {
        return std::pow(lin(std::pow(a, 1.0 / n), std::pow(b, 1.0 / n)), n);
      };
      return Section{0, lin(sa.A, sb.A), pw(sa.Iy, sb.Iy, nIy), pw(sa.Iz, sb.Iz, nIz),
                     lin(sa.J, sb.J), std::nullopt, std::nullopt};
    };
    // Both ends fixed, plus an unloaded stub to a free node so the model has
    // free DOFs; the fixed-fixed member's end reactions are the check.
    auto build = [&](bool sliced) {
      Model m;
      m.materials = {mat};
      const int nseg = sliced ? pieces : 1;
      for (int k = 0; k <= nseg; ++k)
        m.nodes.push_back(Node{k, L * k / nseg, 0.0, 0.0});
      for (int k = 0; k < nseg; ++k) {
        Member mem;
        mem.id = k;
        mem.fromNode = k;
        mem.toNode = k + 1;
        mem.material = 0;
        if (sliced) {
          m.sections.push_back(sectionAt((k + 0.5) / nseg, 3, 2));
          m.sections.back().id = k;
          mem.section = k;
        } else {
          m.sections = {sa, sb};
          mem.section = 0;
          mem.sectionEnd = 1;
          mem.iyVariation = 3;
          mem.izVariation = 2;
        }
        m.members.push_back(mem);
        // Partial span load on [600, 2100] mm, in both planes.
        const double x0 = L * k / nseg, x1 = L * (k + 1) / nseg;
        const double lo = std::max(x0, 600.0), hi = std::min(x1, 2100.0);
        if (hi > lo) {
          MemberLoad ml;
          ml.member = k;
          ml.wy = -2.0;
          ml.wz = 1.2;
          ml.a = lo - x0;
          ml.b = hi - x0;
          m.memberLoads.push_back(ml);
        }
        MemberStrain ms;
        ms.member = k;
        ms.kappaZ = 3.0e-6;
        m.memberStrains.push_back(ms);
      }
      m.nodes.push_back(Node{nseg + 1, 0.0, 300.0, 0.0});  // unloaded free stub
      Member stub;
      stub.id = nseg;
      stub.fromNode = 0;
      stub.toNode = nseg + 1;
      stub.material = 0;
      stub.section = 0;
      m.members.push_back(stub);
      BoundaryCondition a, b;
      a.node = 0;
      b.node = nseg;
      a.fixed = b.fixed = {true, true, true, true, true, true};
      m.bcs = {a, b};
      return m;
    };
    const Result rt = solve(build(false));
    const Result rs = solve(build(true));
    // Reactions at both ends: 12 numbers that carry the fixed-end forces.
    Vector at(12), as(12);
    for (int d = 0; d < 6; ++d) {
      at[d] = rt.reactions[d];
      at[6 + d] = rt.reactions[6 + d];
      as[d] = rs.reactions[d];
      as[6 + d] = rs.reactions[6 * pieces + d];
    }
    check_near(relDiffV(at, as), 0.0, 1e-4,
               "(C) fixed-fixed end reactions == 400 prismatic pieces");
  }

  // ---- (D) self-weight on a tapered member -----------------------------------
  {
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, 2000, 0, 0}};
    m.sections = {Section{0, 3000.0, 4e6, 4e6, 6e6, std::nullopt, std::nullopt},
                  Section{1, 1000.0, 1e6, 1e6, 2e6, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 70000.0; mat.nu = 0.33; mat.density = 2.7e-9;
    m.materials = {mat};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0;
    mem.material = 0; mem.sectionEnd = 1;
    m.members = {mem};
    BoundaryCondition fix; fix.node = 0; fix.fixed = {true, true, true, true, true, true};
    m.bcs = {fix};
    const double g = 9810.0;
    m.memberLoads = selfWeightMemberLoads(m, {0.0, 0.0, -g});
    const Result r = solve(m);
    check_rel(r.reactions[2], 2.7e-9 * g * 2000.0 * 0.5 * (3000.0 + 1000.0), 1e-12,
              "(D) self-weight total = rho g L (A0 + A1)/2");
    // Moment about the root: the centroid of a trapezoid, L (A0 + 2 A1) / 3 (A0 + A1).
    const double W = 2.7e-9 * g * 2000.0 * 2000.0;
    check_rel(r.reactions[4], -W * (3000.0 + 2.0 * 1000.0) / 6.0, 1e-12,
              "(D) self-weight root moment from the trapezoid's centroid");
    check_rel(memberSelfMassTonne(m, mem), 2.7e-9 * 2000.0 * 2000.0, 1e-15,
              "(D) self mass uses the mean area");
  }

  // ---- (E) YAML round trip and refusals -------------------------------------
  {
    const std::string s0 = "{id: s0, A_mm2: 3000, Iy_mm4: 8e6, Iz_mm4: 5e6, J_mm4: 4e6}";
    const std::string s1 = "{id: s1, A_mm2: 1200, Iy_mm4: 1.5e6, Iz_mm4: 5e6, J_mm4: 1e6}";
    const ModelDoc d =
        parseModel(cantilever(s0, s1, ", taper_iy: cubic, taper_iz: parabolic", ", Fz: 10"));
    const ModelDoc back = parseModel(serializeModel(d));
    const Member& mb = back.model.members[0];
    check_true(mb.sectionEnd.has_value() && *mb.sectionEnd == 1 && mb.iyVariation == 3 &&
                   mb.izVariation == 2,
               "(E) section_end and taper_iy/taper_iz round-trip");
    check_true(throwsWith([&] { parseModel(cantilever(s0, s1, "", "").replace(
                                    cantilever(s0, s1, "", "").find("section_end: s1"), 15,
                                    "section_end: s9")); },
                          "unknown section_end"),
               "(E) an unknown section_end is refused");
    std::string noEnd = cantilever(s0, s1, ", taper_iy: cubic", "");
    noEnd.replace(noEnd.find(", section_end: s1"), 17, "");
    check_true(throwsWith([&] { parseModel(noEnd); }, "but no section_end"),
               "(E) taper_iy without section_end is refused");
    check_true(throwsWith([&] { parseModel(cantilever(s0, s1, ", taper_iz: quartic", "")); },
                          "use linear, parabolic or cubic"),
               "(E) an unknown variation is refused");
  }

  return finish("test_tapered_members");
}
