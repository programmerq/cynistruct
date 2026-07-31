// test_joint_springs — the joint-spring verification hooks of
//   docs/joint_springs.md §4.
// Every case drives the REAL condensed element through the REAL solver (no
// reimplementation) and asserts an exact closed form:
//   (a) rigid limit reproduces the base element, byte-identical (and 1e12 -> 1e-9);
//   (b) cantilever with a finite root rotational spring kr;
//   (c) axial bar with an end axial series spring ka;
//   (d) propped cantilever, semi-rigid fixed end — fixity factor changes reactions.
// Plus the §4 invariant guards: condensed symmetry, rigid-body-mode preservation,
// monotonic softening, and block-uncoupling.
//
// @design 2026-07-29 — three cases added for the capabilities §1.7
// excluded, each against a closed form that exists outside this solver:
//   (e) SHEAR-TRANSLATION spring: cantilever tip = PL^3/3EI + P/ks.
//   (f) ROTATIONAL SPRING ON A SHEAR-FLEXIBLE MEMBER, which the solver used to
//       refuse: tip = PL^3/3EI + PL/GAs + PL^2/kr, rotation = PL^2/2EI + PL/kr.
//   (g) MONFORTON-WU ORACLE. The end-fixity-factor closed form (Monforton & Wu,
//       "Matrix analysis of semi-rigidly connected frames", ASCE J. Struct. Div.
//       89(6), 1963) is written out here in full and swept against the
//       production condensation over the whole r1,r2 range. It used to BE the
//       production path; keeping it as the oracle is what stops the new,
//       more general code from drifting away from a published result.

#include <array>
#include <cmath>

#include "loadpath/beam_element.hpp"
#include "loadpath/joint.hpp"
#include "loadpath/joint_condensation.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

// A single-member +X cantilever with identity local frame (refVector +Y), node0
// fully fixed, one nodal load on node1, and an OPTIONAL member joint.
Model cantilever(double L, double A, double Iy, double Iz, double J, double E,
                 double nu, const NodalLoad& load,
                 std::optional<MemberJoint> joint = std::nullopt) {
  Model m;
  m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
  m.sections = {Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt}};
  Material mat; mat.id = 0; mat.E = E; mat.nu = nu;
  m.materials = {mat};
  Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1;
  mem.section = 0; mem.material = 0;
  mem.refVector = std::array<double, 3>{0.0, 1.0, 0.0};  // identity R
  mem.joint = joint;
  m.members = {mem};
  BoundaryCondition bc; bc.node = 0;
  bc.fixed = {true, true, true, true, true, true};
  m.bcs = {bc};
  m.loads = {load};
  return m;
}

}  // namespace

int main() {
  const double L = 2000.0, A = 1000.0, Iy = 500.0, Iz = 3000.0, J = 800.0;
  const double E = 70000.0, nu = 0.33;
  const double G = E / (2.0 * (1.0 + nu));
  const double P = 1000.0, T = 1.0e6;

  // ======================================================================
  // (a) RIGID LIMIT reproduces the base element, byte-identical.
  // ======================================================================
  {
    // --- Bending: tip load along y. No joint vs explicit all-rigid joint. ---
    NodalLoad ld; ld.node = 1; ld.Fy = P;
    Result base = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));                 // no joint
    Result rigid = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, rigidJoint()));  // all-rigid
    double maxdiff = 0.0;
    for (std::size_t i = 0; i < base.displacements.size(); ++i)
      maxdiff = std::max(maxdiff,
                         std::fabs(base.displacements[i] - rigid.displacements[i]));
    check_true(maxdiff == 0.0, "(a) all-rigid joint is BYTE-IDENTICAL to no joint");

    // Base closed form still exact through the (rigid) joint path.
    check_rel(rigid.displacements[7], P * L * L * L / (3.0 * E * Iz), 1e-12,
              "(a) rigid: u_y = PL^3/3EIz");

    // --- Huge FINITE rates converge to the base as k->inf (spec §1.3: finite S
    //     softens monotonically). The residual is O(k_member/k_spring): at 1e12
    //     the dominant bending term 3EI/(L·kr) ~ 3e-7, so 1e12 matches to ~1e-6;
    //     1e15 tightens to ~1e-9. (The EXACT reproduction is the byte-identical
    //     rigid path asserted above — never emulated with a big number.) ---
    const double dBase = P * L * L * L / (3.0 * E * Iz);
    EndSprings h12; h12.ka = 1e12; h12.krx = 1e12; h12.kry = 1e12; h12.krz = 1e12;
    MemberJoint j12; j12.end1 = h12; j12.end2 = h12;
    check_rel(solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, j12)).displacements[7],
              dBase, 1e-6, "(a) 1e12 finite: u_y -> base to 1e-6");
    EndSprings h15; h15.ka = 1e15; h15.krx = 1e15; h15.kry = 1e15; h15.krz = 1e15;
    MemberJoint j15; j15.end1 = h15; j15.end2 = h15;
    check_rel(solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, j15)).displacements[7],
              dBase, 1e-9, "(a) 1e15 finite: u_y -> base to 1e-9 (convergence)");

    // --- CONDITIONING at extreme rates. The residual of a very stiff spring is
    //     a PHYSICAL quantity, 3EI/(L*kr) relative, and it must still be
    //     resolved when it is 3e-13. A condensation that recovers the stiff
    //     answer by cancelling large numbers loses the residual in round-off and
    //     can return LESS deflection than rigid, which is physically impossible.
    //     Assert the law itself over three decades of rate, not just closeness. ---
    for (double k : {1e12, 1e15, 1e18}) {
      EndSprings hk; hk.ka = k; hk.krx = k; hk.kry = k; hk.krz = k;
      MemberJoint jk; jk.end1 = hk; jk.end2 = hk;
      const double u =
          solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, jk)).displacements[7];
      const double expected = 3.0 * E * Iz / (L * k);  // relative residual
      check_true(u > dBase, "(a) a finite spring deflects MORE than rigid at any rate");
      check_rel((u - dBase) / dBase, expected, 1e-3,
                "(a) stiff-spring residual follows 3EI/(L kr)");
    }

    // --- Torsion: end torque, all-rigid joint byte-identical + closed form. ---
    NodalLoad tq; tq.node = 1; tq.Mx = T;
    Result tbase = solve(cantilever(L, A, Iy, Iz, J, E, nu, tq));
    Result trigid = solve(cantilever(L, A, Iy, Iz, J, E, nu, tq, rigidJoint()));
    check_true(trigid.displacements[9] == tbase.displacements[9],
               "(a) torsion rigid joint byte-identical");
    check_rel(trigid.displacements[9], T * L / (G * J), 1e-12, "(a) rigid: twist = TL/GJ");
  }

  // ======================================================================
  // (b) Cantilever, finite ROOT rotational spring krz = kr (spec §4b):
  //     δ_tip = PL^3/3EI + PL^2/kr ,  θ_tip = PL^2/2EI + PL/kr .
  // ======================================================================
  {
    const double kr = 3.0 * E * Iz / L;  // -> 3EI/(L kr) = 1 -> r = 0.5
    EndSprings root; root.krz = kr;       // spring at end1 (the fixed root)
    MemberJoint j; j.end1 = root;         // end2 fully rigid (free tip)

    NodalLoad ld; ld.node = 1; ld.Fy = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, j));

    const double flex = P * L * L * L / (3.0 * E * Iz);
    const double dExtra = P * L * L / kr;
    check_rel(r.displacements[7], flex + dExtra, 1e-6, "(b) δ_tip = PL^3/3EI + PL^2/kr");
    check_rel(r.displacements[11], P * L * L / (2.0 * E * Iz) + P * L / kr, 1e-6,
              "(b) θ_tip = PL^2/2EI + PL/kr");
    // Monotonic softening (guard iii): finite spring deflects MORE than rigid.
    check_true(std::fabs(r.displacements[7]) > flex,
               "(b) softening: finite kr deflects more than rigid");
  }

  // ======================================================================
  // (c) Axial bar, end axial series spring ka (spec §4c):
  //     δ = P (L/EA + 1/ka).
  // ======================================================================
  {
    const double ka = 5.0e5;
    EndSprings e1; e1.ka = ka;
    MemberJoint j; j.end1 = e1;  // spring at node0 end; rest rigid

    NodalLoad ld; ld.node = 1; ld.Fx = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, j));
    check_rel(r.displacements[6], P * (L / (E * A) + 1.0 / ka), 1e-9,
              "(c) δ = P(L/EA + 1/ka)");
    // Recovered member axial force still equals the applied tension P.
    check_rel(r.memberForces[0].axialTension, P, 1e-9, "(c) N = P through the series spring");
  }

  // ======================================================================
  // (d) Propped cantilever (2 elements), central load P, end A semi-rigid
  //     rotational spring kr, end B roller (spec §4d fixity factor):
  //       r    = 1/(1 + 3EI/(L kr))
  //       M_A  = r · 3PL/16 ,  R_A = P(8+3r)/16 ,  R_B = P(8-3r)/16 .
  //     (Nodal-load analog of §4d's UDL case; same fixity-factor structure,
  //      reduces to the base propped-cantilever 3PL/16, 11P/16, 5P/16 at r=1.)
  // ======================================================================
  {
    const double Ls = 4000.0, half = Ls / 2.0;
    const double As = 1000.0, Izs = 1.0e6, Iys = 1.0e6, Js = 1.0e6;
    const double Pd = 1000.0;
    const double kr = 3.0 * E * Izs / Ls;                 // r = 0.5
    const double r = 1.0 / (1.0 + 3.0 * E * Izs / (Ls * kr));

    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, half, 0, 0}, {2, Ls, 0, 0}};
    m.sections = {Section{0, As, Iys, Izs, Js, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = E; mat.nu = nu;
    m.materials = {mat};
    auto mk = [](MemberId id, NodeId a, NodeId b, std::optional<MemberJoint> j) {
      Member mem; mem.id = id; mem.fromNode = a; mem.toNode = b;
      mem.section = 0; mem.material = 0;
      mem.refVector = std::array<double, 3>{0.0, 1.0, 0.0};  // identity R
      mem.joint = j;
      return mem;
    };
    EndSprings springA; springA.krz = kr;
    MemberJoint jA; jA.end1 = springA;  // rotational spring at end A (node0)
    m.members = {mk(0, 0, 1, jA), mk(1, 1, 2, std::nullopt)};

    auto planarFix = [](BoundaryCondition& bc) {
      bc.fixed[2] = true; bc.fixed[3] = true; bc.fixed[4] = true;  // u_z, θx, θy
    };
    BoundaryCondition a; a.node = 0; a.fixed = {true, true, true, true, true, true};
    BoundaryCondition c; c.node = 1; planarFix(c);
    BoundaryCondition b; b.node = 2; planarFix(b); b.fixed[1] = true;  // roller u_y
    m.bcs = {a, c, b};
    NodalLoad ld; ld.node = 1; ld.Fy = -Pd;
    m.loads = {ld};

    Result res = solve(m);
    const double RA = res.reactions[1];   // node0 Fy
    const double RB = res.reactions[13];  // node2 Fy
    const double MA = res.reactions[5];   // node0 Mz

    check_rel(std::fabs(MA), r * 3.0 * Pd * Ls / 16.0, 1e-6, "(d) |M_A| = r·3PL/16");
    check_rel(RA, Pd * (8.0 + 3.0 * r) / 16.0, 1e-6, "(d) R_A = P(8+3r)/16");
    check_rel(RB, Pd * (8.0 - 3.0 * r) / 16.0, 1e-6, "(d) R_B = P(8-3r)/16");
    check_rel(RA + RB, Pd, 1e-9, "(d) R_A + R_B = P");

    // Cross-check the r=1 (rigid) limit against the base propped-cantilever test.
    Model mr = m; mr.members[0].joint = std::nullopt;  // rigid A
    Result rr = solve(mr);
    check_rel(std::fabs(rr.reactions[5]), 3.0 * Pd * Ls / 16.0, 1e-6, "(d) rigid: M_A = 3PL/16");
    check_rel(rr.reactions[13], 5.0 * Pd / 16.0, 1e-6, "(d) rigid: R_B = 5P/16");
  }

  // ======================================================================
  // §4 invariant guards, at the matrix seam (condenseEndSprings directly).
  // ======================================================================
  {
    ElementProps p = makeProps(Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt},
                               [&] { Material mt; mt.id = 0; mt.E = E; mt.nu = nu; return mt; }(),
                               L);
    Matrix kbb = localStiffness(p);

    // A mixed finite joint exercising all four v1 blocks at both ends.
    EndSprings s; s.ka = 8.2e5; s.krx = 2.3e8; s.kry = 3.3e8; s.krz = 3.3e8;
    MemberJoint j; j.end1 = s; j.end2 = s;
    Matrix k = condenseEndSprings(kbb, p, j);

    // (i) symmetric to round-off.
    double asym = 0.0;
    for (std::size_t i = 0; i < 12; ++i)
      for (std::size_t jj = 0; jj < 12; ++jj)
        asym = std::max(asym, std::fabs(k(i, jj) - k(jj, i)));
    check_true(asym < 1e-6, "(i) condensed k_local symmetric");

    // (ii) rigid-body modes preserved: uniform translation & axial rotation -> 0.
    auto applied = [&](const std::array<double, 12>& d) {
      double m = 0.0;
      for (std::size_t i = 0; i < 12; ++i) {
        double s2 = 0.0;
        for (std::size_t jj = 0; jj < 12; ++jj) s2 += k(i, jj) * d[jj];
        m = std::max(m, std::fabs(s2));
      }
      return m;
    };
    check_true(applied({1,0,0,0,0,0, 1,0,0,0,0,0}) < 1e-3, "(ii) x-translation is a zero mode");
    check_true(applied({0,1,0,0,0,0, 0,1,0,0,0,0}) < 1e-3, "(ii) y-translation is a zero mode");
    check_true(applied({0,0,0,1,0,0, 0,0,0,1,0,0}) < 1e-3, "(ii) axial rotation is a zero mode");

    // (iv) the four sub-problems stay UNCOUPLED (no stray cross-block writes):
    // axial(0,6) must not couple to bending(1,5) or torsion(3).
    check_true(k(0, 1) == 0.0 && k(0, 5) == 0.0 && k(0, 3) == 0.0 &&
               k(1, 3) == 0.0 && k(2, 5) == 0.0,
               "(iv) axial/torsion/bending blocks stay uncoupled");

    // (v) BYTE-IDENTITY of the blocks the joint does not touch. The condensation
    //     runs over the whole 12x12, so "an unsprung block is unchanged" is a
    //     claim about floating point, not a structural guarantee — assert it.
    //     An axial-only spring must leave both bending blocks and torsion
    //     bit-for-bit as the base element left them.
    {
      MemberJoint ja;
      ja.end1.ka = 7.3e5;
      Matrix ka = condenseEndSprings(kbb, p, ja);
      bool identical = true;
      for (std::size_t a = 0; a < 12; ++a)
        for (std::size_t b = 0; b < 12; ++b) {
          const bool axialEntry = (a == 0 || a == 6) && (b == 0 || b == 6);
          if (!axialEntry && ka(a, b) != kbb(a, b)) identical = false;
        }
      check_true(identical,
                 "(v) an axial-only spring leaves every other block BYTE-identical");
      MemberJoint jb;
      jb.end2.krz = 4.1e8;
      Matrix kb = condenseEndSprings(kbb, p, jb);
      bool identical2 = true;
      for (std::size_t a = 0; a < 12; ++a)
        for (std::size_t b = 0; b < 12; ++b) {
          const bool xy = (a == 1 || a == 5 || a == 7 || a == 11) &&
                          (b == 1 || b == 5 || b == 7 || b == 11);
          if (!xy && kb(a, b) != kbb(a, b)) identical2 = false;
        }
      check_true(identical2,
                 "(v) an x-y rotational spring leaves axial/torsion/x-z BYTE-identical");
    }

    // A finite shear-translation spring keeps the same invariants (it used to be
    // refused outright). Symmetry and the rigid-body modes must survive it.
    EndSprings sh; sh.ksy = 1.0e5; sh.ksz = 2.0e5;
    MemberJoint jsh; jsh.end1 = sh; jsh.end2 = sh;
    Matrix ksh = condenseEndSprings(kbb, p, jsh);
    double asym2 = 0.0;
    for (std::size_t i = 0; i < 12; ++i)
      for (std::size_t jj = 0; jj < 12; ++jj)
        asym2 = std::max(asym2, std::fabs(ksh(i, jj) - ksh(jj, i)));
    check_true(asym2 < 1e-6, "(i) shear-sprung k_local symmetric");
    auto appliedSh = [&](const std::array<double, 12>& d) {
      double mm = 0.0;
      for (std::size_t i = 0; i < 12; ++i) {
        double s2 = 0.0;
        for (std::size_t jj = 0; jj < 12; ++jj) s2 += ksh(i, jj) * d[jj];
        mm = std::max(mm, std::fabs(s2));
      }
      return mm;
    };
    check_true(appliedSh({0,1,0,0,0,0, 0,1,0,0,0,0}) < 1e-3,
               "(ii) shear-sprung: y-translation is still a zero mode");
    check_true(appliedSh({0,0,1,0,0,0, 0,0,1,0,0,0}) < 1e-3,
               "(ii) shear-sprung: z-translation is still a zero mode");
  }

  // ======================================================================
  // (e) SHEAR-TRANSLATION spring at the root of a cantilever, tip load P:
  //       delta_tip = PL^3/3EI + P/ks ,  theta_tip = PL^2/2EI (unchanged).
  //     The cantilever is statically determinate, so the spring shifts the beam
  //     bodily by the shear it carries and changes nothing else — which is why
  //     the rotation is the sharper half of this check.
  // ======================================================================
  {
    const double ks = 4.0e4;
    EndSprings root; root.ksy = ks;
    MemberJoint j; j.end1 = root;
    NodalLoad ld; ld.node = 1; ld.Fy = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld, j));
    check_rel(r.displacements[7], P * L * L * L / (3.0 * E * Iz) + P / ks, 1e-10,
              "(e) delta_tip = PL^3/3EI + P/ks");
    check_rel(r.displacements[11], P * L * L / (2.0 * E * Iz), 1e-10,
              "(e) theta_tip unchanged by a shear spring");

    // The other plane, which uses the opposite trans-rot sign.
    EndSprings rootz; rootz.ksz = ks;
    MemberJoint jz; jz.end1 = rootz;
    NodalLoad ldz; ldz.node = 1; ldz.Fz = P;
    Result rz = solve(cantilever(L, A, Iy, Iz, J, E, nu, ldz, jz));
    check_rel(rz.displacements[8], P * L * L * L / (3.0 * E * Iy) + P / ks, 1e-10,
              "(e) x-z plane: delta_tip = PL^3/3EI + P/ks");
    check_rel(std::fabs(rz.displacements[10]), P * L * L / (2.0 * E * Iy), 1e-10,
              "(e) x-z plane: |theta_tip| unchanged by a shear spring");
  }

  // ======================================================================
  // (f) ROTATIONAL SPRING ON A SHEAR-FLEXIBLE MEMBER — the combination the
  //     solver refused until 2026-07-29, and the one a bonded aluminium frame
  //     needs. Cantilever, Timoshenko shear area As, root rotational spring kr,
  //     tip load P:
  //       delta_tip = PL^3/3EI + PL/(G As) + PL^2/kr
  //       theta_tip = PL^2/2EI + PL/kr
  //     Exact because the cantilever is determinate: the three flexibilities add.
  //     Then the same model with a shear spring on top, which is CSI 1-008's
  //     shape and could not be posed at all before.
  // ======================================================================
  {
    const double As = 0.4 * A;
    const double kr = 3.0 * E * Iz / L;
    const double ks = 4.0e4;

    auto build = [&](bool shearSpring) {
      Model m = cantilever(L, A, Iy, Iz, J, E, nu, NodalLoad{}, std::nullopt);
      m.sections[0].Asy = As;
      m.sections[0].Asz = As;
      EndSprings root; root.krz = kr;
      if (shearSpring) root.ksy = ks;
      MemberJoint j; j.end1 = root;
      m.members[0].joint = j;
      NodalLoad ld; ld.node = 1; ld.Fy = P;
      m.loads = {ld};
      return m;
    };

    const double dBend = P * L * L * L / (3.0 * E * Iz);
    const double dShear = P * L / (G * As);
    const double dSpring = P * L * L / kr;

    Result r = solve(build(false));
    check_rel(r.displacements[7], dBend + dShear + dSpring, 1e-10,
              "(f) semi-rigid + Timoshenko: PL^3/3EI + PL/GAs + PL^2/kr");
    check_rel(r.displacements[11], P * L * L / (2.0 * E * Iz) + P * L / kr, 1e-10,
              "(f) semi-rigid + Timoshenko: theta_tip = PL^2/2EI + PL/kr");

    Result r2 = solve(build(true));
    check_rel(r2.displacements[7], dBend + dShear + dSpring + P / ks, 1e-10,
              "(f) + shear spring: the four flexibilities add");
    check_rel(r2.displacements[11], P * L * L / (2.0 * E * Iz) + P * L / kr, 1e-10,
              "(f) + shear spring: theta_tip still PL^2/2EI + PL/kr");
  }

  // ======================================================================
  // (g) MONFORTON-WU ORACLE. The published end-fixity-factor closed form, swept
  //     against the production condensation everywhere the closed form is valid
  //     (Euler-Bernoulli, no translational spring).
  // ======================================================================
  {
    // --- the published closed form, written out ---------------------------
    auto seriesK = [](double kRod, const std::optional<double>& e1,
                      const std::optional<double>& e2) {
      double c = 1.0 / kRod;
      bool released = false;
      auto add = [&](const std::optional<double>& e) {
        if (!e.has_value()) return;
        if (*e <= 0.0) { released = true; return; }
        c += 1.0 / *e;
      };
      add(e1); add(e2);
      return released ? 0.0 : 1.0 / c;
    };
    auto fixity = [](const std::optional<double>& kr, double Em, double Im,
                     double Lm) {
      if (!kr.has_value()) return 1.0;
      if (*kr <= 0.0) return 0.0;
      return 1.0 / (1.0 + 3.0 * Em * Im / (Lm * *kr));
    };
    auto fillBending = [](Matrix& k, double EI, double Lm, double r1, double r2,
                          int iv1, int it1, int iv2, int it2, double sCoup) {
      const double L2 = Lm * Lm, L3 = L2 * Lm;
      const double D = 4.0 - r1 * r2;
      const double t = 12.0 * (r1 + r2 + r1 * r2) / D;
      const double a1 = 6.0 * r1 * (2.0 + r2) / D;
      const double a2 = 6.0 * r2 * (2.0 + r1) / D;
      const double c1 = 12.0 * r1 / D, c2 = 12.0 * r2 / D;
      const double co = 6.0 * r1 * r2 / D;
      const double Aq = t * EI / L3;
      const double B1 = sCoup * a1 * EI / L2, B2 = sCoup * a2 * EI / L2;
      const double C1 = c1 * EI / Lm, C2 = c2 * EI / Lm, CO = co * EI / Lm;
      k(iv1, iv1) = Aq;  k(iv1, iv2) = -Aq; k(iv2, iv1) = -Aq; k(iv2, iv2) = Aq;
      k(iv1, it1) = B1;  k(it1, iv1) = B1;
      k(iv1, it2) = B2;  k(it2, iv1) = B2;
      k(iv2, it1) = -B1; k(it1, iv2) = -B1;
      k(iv2, it2) = -B2; k(it2, iv2) = -B2;
      k(it1, it1) = C1;  k(it2, it2) = C2;
      k(it1, it2) = CO;  k(it2, it1) = CO;
    };
    auto oracle = [&](const Matrix& kbb, const ElementProps& pr,
                      const MemberJoint& jj) {
      Matrix k = kbb;
      if (jj.end1.ka || jj.end2.ka) {
        const double ke = seriesK(pr.E * pr.A / pr.L, jj.end1.ka, jj.end2.ka);
        k(0, 0) = ke;  k(0, 6) = -ke;  k(6, 0) = -ke;  k(6, 6) = ke;
      }
      if (jj.end1.krx || jj.end2.krx) {
        const double ke = seriesK(pr.G * pr.J / pr.L, jj.end1.krx, jj.end2.krx);
        k(3, 3) = ke;  k(3, 9) = -ke;  k(9, 3) = -ke;  k(9, 9) = ke;
      }
      if (jj.end1.krz || jj.end2.krz)
        fillBending(k, pr.E * pr.Iz, pr.L,
                    fixity(jj.end1.krz, pr.E, pr.Iz, pr.L),
                    fixity(jj.end2.krz, pr.E, pr.Iz, pr.L), 1, 5, 7, 11, +1.0);
      if (jj.end1.kry || jj.end2.kry)
        fillBending(k, pr.E * pr.Iy, pr.L,
                    fixity(jj.end1.kry, pr.E, pr.Iy, pr.L),
                    fixity(jj.end2.kry, pr.E, pr.Iy, pr.L), 2, 4, 8, 10, -1.0);
      return k;
    };

    ElementProps p = makeProps(Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt},
                               [&] { Material mt; mt.id = 0; mt.E = E; mt.nu = nu; return mt; }(),
                               L);
    Matrix kbb = localStiffness(p);

    // Turn a target end-fixity factor r into the rate that produces it.
    auto rateFor = [&](double r, double Im) {
      return 3.0 * E * Im / (L * (1.0 / r - 1.0));
    };
    const double rs[] = {0.05, 0.25, 0.5, 0.75, 0.95, 0.999};
    double worst = 0.0;
    int swept = 0;
    for (double r1 : rs)
      for (double r2 : rs) {
        MemberJoint j;
        j.end1.krz = rateFor(r1, Iz);
        j.end2.krz = rateFor(r2, Iz);
        j.end1.kry = rateFor(r2, Iy);
        j.end2.kry = rateFor(r1, Iy);
        j.end1.ka = 3.7e5;
        j.end2.krx = 9.1e7;
        Matrix got = condenseEndSprings(kbb, p, j);
        Matrix want = oracle(kbb, p, j);
        double scale = 0.0;
        for (std::size_t a = 0; a < 12; ++a)
          for (std::size_t b = 0; b < 12; ++b)
            scale = std::max(scale, std::fabs(want(a, b)));
        worst = std::max(worst, got.max_abs_diff(want) / scale);
        ++swept;
      }
    std::printf("  Monforton-Wu oracle: %d (r1,r2) combinations, worst entry"
                " differs by %.3e relative\n", swept, worst);
    check_true(worst < 1e-12, "(g) condensation matches the Monforton-Wu form");

    // Full releases too (r = 0), where the closed form has exact zeros.
    MemberJoint jr;
    jr.end1.krz = 0.0;
    jr.end2.kry = 0.0;
    Matrix got = condenseEndSprings(kbb, p, jr);
    Matrix want = oracle(kbb, p, jr);
    double scale = 0.0;
    for (std::size_t a = 0; a < 12; ++a)
      for (std::size_t b = 0; b < 12; ++b)
        scale = std::max(scale, std::fabs(want(a, b)));
    check_true(got.max_abs_diff(want) / scale < 1e-12,
               "(g) full releases match the Monforton-Wu form");
    check_true(got(5, 5) == 0.0 && got(5, 1) == 0.0,
               "(g) a released rotation is an EXACT zero row, not a small number");
  }

  return finish("test_joint_springs");
}
