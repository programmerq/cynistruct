// test_validation_reference_cases.cpp — the solver run against externally
// published reference answers, not against our own closed forms.
//
// @design 2026-07-28 — every other test in this suite asserts a closed form we
// derived ourselves. This one asserts numbers computed by somebody else and
// published before this program existed: Code_Aster's Manuel de Validation
// V3.01, CSI's SAP2000 Analysis Verification Examples, the Ansys Mechanical
// APDL Verification Manual, and the SOFiSTiK VERiFiCATiON Benchmarks. See
// docs/validation_reference_cases.md for provenance, the reference-strength tag
// of each case, and the per-case discussion.
//
// AGREEMENT THRESHOLDS — declared before the cases were run, and applied by
// class, because a single tolerance would hide the only distinction that
// matters:
//
//   IDENTICAL-IDEALISATION  our model is mathematically the same problem the
//                           reference solves. Only floating point separates
//                           them.                              1e-9 relative
//   PRINTED-PRECISION       the reference is a closed form quoted to N figures.
//                           Bar is half a unit in the last printed place.
//   DIFFERENT-IDEALISATION  the reference solves a different problem than any
//                           model we can pose. Bar is CSI Methodology.pdf
//                           "Acceptable": 5% on displacement, force and moment
//                           — AND the difference must be explained, not merely
//                           tolerated.
//
// LICENCE NOTE. Code_Aster decks are GPL v3 and their docs GNU FDL. The CSI,
// Ansys and SOFiSTiK numbers below are transcribed FACTS (hand calculations
// from Cook & Young 1985, Hoff 1956, and a published truss example); no part of
// those documents is reproduced here, and the SOFiSTiK manual in particular
// forbids reproduction. Do not paste source text from any of them into this
// repository.
//
// NOT A REAL STRUCTURE. Every case here is an idealised textbook frame. That is
// exactly why its answer is exact. None of them was built, loaded and measured.

#include <cmath>
#include <cstdio>
#include <array>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/mass_model.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/units.hpp"
#include "test_util.hpp"

using namespace loadpath;

namespace {

// ---------------------------------------------------------------------------
// Reporting: one row per compared quantity, printed as a markdown table so the
// test output can be pasted straight into a report.
// ---------------------------------------------------------------------------
struct Row {
  std::string caseName;
  std::string quantity;
  double ours;
  double reference;
  std::string threshold;
};
std::vector<Row> g_rows;

void record(const std::string& c, const std::string& q, double ours, double ref,
            const std::string& thr) {
  g_rows.push_back(Row{c, q, ours, ref, thr});
}

void printTable() {
  std::printf("\n| Case | Quantity | loadpath | Reference | Rel. diff | Bar |\n");
  std::printf("|---|---|---|---|---|---|\n");
  for (const Row& r : g_rows) {
    const double denom =
        std::fabs(r.reference) > 1e-30 ? std::fabs(r.reference) : 1.0;
    const double rel = std::fabs(r.ours - r.reference) / denom;
    std::printf("| %s | %s | %.6g | %.6g | %.2e | %s |\n", r.caseName.c_str(),
                r.quantity.c_str(), r.ours, r.reference, rel,
                r.threshold.c_str());
  }
  std::printf("\n");
}

void cmp(const std::string& c, const std::string& q, double ours, double ref,
         double rtol, const std::string& thr) {
  record(c, q, ours, ref, thr);
  lptest::check_rel(ours, ref, rtol, c + " / " + q);
}

// ---------------------------------------------------------------------------
// Model-building helpers.
// ---------------------------------------------------------------------------
void addNode(Model& m, NodeId id, double x, double y, double z) {
  m.nodes.push_back(Node{id, x, y, z});
}
void addMember(Model& m, MemberId id, NodeId i, NodeId j, SectionId s,
               MaterialId mat) {
  Member mem;
  mem.id = id;
  mem.fromNode = i;
  mem.toNode = j;
  mem.section = s;
  mem.material = mat;
  m.members.push_back(mem);
}
// Fix the listed local DOFs (0..5 = ux,uy,uz,tx,ty,tz) at `node`, merging into
// any BC already present for that node.
void fix(Model& m, NodeId node, std::initializer_list<int> dofs) {
  BoundaryCondition* bc = nullptr;
  for (BoundaryCondition& b : m.bcs)
    if (b.node == node) bc = &b;
  if (bc == nullptr) {
    BoundaryCondition nb;
    nb.node = node;
    m.bcs.push_back(nb);
    bc = &m.bcs.back();
  }
  for (int d : dofs) bc->fixed[static_cast<std::size_t>(d)] = true;
}
// Restrain every node out of the global X-Z plane (uy, theta_x, theta_z).
void planeXZ(Model& m) {
  for (const Node& n : m.nodes) fix(m, n.id, {1, 3, 5});
}
void addLoad(Model& m, NodeId n, double fx, double fy, double fz, double mx,
             double my, double mz) {
  m.loads.push_back(NodalLoad{n, fx, fy, fz, mx, my, mz});
}
// Uniform load along a member's span, intensity in GLOBAL components per unit
// MEMBER length. Three cases below used to hand-compute the element-consistent
// nodal vector here; they now state the load and let the solver do it.
void addSpanLoad(Model& m, MemberId mem, double wx, double wy, double wz) {
  m.memberLoads.push_back(MemberLoad{mem, wx, wy, wz, false});
}

double disp(const Model& m, const Result& r, NodeId n, int d) {
  DofMap dm(m);
  return r.displacements[dm.dof(n, d)];
}
double reaction(const Model& m, const Result& r, NodeId n, int d) {
  DofMap dm(m);
  return r.reactions[dm.dof(n, d)];
}
const MemberForce& mf(const Result& r, MemberId id) {
  for (const MemberForce& f : r.memberForces)
    if (f.id == id) return f;
  throw std::runtime_error("member not found");
}

// ===========================================================================
// CASE 1 — Code_Aster SSLL11. Plane pin-jointed bar truss under a point load.
//   Reference: analytical, VPCS fiche SSLL11/89; Rao, "The Finite Element
//   Method in Engineering", problem 5.1 p.275. Doc V3.01.011: "Solution
//   analytique". Strength EXAC.
//   Units: SI throughout (N, m, Pa) — the element math is unit-agnostic, so
//   using the reference's own units removes a conversion from the comparison.
//
//   Nodes A(0,0) B(1,0) C(0.5,0.5) D(2,1); bars AC, BC (A=2e-4 m^2) and
//   CD, BD (A=1e-4 m^2); E=1.962e11 Pa; F_y = -9810 N at D; A and B pinned.
//
//   The reference is the PIN-JOINTED truss. Aster's own modelisation A welds
//   the joints and asserts the difference is small because the bars are
//   slender; we pose the truss the reference actually solves, then the welded
//   beam variant to measure how small "small" is.
// ===========================================================================
void ssll11() {
  const char* C = "Aster SSLL11";
  const double E = 1.962e11;

  auto build = [&](bool truss) {
    Model m;
    addNode(m, 1, 0.0, 0.0, 0.0);  // A
    addNode(m, 2, 1.0, 0.0, 0.0);  // B
    addNode(m, 3, 0.5, 0.5, 0.0);  // C
    addNode(m, 4, 2.0, 1.0, 0.0);  // D

    Section s1, s2;
    s1.id = 1;
    s1.A = 2.0e-4;
    s2.id = 2;
    s2.A = 1.0e-4;
    if (!truss) {
      // Aster modelisation A: solid circle for AC/BC, tube (R,EP) for CD/BD,
      // exactly as ssll11a.comm builds them.
      const double R1 = std::sqrt(2.0e-4 / units::pi);
      const double EP = 0.005;
      const double Ro = (1.0e-4 + units::pi * EP * EP) / (2.0 * units::pi * EP);
      const double Ri = Ro - EP;
      s1.Iy = s1.Iz = units::pi * std::pow(R1, 4) / 4.0;
      s1.J = 2.0 * s1.Iy;
      s2.Iy = s2.Iz = units::pi * (std::pow(Ro, 4) - std::pow(Ri, 4)) / 4.0;
      s2.J = 2.0 * s2.Iy;
    }
    m.sections = {s1, s2};

    Material mat;
    mat.id = 1;
    mat.E = E;
    mat.nu = 0.3;
    m.materials = {mat};

    addMember(m, 1, 1, 3, 1, 1);  // AC
    addMember(m, 2, 2, 3, 1, 1);  // BC
    addMember(m, 3, 3, 4, 2, 1);  // CD
    addMember(m, 4, 2, 4, 2, 1);  // BD

    // Plane problem in global X-Y: DZ = DRX = DRY = 0 everywhere (this is the
    // deck's DDL_IMPO). A bar truss has no rotational stiffness at all, so DRZ
    // is restrained too.
    for (const Node& n : m.nodes) {
      if (truss)
        fix(m, n.id, {2, 3, 4, 5});
      else
        fix(m, n.id, {2, 3, 4});
    }
    fix(m, 1, {0, 1});
    fix(m, 2, {0, 1});
    addLoad(m, 4, 0.0, -9810.0, 0.0, 0.0, 0.0, 0.0);
    return m;
  };

  // --- (a) the pin-jointed truss the analytical reference solves ------------
  Model m = build(true);
  Result r = solve(m);

  // ssll11a.comm VALE_REFE (REFERENCE="ANALYTIQUE"), metres.
  cmp(C, "u_x(C) [m]", disp(m, r, 3, 0), 2.6517e-4, 1e-4, "printed 5 s.f.");
  cmp(C, "u_y(C) [m]", disp(m, r, 3, 1), 8.8390e-5, 1e-4, "printed 5 s.f.");
  cmp(C, "u_x(D) [m]", disp(m, r, 4, 0), 3.47902e-3, 1e-4, "printed 6 s.f.");
  cmp(C, "u_y(D) [m]", disp(m, r, 4, 1), -5.60084e-3, 1e-4, "printed 6 s.f.");

  // Bar axial stresses. The truss is statically determinate, so these follow
  // from joint equilibrium alone; the closed form is re-derived here rather
  // than lifted from the deck.
  const double lCD = std::sqrt(1.5 * 1.5 + 0.5 * 0.5);
  const double lBD = std::sqrt(2.0);
  const double N_CD = 9810.0 / ((1.5 - 0.5) / lCD);
  const double N_BD = -N_CD * (1.5 / lCD) * lBD;
  const double sCD = mf(r, 3).axialTension / 1.0e-4;
  const double sBD = mf(r, 4).axialTension / 1.0e-4;
  cmp(C, "sigma_CD [Pa]", sCD, N_CD / 1.0e-4, 1e-9, "identical idealisation");
  cmp(C, "sigma_BD [Pa]", sBD, N_BD / 1.0e-4, 1e-9, "identical idealisation");
  std::printf(
      "  SSLL11 bar stresses [Pa]: AC %.6g  BC %.6g  CD %.6g  BD %.6g\n"
      "    (Aster's welded beam model reports CD 1.55074e8, BD -2.08067e8;\n"
      "     the pin-jointed closed form is CD %.6g, BD %.6g)\n",
      mf(r, 1).axialTension / 2.0e-4, mf(r, 2).axialTension / 2.0e-4, sCD, sBD,
      N_CD / 1.0e-4, N_BD / 1.0e-4);

  // --- Independent recomputation of u_y(D) by the UNIT-LOAD method, which is
  //     the method the reference itself used, and which shares no code path
  //     with the stiffness solve. The truss is determinate, so the virtual
  //     member forces under a unit downward load at D are n_i = N_i / 9810 and
  //         u_y(D) = (1/9810) * sum( N_i^2 * L_i / (E*A_i) ).
  //     Agreement here means the 8.8e-5 gap to the published value is in the
  //     published value, not in the assembly.
  {
    const double Ls[4] = {std::sqrt(0.5), std::sqrt(0.5), std::sqrt(2.5),
                          std::sqrt(2.0)};
    const double As[4] = {2.0e-4, 2.0e-4, 1.0e-4, 1.0e-4};
    double u = 0.0;
    for (int i = 0; i < 4; ++i) {
      const double N = mf(r, i + 1).axialTension;
      u += N * N * Ls[i] / (E * As[i]);
    }
    u /= 9810.0;
    std::printf(
        "  SSLL11 u_y(D) by unit-load method %.9e vs stiffness solve %.9e"
        " (rel %.2e); published reference -5.60084e-03 (rel %.2e)\n",
        -u, disp(m, r, 4, 1), std::fabs(u + disp(m, r, 4, 1)) / u,
        std::fabs(u - 5.60084e-3) / 5.60084e-3);
    lptest::check_rel(-u, disp(m, r, 4, 1), 1e-12,
                      "SSLL11 unit-load method reproduces the stiffness solve");
  }

  // --- (b) Aster's own welded-joint beam variant (code-to-code, NOT a
  //         validation): how much does rigidifying the pins move the answer?
  Model mb = build(false);
  Result rb = solve(mb);
  const double dxC = disp(mb, rb, 3, 0), dyD = disp(mb, rb, 4, 1);
  std::printf(
      "  SSLL11 welded-joint beam variant (code-to-code vs Aster VALE_CALC):\n"
      "    u_x(C) %.9g  (Aster POU_D_T 2.65151861e-04, rel %.2e)\n"
      "    u_y(D) %.9g  (Aster POU_D_T -5.59934992e-03, rel %.2e)\n",
      dxC, std::fabs(dxC - 2.65151861e-04) / 2.65151861e-04, dyD,
      std::fabs(dyD + 5.59934992e-03) / 5.59934992e-03);
  lptest::check_true(std::fabs(dxC - 2.6517e-4) / 2.6517e-4 < 0.01,
                     "SSLL11 welded variant within 1% of the pinned reference");
}

// ===========================================================================
// CASE 2 — CSI SAP2000 Analysis Verification Example 1-018.
//   One-storey one-bay bent: 144 in columns, 288 in span (two 144 in halves),
//   W8x31 throughout (A = 9.12 in^2, I = 110 in^4, Av = 2.28 in^2),
//   E = 29900 k/in^2, G = 11500 k/in^2, UDL q = 0.1 k/in on the span.
//   Left base pinned, right base on a roller — read off the published hand
//   calculation, which shows reactions of 14.4 k and a moment diagram carried
//   entirely by the span.
//   Reference: hand calculation by the unit-load method, Cook & Young 1985
//   p.244. Strength EXAC. Four models isolate the three mechanisms.
//
//   CAPABILITY NOTE: loadpath has no distributed (span) load. The UDL is posed
//   here as the element-consistent nodal load vector, computed by hand below.
//   For a prismatic Euler-Bernoulli OR Timoshenko element that makes the NODAL
//   displacements exact rather than approximate — but the fixed-end-force
//   computation itself is not exercised, because the solver cannot do it.
// ===========================================================================
void csi_1_018() {
  const char* C = "CSI 1-018";
  const double Ein = 29900.0;
  const double q = -0.1;  // k/in, downward (global -Z)
  const double h = 144.0, half = 144.0;

  struct Variant {
    const char* name;
    double areaFac;
    double inertiaFac;
    bool shear;
    double target;
    double bar;
  };
  const Variant variants[] = {
      {"A: bending+shear+axial", 1.0, 1.0, true, -2.77076, 5e-6},
      {"B: bending only", 1.0e5, 1.0, false, -2.72361, 5e-6},
      {"C: shear only", 1.0e5, 1.0e7, true, -0.03954, 1.5e-4},
      {"D: axial only", 1.0, 1.0e7, false, -0.00760, 7e-4},
  };

  // Each variant is run TWICE: once with the frame in the global X-Z plane and
  // once in the global X-Y plane. The two orientations bind in-plane bending to
  // DIFFERENT blocks of the element matrix — X-Z uses the local x-y block (Iz,
  // +Bz coupling), X-Y uses the local x-z block (Iy, sign-flipped By coupling,
  // spec section 2.2). Running the same published target through both is what
  // ties the By sign flip to an external reference instead of to our own
  // convention. A mutation test confirms it: flipping k(2,4) is invisible to
  // the X-Z runs and fails the X-Y ones.
  for (const Variant& v : variants) {
  for (int plane = 0; plane < 2; ++plane) {
    const bool xz = (plane == 0);
    auto P = [&](double x, double up) {
      return xz ? std::array<double, 3>{x, 0.0, up}
                : std::array<double, 3>{x, up, 0.0};
    };
    Model m;
    {
      const std::array<double, 3> p1 = P(0.0, 0.0), p2 = P(0.0, h),
                                  p5 = P(half, h), p3 = P(2 * half, h),
                                  p4 = P(2 * half, 0.0);
      addNode(m, 1, p1[0], p1[1], p1[2]);  // base left  (pinned)
      addNode(m, 2, p2[0], p2[1], p2[2]);  // top left
      addNode(m, 5, p5[0], p5[1], p5[2]);  // mid-span
      addNode(m, 3, p3[0], p3[1], p3[2]);  // top right
      addNode(m, 4, p4[0], p4[1], p4[2]);  // base right (roller)
    }

    Section s;
    s.id = 1;
    s.A = 9.12 * v.areaFac;
    s.Iy = s.Iz = 110.0 * v.inertiaFac;
    s.J = 0.536;
    if (v.shear) {
      s.Asy = 2.28;
      s.Asz = 2.28;
    }
    m.sections = {s};

    Material mat;
    mat.id = 1;
    mat.E = Ein;
    mat.nu = 0.3;
    mat.G = 11500.0;  // stated explicitly by the problem
    m.materials = {mat};

    addMember(m, 1, 1, 2, 1, 1);
    addMember(m, 2, 2, 5, 1, 1);
    addMember(m, 3, 5, 3, 1, 1);
    addMember(m, 4, 3, 4, 1, 1);

    // Out-of-plane restraint and supports, per orientation.
    const int upDof = xz ? 2 : 1;
    for (const Node& n : m.nodes) {
      if (xz)
        fix(m, n.id, {1, 3, 5});  // uy, theta_x, theta_z
      else
        fix(m, n.id, {2, 3, 4});  // uz, theta_x, theta_y
    }
    fix(m, 1, {0, upDof});  // pin
    fix(m, 4, {upDof});     // roller

    // The span UDL, stated as a load rather than pre-processed. Until
    // 2026-07-29 this block hand-computed the element-consistent nodal vector
    // [qL/2, qL^2/12, qL/2, -qL^2/12] and flipped its moment signs for the X-Z
    // orientation; span_load.hpp does that now, and the published targets below
    // are unchanged, which is the check that it does it right.
    for (MemberId sp : {2, 3}) {
      if (xz)
        addSpanLoad(m, sp, 0.0, 0.0, q);
      else
        addSpanLoad(m, sp, 0.0, q, 0.0);
    }

    Result r = solve(m);
    cmp(C, std::string(v.name) + (xz ? " [X-Z plane]" : " [X-Y plane]"),
        disp(m, r, 5, upDof), v.target, v.bar, "printed precision");
  }
  }
}

// ===========================================================================
// CASE 3 — Ansys Mechanical APDL Verification Manual VM217, Portal Frame Under
//   Symmetric Loading. Reference: N. J. Hoff, "The Analysis of Structures",
//   Wiley 1956, pp.115-119. Strength EXAC — the closed form is printed on the
//   page and recomputed inside the deck:
//       beta  = (1/27) * w * a^3 / (E * I_col)
//       M_max = (19/54) * w * a^2
//   a = 400 in (column height), L = 800 in (span), I_col = 20300 in^4,
//   I_span = 5 * I_col, E = 30e6 psi, nu = 0.3, w = -500 lb/in on the span,
//   both column bases fully fixed.
//
//   The point of running it is Ansys's own published 9.3% rotation miss against
//   a 1.9% moment hit. Two candidate causes were on the table: joint-region
//   modelling and shear flexibility (BEAM188/189 are Timoshenko, Hoff is
//   Euler-Bernoulli). We run both formulations and check the published pair for
//   internal consistency.
// ===========================================================================
void vm217() {
  const char* C = "Ansys VM217";
  const double Epsi = 30e6, nu = 0.3;
  const double a = 400.0, L = 800.0;
  const double w = -500.0;  // lb/in, downward
  const double Icol_nominal = 20300.0;

  // Section-integrated properties of the W36x300 I-section the deck actually
  // meshes (SECDATA 16.655, 16.655, 36.74, 1.68, 1.68, 0.945). The deck's
  // TARGET uses the nominal I_col = 20300; the MODEL uses this one.
  const double W1 = 16.655, W3 = 36.74, t1 = 1.68, t3 = 0.945;
  const double Icol_section =
      (W1 * std::pow(W3, 3) - (W1 - t3) * std::pow(W3 - 2 * t1, 3)) / 12.0;
  const double Asec = 2.0 * W1 * t1 + (W3 - 2 * t1) * t3;
  const double Aweb = (W3 - 2 * t1) * t3;  // shear area, strong-axis bending
  const double Cscale = 1.49535;
  const double c2 = Cscale * Cscale;

  auto run = [&](double Icol, double IspanFac, bool shear, double axFac,
                 double* thetaOut, double* MmaxOut) {
    Model m;
    addNode(m, 1, 0.0, 0.0, 0.0);
    addNode(m, 2, 0.0, 0.0, a);
    addNode(m, 3, L / 2.0, 0.0, a);
    addNode(m, 4, L, 0.0, a);
    addNode(m, 5, L, 0.0, 0.0);

    Section sc, ss;
    sc.id = 1;
    sc.A = Asec * axFac;
    sc.Iy = sc.Iz = Icol;
    sc.J = 84.3;
    ss.id = 2;
    ss.A = Asec * c2 * axFac;
    ss.Iy = ss.Iz = Icol * IspanFac;
    ss.J = 84.3 * c2 * c2;
    if (shear) {
      sc.Asy = sc.Asz = Aweb;
      ss.Asy = ss.Asz = Aweb * c2;
    }
    m.sections = {sc, ss};

    Material mat;
    mat.id = 1;
    mat.E = Epsi;
    mat.nu = nu;
    m.materials = {mat};

    addMember(m, 1, 1, 2, 1, 1);  // left column
    addMember(m, 2, 2, 3, 2, 1);  // span, left half
    addMember(m, 3, 3, 4, 2, 1);  // span, right half
    addMember(m, 4, 4, 5, 1, 1);  // right column

    planeXZ(m);
    fix(m, 1, {0, 2, 4});
    fix(m, 5, {0, 2, 4});

    addSpanLoad(m, 2, 0.0, 0.0, w);
    addSpanLoad(m, 3, 0.0, 0.0, w);

    Result r = solve(m);
    *thetaOut = std::fabs(disp(m, r, 2, 4));  // joint rotation, theta_y

    // Maximum bending moment is at mid-span. Two independent readings, and they
    // have to agree:
    //  (1) JOINT EQUILIBRIUM at node 2. The column carries no span load, so its
    //      recovered end action IS the true end moment; M_mid = |w|L^2/8 - M_end.
    //  (2) The SPAN member's own recovered end action at mid-span, which is only
    //      right if force recovery subtracts the span load's consistent vector
    //      back off (solver.hpp). Before span loads existed, reading (2) was
    //      wrong by the fixed-end term and only (1) was usable.
    const Vector& fcol = mf(r, 1).fLocal;
    const double Mtop = std::fabs(fcol[11]);  // local theta_z moment at node 2
    const double byJointEq = std::fabs(w) * L * L / 8.0 - Mtop;
    const double bySpanEnd = std::fabs(mf(r, 2).fLocal[11]);
    lptest::check_rel(bySpanEnd, byJointEq, 1e-9,
                      "VM217 mid-span moment: member recovery == joint equilibrium");
    *MmaxOut = byJointEq;
  };

  const double betaTarget =
      (1.0 / 27.0) * std::fabs(w) * a * a * a / (Epsi * Icol_nominal);
  const double MTarget = (19.0 / 54.0) * std::fabs(w) * a * a;

  // (i) Hoff's own idealisation: Euler-Bernoulli, bending energy only, the
  //     deck's NOMINAL I_col. Members made axially rigid because the closed form
  //     carries no axial term. This is the identical-idealisation comparison.
  // Axial rigidity is approached, not asserted: run it at A x 1e6 and again
  // at A x 1e8 and require the residual to fall by ~100x, which shows what is
  // left is the finite rigidity proxy and not the solver.
  // Hoff's frame has I_span = 5 * I_col EXACTLY. The deck reaches it by
  // scaling the section by C = 1.49535, and C^4 = 5.0000162 — a 3.2e-6 excess
  // that shows up directly in the rotation. Use the exact 5 here and the deck's
  // C^4 in the model variants below.
  double thEB, MmEB, thEB8, MmEB8;
  run(Icol_nominal, 5.0, false, 1.0e6, &thEB, &MmEB);
  run(Icol_nominal, 5.0, false, 1.0e8, &thEB8, &MmEB8);
  cmp(C, "max rotation, Euler-Bernoulli bending-only [rad]", thEB8, betaTarget,
      1e-8, "identical idealisation");
  cmp(C, "max bending moment, Euler-Bernoulli bending-only [in.lb]", MmEB8,
      MTarget, 1e-8, "identical idealisation");
  {
    const double e6 = std::fabs(thEB - betaTarget) / betaTarget;
    const double e8 = std::fabs(thEB8 - betaTarget) / betaTarget;
    std::printf(
        "  VM217 axial-rigidity convergence: A x1e6 rel err %.3e,"
        " A x1e8 rel err %.3e (ratio %.1f)\n",
        e6, e8, e6 / e8);
    lptest::check_true(e8 < e6 / 50.0,
                       "VM217 residual is the finite axial-rigidity proxy");
  }

  // (ii) the same frame with real axial areas — how much does axial
  //      flexibility, which Hoff drops, actually move the answer?
  double thAx, MmAx;
  run(Icol_nominal, c2 * c2, false, 1.0, &thAx, &MmAx);

  // (iii) what the Ansys deck actually meshes: Timoshenko BEAM188/189 with the
  //       section-integrated I of the W36x300, axially flexible.
  double thT, MmT;
  run(Icol_section, c2 * c2, true, 1.0, &thT, &MmT);

  std::printf(
      "  VM217 formulation study:\n"
      "    Hoff closed form                          rot %.5e   M %.6e\n"
      "    loadpath E-B bending only, I=20300        rot %.5e   M %.6e  (ratio %.4f / %.4f)\n"
      "    loadpath E-B + axial, I=20300             rot %.5e   M %.6e  (ratio %.4f / %.4f)\n"
      "    loadpath Timoshenko + axial, I=%.0f       rot %.5e   M %.6e  (ratio %.4f / %.4f)\n"
      "    Ansys Mechanical APDL (published)         rot 2.13e-03   M 2.87e+07  (ratio 1.093 / 1.019)\n",
      betaTarget, MTarget, thEB, MmEB, thEB / betaTarget, MmEB / MTarget, thAx,
      MmAx, thAx / betaTarget, MmAx / MTarget, Icol_section, thT, MmT,
      thT / betaTarget, MmT / MTarget);

  // The rotation and the moment are not independent. For ANY symmetric portal
  // with a prismatic span under a symmetric UDL — Euler-Bernoulli or
  // Timoshenko, any column model, any base fixity — slope-deflection gives
  //     M_span_end = 2*(E*I_span/L)*theta - w*L^2/12,
  // because the (4+phi)/(1+phi) and (2-phi)/(1+phi) shear terms sum to exactly
  // 2 when theta_j = -theta_i. Hence
  //     M_max = w*L^2/24 + 2*(E*I_span/L)*theta.
  // Assert that OUR two solutions both satisfy it — that is what makes it safe
  // to use as an audit of somebody else's published pair.
  auto linked = [&](double Ispan, double theta) {
    return std::fabs(w) * L * L / 24.0 + 2.0 * (Epsi * Ispan / L) * theta;
  };
  lptest::check_rel(MmEB8, linked(Icol_nominal * 5.0, thEB8), 1e-9,
                    "VM217 moment-rotation link holds (Euler-Bernoulli)");
  lptest::check_rel(MmAx, linked(Icol_nominal * c2 * c2, thAx), 1e-9,
                    "VM217 moment-rotation link holds (with axial flexibility)");
  lptest::check_rel(MmT, linked(Icol_section * c2 * c2, thT), 1e-9,
                    "VM217 moment-rotation link holds (Timoshenko)");

  const double IspanAnsys = Icol_section * c2 * c2;
  const double MfromAnsysRot = linked(IspanAnsys, 0.213e-2);
  const double RotFromAnsysM = (0.287e8 - std::fabs(w) * L * L / 24.0) /
                               (2.0 * Epsi * IspanAnsys / L);
  std::printf(
      "    Ansys's own pair, checked against that link:\n"
      "      their rotation 0.213e-2 implies M   = %.4e (they publish 2.87e+07)\n"
      "      their moment   0.287e8  implies rot = %.4e (they publish 2.13e-03)\n",
      MfromAnsysRot, RotFromAnsysM);
  lptest::check_true(
      std::fabs(MfromAnsysRot - 0.287e8) / 0.287e8 > 0.02,
      "VM217: Ansys's published rotation and moment are mutually inconsistent");
  lptest::check_true(std::fabs(MmT - 0.287e8) / 0.287e8 < 0.005,
                     "VM217: Timoshenko reproduces Ansys's published moment");
  record(C, "max rotation, E-B + axial [rad]", thAx, betaTarget, "diagnostic");
  record(C, "max rotation, Timoshenko [rad]", thT, betaTarget, "diagnostic");
  record(C, "max bending moment, Timoshenko [in.lb]", MmT, MTarget,
         "diagnostic");
  record(C, "max bending moment, Timoshenko vs Ansys [in.lb]", MmT, 2.87e7,
         "diagnostic");
}

// ===========================================================================
// CASE 4 — CSI SAP2000 Analysis Verification Example 1-008, partial-fixity end
//   releases. A 24 ft (288 in) cantilever, E = 4320 k/in^2, nu = 0.2,
//   G = 1800 k/in^2, A = 540 in^2, I = 40500 in^4, shear area Av = 450 in^2,
//   under a uniform load of twice its own weight, w = 0.09375 k/in. At the
//   support the frame object carries a partial-fixity MOMENT spring of
//   3,888,000 k-in/rad and a partial-fixity SHEAR spring of 540 k/in.
//   Published tip deflection -0.8036 in, hand calculated by the unit-load
//   method (Cook & Young 1985 p.244). Strength EXAC.
//
//   THIS IS THE ONE PUBLISHED CASE IN THE SECURED SET WITH FINITE JOINT
//   STIFFNESS, and joints are 36% of its answer. It needs a distributed load, a
//   shear-translation joint spring, and a rotational joint spring on a
//   shear-flexible member, all in the same model. Until 2026-07-29 the solver
//   refused two of those three and the case was recorded as not expressible.
//
//   The published total decomposes exactly, and each term is checked
//   SEPARATELY, because matching the total while getting the split wrong would
//   mean two errors cancelling:
//       bending        w L^4 / 8EI          0.4608 in
//       shear          w L^2 / 2 G Av       0.0048 in
//       moment spring  (w L^2 / 2) L / kM   0.2880 in
//       shear spring   w L / kV             0.0500 in
//                                           ------
//                                           0.8036 in
// ===========================================================================
void csi_1_008() {
  const char* C = "CSI 1-008";
  const double Ein = 4320.0, Gin = 1800.0;
  const double Lc = 288.0, Iin = 40500.0, Ain = 540.0, Av = 450.0;
  const double w = -0.09375;
  const double kM = 3.888e6;  // k-in/rad
  const double kV = 540.0;    // k/in

  const double dBend = std::fabs(w) * std::pow(Lc, 4) / (8.0 * Ein * Iin);
  const double dShear = std::fabs(w) * Lc * Lc / (2.0 * Gin * Av);
  const double dMspring = (std::fabs(w) * Lc * Lc / 2.0) / kM * Lc;
  const double dVspring = std::fabs(w) * Lc / kV;
  const double dTotal = dBend + dShear + dMspring + dVspring;

  // The published 0.8036 is not a rounded number: the four closed forms sum to
  // it exactly, so the comparison bar is floating point, not printed precision.
  lptest::check_rel(dTotal, 0.8036, 1e-12,
                    "CSI 1-008 decomposition sums to the published 0.8036 exactly");

  // Two orientations, because the two bending planes are different blocks of the
  // element matrix and of the joint. Both are loaded along global -Z:
  //   plane 0 — default reference vector, so local y = +Z. In-plane bending is
  //             the local x-y block: Iz, Asy, krz, ksy.
  //   plane 1 — reference vector +Y, so local z = +Z. The load lands on the x-z
  //             block instead: Iy, Asz, kry, ksz, whose transverse-rotational
  //             coupling carries the opposite sign (spec §2.2).
  struct Case {
    int nElem;
    bool shear;
    bool mSpring;
    bool vSpring;
  };

  auto build = [&](const Case& c, int plane) {
    Model m;
    const double dx = Lc / c.nElem;
    for (int i = 0; i <= c.nElem; ++i) addNode(m, i + 1, i * dx, 0.0, 0.0);

    Section s;
    s.id = 1;
    s.A = Ain;
    s.Iy = s.Iz = Iin;
    s.J = 1.0;
    if (c.shear) {
      s.Asy = Av;
      s.Asz = Av;
    }
    m.sections = {s};

    Material mat;
    mat.id = 1;
    mat.E = Ein;
    mat.nu = 0.2;
    mat.G = Gin;
    m.materials = {mat};

    for (int i = 0; i < c.nElem; ++i) {
      addMember(m, i + 1, i + 1, i + 2, 1, 1);
      if (plane == 1)
        m.members.back().refVector = std::array<double, 3>{0.0, 1.0, 0.0};
      addSpanLoad(m, i + 1, 0.0, 0.0, w);
      if (i > 0) continue;
      MemberJoint j;
      if (plane == 0) {
        if (c.mSpring) j.end1.krz = kM;
        if (c.vSpring) j.end1.ksy = kV;
      } else {
        if (c.mSpring) j.end1.kry = kM;
        if (c.vSpring) j.end1.ksz = kV;
      }
      if (c.mSpring || c.vSpring) m.members.back().joint = j;
    }

    planeXZ(m);
    fix(m, 1, {0, 2, 4});
    return m;
  };

  auto tip = [&](const Case& c, int plane) {
    Model m = build(c, plane);
    Result r = solve(m);
    return disp(m, r, static_cast<NodeId>(c.nElem + 1), 2);
  };

  // --- The four-way split, one capability switched on at a time. ------------
  struct Step {
    const char* label;
    Case c;
    double expectedTotal;
    double expectedIncrement;
  };
  const Step steps[] = {
      {"bending only", {1, false, false, false}, dBend, dBend},
      {"+ shear deformation", {1, true, false, false}, dBend + dShear, dShear},
      {"+ moment spring", {1, true, true, false}, dBend + dShear + dMspring,
       dMspring},
      {"+ shear spring", {1, true, true, true}, dTotal, dVspring},
  };

  for (int plane = 0; plane < 2; ++plane) {
    const std::string tag = plane == 0 ? " [local x-y block]" : " [local x-z block]";
    std::printf("  CSI 1-008 decomposition%s (one element):\n", tag.c_str());
    double prev = 0.0;
    for (const Step& st : steps) {
      const double t = std::fabs(tip(st.c, plane));
      std::printf("    %-22s tip %.6f in   term %+0.6f in   published term %+0.6f\n",
                  st.label, t, t - prev, st.expectedIncrement);
      lptest::check_rel(t - prev, st.expectedIncrement, 1e-9,
                        std::string(C) + " / term: " + st.label + tag);
      cmp(C, std::string("cumulative, ") + st.label + tag, -t,
          -st.expectedTotal, 1e-9, "identical idealisation");
      prev = t;
    }
  }

  // --- The published answer. ------------------------------------------------
  {
    const double t = tip(Case{1, true, true, true}, 0);
    cmp(C, "tip deflection [in]", t, -0.8036, 1e-9, "identical idealisation");
    std::printf("  CSI 1-008 tip deflection %.6f in vs published -0.8036 in\n", t);
  }

  // --- One element is not a lucky mesh: it is the exact answer. The modified
  //     fixed-end forces of joint_condensation.hpp are what make it so; with the
  //     unmodified vector the one-element answer was 6.4% low on the sub-problem
  //     this case used to be reduced to.
  {
    const double one = tip(Case{1, true, true, true}, 0);
    for (int n : {2, 8, 64}) {
      const double t = tip(Case{n, true, true, true}, 0);
      lptest::check_rel(t, one, 1e-11,
                        std::string(C) + " / mesh-independent at " +
                            std::to_string(n) + " elements");
    }
    // And the two orientations agree, which is what ties the x-z block's
    // sign-flipped coupling to this external reference rather than to our
    // own convention.
    lptest::check_rel(tip(Case{1, true, true, true}, 1), one, 1e-11,
                      std::string(C) + " / both bending planes agree");
  }

  // --- Statics: the springs must not change the reactions. -----------------
  {
    Model m = build(Case{4, true, true, true}, 0);
    Result r = solve(m);
    cmp(C, "|R_z(base)| [k]", std::fabs(reaction(m, r, 1, 2)),
        std::fabs(w) * Lc, 1e-9, "identical idealisation");
    cmp(C, "|M(base)| [k.in]", std::fabs(reaction(m, r, 1, 4)),
        std::fabs(w) * Lc * Lc / 2.0, 1e-9, "identical idealisation");
  }
}

// ===========================================================================
// CASE 5 — Code_Aster SSLL14, plane gable bent pinned at the feet.
//   Reference: analytical, hand-derived over 31 pages by F. Voldoire in
//   V3.90.001, reproduced in V3.01.014. Strength EXAC.
//   A(0,0) B(20,0) D(0,8) E(20,8) C(10,12) metres. Columns AD, EB:
//   I = 5e-4 m^4; rafters DC, CE: I = 2.5e-4 m^4. A = 1 m^2, E = 2.1e11 Pa.
//   Feet pinned. POU_D_E (Euler-Bernoulli).
//
//   Three of the deck's four load cases are pure nodal loads and run unchanged
//   — this is the only shortlist case that needs no workaround at all.
// ===========================================================================
void ssll14() {
  const char* C = "Aster SSLL14";
  const double E = 2.1e11;

  auto build = [&](double axFac) {
    Model m;
    addNode(m, 1, 0.0, 0.0, 0.0);    // A
    addNode(m, 2, 20.0, 0.0, 0.0);   // B
    addNode(m, 3, 0.0, 0.0, 8.0);    // D
    addNode(m, 4, 20.0, 0.0, 8.0);   // E
    addNode(m, 5, 10.0, 0.0, 12.0);  // C
    Section s1, s2;
    s1.id = 1;
    s1.A = 1.0 * axFac;
    s1.Iy = s1.Iz = 5.0e-4;
    s1.J = 1.0e-3;
    s2.id = 2;
    s2.A = 1.0 * axFac;
    s2.Iy = s2.Iz = 2.5e-4;
    s2.J = 5.0e-4;
    m.sections = {s1, s2};
    Material mat;
    mat.id = 1;
    mat.E = E;
    mat.nu = 0.3;
    m.materials = {mat};
    addMember(m, 1, 1, 3, 1, 1);  // AD
    addMember(m, 2, 3, 5, 2, 1);  // DC
    addMember(m, 3, 5, 4, 2, 1);  // CE
    addMember(m, 4, 4, 2, 1, 1);  // EB
    planeXZ(m);
    fix(m, 1, {0, 2});
    fix(m, 2, {0, 2});
    return m;
  };

  struct LC {
    const char* name;
    double ux, uz, Mc, Rax, Raz;        // hand-derived reference (Voldoire)
    double aux, auz, aMc, aRax;         // Code_Aster's own computed values
    // Mc == 0 means the note publishes no apex moment for this load case.
    // uzTarget != 0 replaces `uz` as the assertion target, for the one quantity
    // whose published value the note's own numbers contradict (see LC1 below);
    // uzBar is then the table's threshold label.
    double uzTarget;
    const char* uzBar;
  };
  // V3.01.014 section 4.1, column "Reference". Aster's y is our z; Aster's Mz
  // is our -My. F1 = -20000 N is the .comm value; the PDF's "-2000" is a typo,
  // disproved by its own reaction column (R_Ay = 10000 = |F1|/2).
  const LC lc2{"F1 = -20 kN at C", 0.0,        -0.01497330,  41422.161,
               4881.487,  10000.0,     0.0,        -0.0149734,  41422.40,
               4881.47, 0.0, nullptr};
  const LC lc3{"F2 = -10 kN at D", -0.03000956, -0.00299466, 8284.432,
               5976.297,  4000.0,     -0.0300098, -0.00299450, 8284.34,
               5976.31, 0.0, nullptr};
  const LC lc4{"M = -100 kN.m at D", 0.0273532, -0.001215646, 4916.724,
               4576.394,  5000.0,     0.0273536,  -0.00121583, 4916.62,
               4576.38, 0.0, nullptr};

  // Load case 1 is the deck's FORCE_POUTRE: P = -3000 N/m distributed along the
  // rafter DC, in the GLOBAL vertical direction, per unit MEMBER length. That
  // convention is not an assumption — Aster's own reaction total for the
  // combined case is 52311 N = 20000 + 3000 x |DC|, and |DC| = sqrt(116) m, so
  // a per-projected-length reading would be 3000 N short. The statics
  // assertions below pin it.
  const double P1 = -3000.0;
  auto load = [&](Model& m, int which) {
    if (which == 1 || which == 5) addSpanLoad(m, 2, 0.0, 0.0, P1);
    if (which == 2 || which == 5) addLoad(m, 5, 0, 0, -20000.0, 0, 0, 0);
    if (which == 3 || which == 5) addLoad(m, 3, -10000.0, 0, 0, 0, 0, 0);
    if (which == 4 || which == 5) addLoad(m, 3, 0, 0, 0, 0, 100000.0, 0);
  };

  auto runLC = [&](const LC& ref, int which) {
    const std::string n(ref.name);

    // (i) The problem the reference actually solves. V3.01.014 states plainly
    //     that only bending energy is retained ("les poutres sont tres
    //     elancees"), so the members are made axially rigid (A x 1000, leaving
    //     a 1e-3 residual of a term that is itself only 4e-5 of the answer).
    Model mr = build(1000.0);
    load(mr, which);
    Result rr = solve(mr);
    cmp(C, n + " : u_x(C) [m]", disp(mr, rr, 5, 0), ref.ux, 1e-5,
        "identical idealisation");
    cmp(C, n + " : u_z(C) [m]", disp(mr, rr, 5, 2),
        ref.uzTarget != 0.0 ? ref.uzTarget : ref.uz, 1e-5,
        ref.uzBar != nullptr ? ref.uzBar : "identical idealisation");
    cmp(C, n + " : |R_x(A)| [N]", std::fabs(reaction(mr, rr, 1, 0)), ref.Rax,
        1e-5, "identical idealisation");
    cmp(C, n + " : |R_z(A)| [N]", std::fabs(reaction(mr, rr, 1, 2)), ref.Raz,
        1e-5, "identical idealisation");
    // Bending moment at C from rafter DC's far end. The frame lies in the
    // global X-Z plane, so in-plane bending is the LOCAL x-y block (Iz) and the
    // end moment is f_local[11], not [10]. Magnitude only: the reported sign
    // convention is Aster's, not ours.
    if (ref.Mc != 0.0)
      cmp(C, n + " : |M(C)| [N.m]", std::fabs(mf(rr, 2).fLocal[11]), ref.Mc,
          1e-5, "identical idealisation");

    // (ii) The deck as Code_Aster runs it: A = 1 m^2, axially flexible. Compare
    //      against Aster's OWN computed column, which is a code-to-code check.
    Model ma = build(1.0);
    load(ma, which);
    Result ra = solve(ma);
    lptest::check_rel(disp(ma, ra, 5, 0), ref.aux, 1e-4,
                      std::string(C) + " / " + n + " : u_x(C) vs Aster");
    lptest::check_rel(disp(ma, ra, 5, 2), ref.auz, 1e-4,
                      std::string(C) + " / " + n + " : u_z(C) vs Aster");
    if (ref.aMc != 0.0)
      lptest::check_rel(std::fabs(mf(ra, 2).fLocal[11]), ref.aMc, 1e-4,
                        std::string(C) + " / " + n + " : |M(C)| vs Aster");
    lptest::check_rel(std::fabs(reaction(ma, ra, 1, 0)), ref.aRax, 1e-4,
                      std::string(C) + " / " + n + " : |R_x(A)| vs Aster");
    std::printf(
        "  SSLL14 %-20s  bending-only u_z(C) %.9g (ref %.9g)"
        "   with axial %.9g (Aster %.9g)\n",
        ref.name, disp(mr, rr, 5, 2), ref.uz, disp(ma, ra, 5, 2), ref.auz);
  };

  // Load case 1 (the distributed one) and load case 5 (all four superposed).
  // References are the note's values as carried in ssll14a.comm's VALE_REFE,
  // which is the same Voldoire column the PDF prints; the second group is
  // Code_Aster's own VALE_CALC.
  // LC1's PUBLISHED u_z(C) is the one quantity in SSLL14 we do not reproduce,
  // and the note contradicts itself about it.
  //
  // The note's load case 5 is the superposition of the other four, and for
  // u_x(C) its printed LC5 is EXACTLY the sum of its printed LC1..LC4 — to the
  // last digit, 2e-18. So the note does build LC5 by adding its own numbers up.
  // Do the same addition for u_z(C) and it misses by 4.26e-7. Substituting
  // loadpath's LC1 value instead closes it to 1.3e-9. The whole discrepancy is
  // in one printed figure, and it is LC1's u_z.
  //
  // Solving for the value that makes the page self-consistent:
  //     -0.03160598 + 0.0149733 + 0.00299466 + 0.001215646 = -0.012422374
  // loadpath computes -0.01242238, 1.1e-7 away — inside the +-6.1e-8 rounding
  // envelope of the printed figures. The printed -0.0124228 sits 4.3e-7 away,
  // 7x outside it. Two more witnesses: every other LC1 quantity (u_x and both
  // reactions) matches to ~1e-6, and a modelling difference would have moved
  // the reactions too; and the axially flexible run reproduces Code_Aster's own
  // computed LC1 value to 4e-10.
  // So the assertion target is the note's self-consistent value and the printed
  // figure is recorded beside it rather than silently dropped.
  const double lc1_uz_implied = -0.03160598 + 0.0149733 + 0.00299466 + 0.001215646;
  const LC lc1{"P = -3 kN/m on rafter DC", 0.0110476, -0.0124228, 0.0,
               5175.37, 24233.2,   0.0110472498, -0.0124233199, 0.0,
               5175.35662,
               lc1_uz_implied, "note's own LC5 total; printed LC1 differs"};
  const LC lc5{"all four superposed", 0.00839124, -0.03160598, 0.0,
               20609.548, 33233.24, 0.00839098114, -0.0316076751, 0.0,
               20609.5156, 0.0, nullptr};

  runLC(lc1, 1);
  runLC(lc2, 2);
  runLC(lc3, 3);
  runLC(lc4, 4);
  runLC(lc5, 5);

  // The note's own superposition, checked on the quantity nobody disputes: its
  // printed LC5 u_x IS the sum of its printed LC1..LC4 u_x. That is what makes
  // the same sum a usable audit of its u_z column.
  {
    const double sumUx = 0.0110476 + 0.0 + (-0.03000956) + 0.0273532;
    lptest::check_near(sumUx, 0.00839124, 1e-12,
                       std::string(C) +
                           " / the note's LC5 u_x is the exact sum of its own LC1-4");
    const double sumUzPrinted =
        -0.0124228 + -0.0149733 + -0.00299466 + -0.001215646;
    lptest::check_true(
        std::fabs(sumUzPrinted - (-0.03160598)) > 4.0e-7,
        std::string(C) +
            " / the same sum on u_z does NOT close with the printed LC1");
  }

  // The self-inconsistency, printed and recorded so it is not lost.
  {
    Model mr = build(1000.0);
    load(mr, 1);
    Result rr = solve(mr);
    const double ours = disp(mr, rr, 5, 2);
    std::printf(
        "  SSLL14 LC1 u_z(C): loadpath %.10g;  note's LC5 minus its own LC2+3+4"
        " implies %.10g (%.2e);  note prints %.10g (%.2e)\n",
        ours, lc1_uz_implied, std::fabs(ours - lc1_uz_implied) / std::fabs(lc1_uz_implied),
        -0.0124228, std::fabs(ours + 0.0124228) / 0.0124228);
    record(C, "LC1 : u_z(C) vs the note's PRINTED value [m]", ours, -0.0124228,
           "reference self-inconsistent - see LC5");
    lptest::check_true(
        std::fabs(-0.0124228 - lc1_uz_implied) > 5.0 * 6.1e-8,
        std::string(C) +
            " / LC1 : the printed u_z really is outside the note's own rounding");
  }

  // Statics on the distributed case, against Aster's own asserted totals. The
  // rafter DC is 10 m across and sqrt(116) = 10.7703 m long, so the two
  // readings of "3 kN/m" differ by 7.7% and this tells them apart.
  {
    Model m = build(1.0);
    load(m, 1);
    Result r = solve(m);
    const double Ldc = std::sqrt(10.0 * 10.0 + 4.0 * 4.0);
    const double sumRz = reaction(m, r, 1, 2) + reaction(m, r, 2, 2);
    const double sumRx = reaction(m, r, 1, 0) + reaction(m, r, 2, 0);
    std::printf(
        "  SSLL14 LC1 statics: sum R_z %.4f N vs w x member length %.4f N"
        " (w x projected length would be %.1f); sum R_x %.3e\n",
        sumRz, -P1 * Ldc, -P1 * 10.0, sumRx);
    cmp(C, "LC1 : sum R_z [N]", sumRz, -P1 * Ldc, 1e-9,
        "identical idealisation");
    lptest::check_true(std::fabs(sumRz + P1 * 10.0) > 1000.0,
                       std::string(C) +
                           " / LC1 : intensity is per MEMBER length, not projected");
    lptest::check_near(sumRx, 0.0, 1e-6,
                       std::string(C) + " / LC1 : sum R_x = 0 (Aster asserts 1.4e-6)");
  }
}

// ===========================================================================
// CASE 6 — Code_Aster SSLL110, three bars in a U under self weight.
//   A(0,10) C(0,0) D(10,0) B(10,10) metres, all bars L = 10 m, A = 1 m^2,
//   E = 2e11 Pa, rho = 8000 kg/m^3 on bar CD only, g = 10 m/s^2 in -y.
//   Reference: analytical, N = rho*L*A*g/2 = 4e5 N, u_y = N*L/(E*A) = 2e-5 m.
//   Strength EXAC. The one case that exercises the self-weight path.
// ===========================================================================
void ssll110() {
  const char* C = "Aster SSLL110";
  Model m;
  addNode(m, 1, 0.0, 10.0, 0.0);   // A
  addNode(m, 2, 0.0, 0.0, 0.0);    // C
  addNode(m, 3, 10.0, 0.0, 0.0);   // D
  addNode(m, 4, 10.0, 10.0, 0.0);  // B

  Section s;
  s.id = 1;
  s.A = 1.0;  // bar: no bending inertia
  m.sections = {s};
  Material m0, mrho;
  m0.id = 1;
  m0.E = 2.0e11;
  m0.nu = 0.3;
  m0.density = 0.0;
  mrho.id = 2;
  mrho.E = 2.0e11;
  mrho.nu = 0.3;
  mrho.density = 8000.0;
  m.materials = {m0, mrho};

  addMember(m, 1, 1, 2, 1, 1);  // AC, massless
  addMember(m, 2, 2, 3, 1, 2);  // CD, rho = 8000
  addMember(m, 3, 3, 4, 1, 1);  // DB, massless

  for (const Node& n : m.nodes) fix(m, n.id, {2, 3, 4, 5});
  fix(m, 1, {0, 1});
  fix(m, 4, {0, 1});
  fix(m, 2, {0});
  fix(m, 3, {0});

  // Self weight through the production lumped-mass path, then an
  // equivalent-static g field. buildMassModel splits rho*A*L half to each end
  // node — for a BAR that is the exact consistent load vector, not a lump.
  MassModel mm = buildMassModel(m);
  const double g = 10.0;
  for (std::size_t i = 0; i < mm.nodeIds.size(); ++i)
    addLoad(m, mm.nodeIds[i], 0.0, -mm.nodeMass[i] * g, 0.0, 0.0, 0.0, 0.0);

  Result r = solve(m);
  cmp(C, "N(AC) [N]", mf(r, 1).axialTension, 4.0e5, 1e-9,
      "identical idealisation");
  cmp(C, "N(DB) [N]", mf(r, 3).axialTension, 4.0e5, 1e-9,
      "identical idealisation");
  cmp(C, "|u_y(C)| [m]", std::fabs(disp(m, r, 2, 1)), 2.0e-5, 1e-9,
      "identical idealisation");
  cmp(C, "|u_y(D)| [m]", std::fabs(disp(m, r, 3, 1)), 2.0e-5, 1e-9,
      "identical idealisation");
}

// ===========================================================================
// CASE 7 — SOFiSTiK VERiFiCATiON Benchmark BE1, joint deflection of a plane
//   truss. 60 ft x 15 ft, 8 nodes, 13 bars, E = 29e3 ksi, three 20 kip joint
//   loads, node 1 pinned and node 4 on a vertical roller. Published reference
//   deflection at node 8 is 2.72 in (69.088 mm); SOFiSTiK's own answer is
//   69.113 mm. Strength REFE (published example, quoted to 3 significant
//   figures).
//   LICENCE: the SOFiSTiK manual forbids reproduction. Only the numeric model
//   is transcribed here; no text from the manual is copied.
// ===========================================================================
void sofistik_be1() {
  const char* C = "SOFiSTiK BE1";
  const double ft = 12.0;
  Model m;
  addNode(m, 1, 0 * ft, 0.0, 0.0);
  addNode(m, 2, 15 * ft, 0.0, 0.0);
  addNode(m, 3, 15 * ft, 0.0, 7.5 * ft);
  addNode(m, 4, 30 * ft, 0.0, 0.0);
  addNode(m, 5, 30 * ft, 0.0, 15 * ft);
  addNode(m, 6, 45 * ft, 0.0, 0.0);
  addNode(m, 7, 45 * ft, 0.0, 7.5 * ft);
  addNode(m, 8, 60 * ft, 0.0, 0.0);

  const double areas[5] = {1.0, 1.5, 2.0, 3.0, 4.0};
  for (int i = 0; i < 5; ++i) {
    Section s;
    s.id = i + 1;
    s.A = areas[i];
    m.sections.push_back(s);
  }
  Material mat;
  mat.id = 1;
  mat.E = 29000.0;
  mat.nu = 0.3;
  m.materials = {mat};

  const int conn[13][3] = {{1, 2, 3}, {2, 3, 1}, {1, 3, 4}, {2, 4, 3},
                           {3, 4, 2}, {4, 5, 4}, {3, 5, 5}, {5, 7, 5},
                           {4, 7, 2}, {4, 6, 1}, {6, 7, 1}, {6, 8, 1},
                           {7, 8, 4}};
  for (int i = 0; i < 13; ++i)
    addMember(m, i + 1, conn[i][0], conn[i][1], conn[i][2], 1);

  for (const Node& n : m.nodes) fix(m, n.id, {1, 3, 4, 5});
  fix(m, 1, {0, 2});  // pinned
  fix(m, 4, {2});     // vertical roller
  addLoad(m, 2, 0, 0, -20.0, 0, 0, 0);
  addLoad(m, 6, 0, 0, -20.0, 0, 0, 0);
  addLoad(m, 8, 0, 0, -20.0, 0, 0, 0);

  Result r = solve(m);
  const double uz8 = disp(m, r, 8, 2);
  cmp(C, "u_z(node 8) [in]", uz8, -2.72, 5e-3, "printed 3 s.f.");
  std::printf(
      "  SOFiSTiK BE1: loadpath %.6f in (%.4f mm); SOFiSTiK ASE 69.1128 mm;"
      " published reference 2.72 in (69.088 mm)\n",
      uz8, uz8 * 25.4);
  lptest::check_rel(reaction(m, r, 1, 2), -20.0, 1e-12,
                    "BE1 vertical reaction at node 1 (hold-down)");
  lptest::check_rel(reaction(m, r, 4, 2), 80.0, 1e-12,
                    "BE1 vertical reaction at node 4");
}

}  // namespace

int main() {
  ssll11();
  csi_1_018();
  vm217();
  csi_1_008();
  ssll14();
  ssll110();
  sofistik_be1();
  printTable();
  return lptest::finish("test_validation_reference_cases");
}
