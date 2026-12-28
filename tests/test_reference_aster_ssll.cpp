// test_reference_aster_ssll.cpp — three more Code_Aster Manuel de Validation
// cases, SSLL10, SSLL12 and SSLL100, run against their published reference
// answers. Companion to test_validation_reference_cases.cpp (same rules, same
// threshold classes, kept in its own file so the two can change apart).
//
// AGREEMENT CLASSES, declared before any of these cases was run:
//
//   IDENTICAL-IDEALISATION  our model is mathematically the problem the
//                           reference solves: 1e-9 relative.
//   PRINTED-PRECISION       a closed-form value quoted to N figures: half a
//                           unit in the last printed place.
//   CODE-TO-CODE            Code_Aster's own computed value (VALE_CALC) for the
//                           same mesh, element and loads: identical
//                           idealisation, but the other side is a second
//                           program printed to 9 significant figures, so the bar
//                           is 1e-8. This is corroboration of the posing, never
//                           evidence of correctness on its own.
//   REFERENCE ACCEPTANCE    where the published reference is shown below to be
//                           internally inconsistent, the bar is Code_Aster's own
//                           declared PRECISION for that quantity, labelled as
//                           such, and the inconsistency is asserted beside it.
//
// LICENCE. Code_Aster documents are GNU FDL, its decks GPL v3. Geometry,
// materials, loads and reference values are transcribed here as numbers; no
// deck, mesh or document text is reproduced (CONTRIBUTING.md rule 3).
// Sources: https://code-aster.org/doc/default/fr/man_v/v3/v3.01.010.pdf,
// v3.01.012.pdf, v3.01.100.pdf, and the decks ssll10a.comm/.mail,
// ssll12a.comm/.mail, ssll100b.comm/.mmed in the astest directory of
// https://gitlab.com/codeaster/src (read 2026-10-13).
//
// NOT A REAL STRUCTURE. Three idealised frames. Verified, not validated.
//
// DEMONSTRATED FAILING (2026-10-13), each a mutation to the solver, rebuilt:
//   * support_frame.hpp's T forced to the identity (the inclined roller read
//     as a global-axis roller): 84 failures, all SSLL12, including every
//     "C stays on its inclined surface" row.
//   * alpha dropped in member_strain.hpp: 46 failures, the thermal and
//     combined cases of SSLL12 and the thermal case of SSLL100.
//   * shear parameter forced to zero in beam_element.hpp: 23 failures, the
//     Code_Aster-posing rows of SSLL10 and most of SSLL100; the SSLL10
//     closed-form rows, which are Euler-Bernoulli by construction, pass.
//
// @design 2026-10-13 — docs/TODO.md §1, the next three reproducible cases.

#include <array>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <vector>

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;

namespace {

struct Row {
  std::string caseName, quantity;
  double ours, reference;
  std::string bar;
};
std::vector<Row> g_rows;

void cmp(const std::string& c, const std::string& q, double ours, double ref,
         double rtol, const std::string& bar) {
  g_rows.push_back(Row{c, q, ours, ref, bar});
  lptest::check_rel(ours, ref, rtol, c + " / " + q);
}

// Printed precision: `unit` is one unit in the last printed place.
void cmpPrinted(const std::string& c, const std::string& q, double ours,
                double ref, double unit) {
  char bar[48];
  std::snprintf(bar, sizeof bar, "printed, +-%.1g", 0.5 * unit);
  g_rows.push_back(Row{c, q, ours, ref, bar});
  lptest::check_near(ours, ref, 0.5 * unit, c + " / " + q + " (printed precision)");
}

void printTable() {
  std::printf("\n| Case | Quantity | loadpath | Reference | Rel. diff | Bar |\n");
  std::printf("|---|---|---|---|---|---|\n");
  for (const Row& r : g_rows) {
    const double d = std::fabs(r.reference) > 1e-30 ? std::fabs(r.reference) : 1.0;
    std::printf("| %s | %s | %.9g | %.9g | %.2e | %s |\n", r.caseName.c_str(),
                r.quantity.c_str(), r.ours, r.reference,
                std::fabs(r.ours - r.reference) / d, r.bar.c_str());
  }
  std::printf("\n");
}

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
void prescribe(Model& m, NodeId node, int dof, double v) {
  fix(m, node, {dof});
  for (BoundaryCondition& b : m.bcs)
    if (b.node == node) b.prescribed[static_cast<std::size_t>(dof)] = v;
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
double disp(const Model& m, const Result& r, NodeId n, int d) {
  DofMap dm(m);
  return r.displacements[dm.dof(n, d)];
}
const MemberForce& mf(const Result& r, MemberId id) {
  for (const MemberForce& f : r.memberForces)
    if (f.id == id) return f;
  throw std::runtime_error("member not found");
}

// ===========================================================================
// SSLL10 — plane portal with lateral members ("portique à liaisons
// latérales"), V3.01.010. Strength EXAC: the note prints the closed form in
// full (§2.1, from the VPCS guide, 1990 edition) and its values (§3.3).
//
//   A(0,0) is a rigid joint where four members meet: AB to B(4,0), AD to
//   D(-1,0) through G(-0.5,0), AC to C(0,1), AE to E(0,-2) [m]. B, D, E
//   clamped; C pinned. E = 2e11 Pa. Square sections of side 0.04 (AB), 0.01
//   (AC, AD), 0.02 (AE) m — the note's I values are exactly h^4/12 of these.
//   F = -1e5 N at G; p = -1e3 N/m on AB (the deck's FORCE_POUTRE; the note's
//   §1.3 says "AD" and its own formula, p l_AB^2/12, says AB — the deck wins).
//
// THE IDEALISATION the closed form solves: A rotates and does not translate,
// and only bending energy counts (K = sum k_An, with 3/4 on the pinned AC).
// That is our model (a): A's translations restrained, Euler-Bernoulli. Model
// (b) is Code_Aster's own POU_D_T posing — A free to move, axial and shear
// flexibility on — whose 0.14% shift from the closed form the note tabulates
// as "% différence"; we reproduce Aster's computed value, which says the
// difference is the idealisation and not either code.
// ===========================================================================
void ssll10() {
  const char* C = "Aster SSLL10";
  const double E = 2.0e11;
  const double hAB = 0.04, hAD = 0.01, hAC = 0.01, hAE = 0.02;
  const double F = -1.0e5, p = -1.0e3;
  const double lAB = 4.0, lAD = 1.0, lAC = 1.0, lAE = 2.0;

  // The closed form, §2.1, evaluated from the printed formulas.
  auto I = [](double h) { return std::pow(h, 4) / 12.0; };
  const double kB = E * I(hAB) / lAB, kD = E * I(hAD) / lAD,
               kCc = E * I(hAC) / lAC, kE = E * I(hAE) / lAE;
  const double K = kB + kD + kE + 0.75 * kCc;
  const double C1 = std::fabs(F) * lAD / 8.0 - std::fabs(p) * lAB * lAB / 12.0;
  const double thetaCF = C1 / (4.0 * K);
  const double MAB = std::fabs(p) * lAB * lAB / 12.0 + kB / K * C1;
  const double MAD = -std::fabs(F) * lAD / 8.0 + kD / K * C1;
  const double MAE = kE / K * C1;
  const double MAC = 0.75 * kCc / K * C1;

  // The closed form and the note's printed table must agree with each other
  // before either is used against us. Signs: the note tabulates MAB, MAC, MAE
  // negative and MAD positive (Aster's MFZ at A); the formulas give
  // magnitudes, so the comparison is on magnitudes.
  //
  // FINDING: two of the five printed figures are TRUNCATED, not rounded. The
  // closed form gives theta = 0.22711864..., printed 0.227118 (rounding gives
  // 0.227119), and M_AB = 11023.7288..., printed 11023.72 (rounding gives
  // 11023.73). The other three round correctly. So the printed-precision bar
  // for those two is the truncation interval [printed, printed + 1 unit), and
  // that is what is asserted — against the closed form here, and against
  // loadpath below.
  auto truncatesTo = [](double v, double printed, double unit) {
    return v >= printed && v < printed + unit;
  };
  lptest::check_true(truncatesTo(thetaCF, 0.227118, 1e-6),
                     "SSLL10 printed rotation is the closed form truncated to 6 places");
  lptest::check_true(std::fabs(thetaCF - 0.227118) > 0.5e-6,
                     "SSLL10 printed rotation is NOT the closed form rounded");
  lptest::check_true(truncatesTo(MAB, 11023.72, 0.01),
                     "SSLL10 printed M_AB is the closed form truncated to 2 places");
  lptest::check_true(std::fabs(MAB - 11023.72) > 0.005,
                     "SSLL10 printed M_AB is NOT the closed form rounded");
  lptest::check_near(MAC, 113.559, 0.0005, "SSLL10 closed form reproduces printed M_AC");
  lptest::check_near(-MAD, 12348.588, 0.0005, "SSLL10 closed form reproduces printed M_AD");
  lptest::check_near(MAE, 1211.2994, 0.00005, "SSLL10 closed form reproduces printed M_AE");

  auto build = [&](bool asterPosing, int plane) {
    // plane 1: the note's own x-y plane. plane 2: the same frame laid in
    // global X-Z (y -> z), so the sign-flipped x-z element block is driven.
    Model m;
    const int ty = plane == 1 ? 1 : 2;  // the transverse global DOF
    auto node = [&](NodeId id, double x, double y) {
      if (plane == 1)
        m.nodes.push_back(Node{id, x, y, 0.0});
      else
        m.nodes.push_back(Node{id, x, 0.0, y});
    };
    node(1, 0.0, 0.0);   // A
    node(2, 4.0, 0.0);   // B
    node(3, -0.5, 0.0);  // G
    node(4, 0.0, 1.0);   // C
    node(5, -1.0, 0.0);  // D
    node(6, 0.0, -2.0);  // E
    const double hs[4] = {hAB, hAD, hAC, hAE};
    for (int i = 0; i < 4; ++i) {
      Section s;
      s.id = i + 1;
      s.A = hs[i] * hs[i];
      s.Iy = s.Iz = I(hs[i]);
      s.J = 0.1406 * std::pow(hs[i], 4);  // square, out of plane: never loaded
      if (asterPosing) s.Asy = s.Asz = s.A / 1.2;  // Aster RECTANGLE: k = 5/6
      m.sections.push_back(s);
    }
    Material mat;
    mat.id = 1;
    mat.E = E;
    mat.nu = 0.0;  // the deck's NU = 0
    m.materials = {mat};
    addMember(m, 1, 1, 2, 1, 1);  // AB
    addMember(m, 2, 1, 3, 2, 1);  // AG
    addMember(m, 3, 3, 5, 2, 1);  // GD
    addMember(m, 4, 1, 4, 3, 1);  // AC
    addMember(m, 5, 1, 6, 4, 1);  // AE
    // Pin every member's local frame so the in-plane bending block is known:
    // in X-Y local y is out of plane, so bending runs through the x-z block
    // (theta_y, the By flip); in X-Z a quarter roll puts local z out of plane,
    // so bending runs through the x-y block. Both blocks get driven.
    for (Member& mem : m.members) {
      if (plane == 1) {
        mem.refVector = std::array<double, 3>{0.0, 0.0, 1.0};
      } else {
        mem.refVector = std::array<double, 3>{0.0, -1.0, 0.0};
        mem.roll = std::acos(0.0);
      }
    }
    // Plane problem: out-of-plane translation and the two out-of-plane
    // rotations restrained everywhere (the deck's DZ = DRX = DRY = 0).
    const int out = plane == 1 ? 2 : 1;
    const int rIn = plane == 1 ? 5 : 4;   // in-plane rotation DOF
    const int rOut = plane == 1 ? 4 : 5;
    for (const Node& n : m.nodes) fix(m, n.id, {out, 3, rOut});
    for (NodeId n : {2, 5, 6}) fix(m, n, {0, ty, rIn});
    fix(m, 4, {0, ty});
    if (!asterPosing) fix(m, 1, {0, ty});
    NodalLoad g{3, 0, 0, 0, 0, 0, 0};
    (plane == 1 ? g.Fy : g.Fz) = F;
    m.loads.push_back(g);
    MemberLoad ml;
    ml.member = 1;
    (plane == 1 ? ml.wy : ml.wz) = p;
    m.memberLoads.push_back(ml);
    return m;
  };

  // Aster's MFZ at A is the internal bending moment at the member's start,
  // which is minus the end moment acting ON the element there, taken about the
  // note's +z axis. That axis is global +Z when the note's x-y plane is laid
  // in global X-Y, and global -Y when it is laid in X-Z (x -> X, y -> Z keeps
  // the frame right-handed only with z -> -Y). The end moment is resolved into
  // global components through the member's own triad, so no per-plane index or
  // sign is hand-picked.
  auto mfzAtStart = [](const Model& m, const Result& r, MemberId id, const Vec3& zNote) {
    const Member* mem = nullptr;
    for (const Member& x : m.members)
      if (x.id == id) mem = &x;
    const Node* ni = nullptr;
    const Node* nj = nullptr;
    for (const Node& n : m.nodes) {
      if (n.id == mem->fromNode) ni = &n;
      if (n.id == mem->toNode) nj = &n;
    }
    const Mat3 R = directionCosines({ni->x, ni->y, ni->z}, {nj->x, nj->y, nj->z},
                                    mem->refVector->data(),
                                    mem->roll.has_value() ? &*mem->roll : nullptr);
    const Vector& f = mf(r, id).fLocal;
    Vec3 mg = {0.0, 0.0, 0.0};
    for (int k = 0; k < 3; ++k)
      for (int c = 0; c < 3; ++c) mg[c] += f[3 + k] * R[k][c];
    return -vdot(mg, zNote);
  };

  for (int plane : {1, 2}) {
    const std::string pl = plane == 1 ? " [X-Y]" : " [X-Z]";
    const int rIn = plane == 1 ? 5 : 4;
    // In global X-Z the note's +z is global -Y, so theta_note = -theta_y.
    const double sgn = plane == 1 ? 1.0 : -1.0;
    const Vec3 zNote = plane == 1 ? Vec3{0.0, 0.0, 1.0} : Vec3{0.0, -1.0, 0.0};

    // (a) The reference's own idealisation.
    Model m = build(false, plane);
    Result r = solve(m);
    const double th = sgn * disp(m, r, 1, rIn);
    cmp(C, "theta_A [rad] vs closed form" + pl, th, thetaCF, 1e-9, "identical idealisation");
    g_rows.push_back(Row{C, "theta_A [rad] vs printed (truncated)" + pl, th, 0.227118,
                         "truncation, [p, p+1e-6)"});
    lptest::check_true(truncatesTo(th, 0.227118, 1e-6),
                       "SSLL10 theta_A truncates to the printed figure" + pl);
    // Member-end moment at A, in the note's MFZ sense: the internal moment
    // at the member's start node, which is minus the end force on the element.
    // Every member here starts at A, so one rule covers all four.
    auto mA = [&](MemberId id) { return mfzAtStart(m, r, id, zNote); };
    cmp(C, "M_AB [N m] vs closed form" + pl, mA(1), -MAB, 1e-9, "identical idealisation");
    cmp(C, "M_AC [N m] vs closed form" + pl, mA(4), -MAC, 1e-9, "identical idealisation");
    cmp(C, "M_AD [N m] vs closed form" + pl, mA(2), -MAD, 1e-9, "identical idealisation");
    cmp(C, "M_AE [N m] vs closed form" + pl, mA(5), -MAE, 1e-9, "identical idealisation");
    g_rows.push_back(Row{C, "M_AB [N m] vs printed (truncated)" + pl, mA(1), -11023.72,
                         "truncation, (p-0.01, p]"});
    lptest::check_true(truncatesTo(-mA(1), 11023.72, 0.01),
                       "SSLL10 M_AB truncates to the printed figure" + pl);
    cmpPrinted(C, "M_AC [N m] vs printed" + pl, mA(4), -113.559, 0.001);
    cmpPrinted(C, "M_AD [N m] vs printed" + pl, mA(2), 12348.588, 0.001);
    cmpPrinted(C, "M_AE [N m] vs printed" + pl, mA(5), -1211.2994, 0.0001);

    // (b) Code_Aster's POU_D_T posing: A free, axial and shear flexible.
    Model ma = build(true, plane);
    Result ra = solve(ma);
    auto mAa = [&](MemberId id) { return mfzAtStart(ma, ra, id, zNote); };
    cmp(C, "theta_A, Aster posing, vs VALE_CALC" + pl, sgn * disp(ma, ra, 1, rIn),
        0.227441498, 1e-8, "code-to-code");
    cmp(C, "M_AB, Aster posing, vs VALE_CALC" + pl, mAa(1), -1.10209874e04, 1e-8, "code-to-code");
    cmp(C, "M_AC, Aster posing, vs VALE_CALC" + pl, mAa(4), -113.717904875, 1e-8, "code-to-code");
    cmp(C, "M_AD, Aster posing, vs VALE_CALC" + pl, mAa(2), 1.23474765e04, 1e-8, "code-to-code");
    cmp(C, "M_AE, Aster posing, vs VALE_CALC" + pl, mAa(5), -1.21277121e03, 1e-8, "code-to-code");
  }
}

// ===========================================================================
// SSLL12 — pin-jointed plane truss under three actions, V3.01.012. Strength:
// the note calls its reference analytical (Laredo, "Résistance des
// matériaux", Dunod 1970, p. 579, by the method of sections); the deck tags
// the same numbers REFERENCE="NON_DEFINI". Treated as REFE here, for the
// reason shown below.
//
//   Ten nodes, seventeen bars (coordinates and connectivity from
//   ssll12a.mail, transcribed as numbers). A1 = 1.41e-3 m^2 on eight bars;
//   the other nine are square tubes, h = 0.2, t = 3.58942e-3 m, A2 =
//   h^2 - (h - 2t)^2 = 2.82e-3 m^2. E = 2.1e11 Pa, alpha = 1e-5 /K.
//   A pinned; B on a roller (v = 0); C on a roller whose surface is inclined
//   at 30 degrees (LIAISON_OBLIQUE, ANGL_NAUT = 30: v' = 0 in a frame rotated
//   30 degrees about z). This is what needs the skew support of
//   support_frame.hpp: a stiff link bar was tried first and its conditioning
//   error reached 1e-7 at the best link stiffness before falling apart.
//   Load cases: (1) +30 K on every bar; (2) F_E = -150 kN, F_F = -100 kN;
//   (3) settlements v_A = -0.02, v_B = -0.03, v'_C = -0.015 m; (4) all three.
// ===========================================================================
void ssll12() {
  const char* C = "Aster SSLL12";
  const double xy[10][2] = {{0, 0}, {0, 4}, {5, 0}, {10, 4}, {15, 0},
                            {20, -4}, {20, 4}, {30, 4}, {35, 0}, {25, 0}};
  // A=1 N01=2 N02=3 E=4 N03=5 B=6 N04=7 F=8 C=9 D=10
  const int bars[17][2] = {{1, 2}, {1, 3}, {2, 3},  {2, 4},  {3, 4},  {3, 5},
                           {4, 5}, {4, 7}, {5, 7},  {5, 6},  {6, 7},  {6, 10},
                           {7, 10}, {7, 8}, {10, 8}, {10, 9}, {8, 9}};
  const bool areaA1[17] = {1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0, 1};
  const double t = 3.58942e-3, h = 0.2;
  const double A2 = h * h - (h - 2.0 * t) * (h - 2.0 * t);
  const double c30 = std::sqrt(3.0) / 2.0, s30 = 0.5;

  // Code_Aster VALE_CALC, all 17 bars, per load case (EFGE_ELNO N) — the
  // code-to-code check of the posing — and the published reference for the
  // three bars and one displacement the note tabulates.
  const double calc[4][17] = {
      {-4.78250321e03, -3.68157269e03, 7.65574055e03, -5.97812901e03, -7.65574055e03,
       8.27468534e03, 7.65574055e03, -1.79343870e04, 5.29838382e03, 1.29541244e04,
       -5.02558053e03, 1.29541244e04, 2.74647031e03, -1.59416774e04, 1.02076541e04,
       4.28926599e03, -1.02076541e04},
      {-5.19378568e04, -2.07367718e04, 8.31411374e04, -6.49223210e04, -8.31411374e04,
       1.09107870e05, -1.56976021e05, -7.26696304e03, 6.98631248e04, -8.71128967e04,
       -5.33070105e04, -8.71128967e04, 1.54697280e04, 3.52071440e04, -1.02582625e05,
       2.41596562e04, -5.74954813e04},
      {-2.43574340e04, -1.87503614e04, 3.89909190e04, -3.04467925e04, -3.89909190e04,
       4.21432236e04, 3.89909190e04, -9.13403775e04, 2.69848296e04, 6.59757486e04,
       -2.55954342e04, 6.59757486e04, 1.39878566e04, -8.11914466e04, 5.19878920e04,
       2.18453619e04, -5.19878920e04},
      {-8.10777940e04, -4.31687060e04, 1.29787797e05, -1.01347243e05, -1.29787797e05,
       1.59525779e05, -1.10329362e05, -1.16541728e05, 1.02146338e05, -8.18302366e03,
       -8.39280253e04, -8.18302366e03, 3.22040549e04, -6.19259800e04, -4.03870786e04,
       5.02942841e04, -1.19691027e05}};
  // Published reference (V3.01.012 §3.3), bars M10, M16, M17.
  const double ref[4][3] = {{12946.0, 4285.2, -10189.0},
                            {-87137.0, 24158.0, -57524.0},
                            {65979.1, 21839.1, -51925.6},
                            {-8211.2, 50282.0, -1.1964e5}};
  const char* caseName[4] = {"thermal", "forces", "settlements", "all three"};

  auto build = [&](int lc) {
    Model m;
    for (int i = 0; i < 10; ++i) m.nodes.push_back(Node{i + 1, xy[i][0], xy[i][1], 0.0});
    Section s1, s2;
    s1.id = 1;
    s1.A = 1.41e-3;
    s2.id = 2;
    s2.A = A2;
    m.sections = {s1, s2};
    Material mat;
    mat.id = 1;
    mat.E = 2.1e11;
    mat.nu = 0.3;
    mat.alpha = 1.0e-5;
    m.materials = {mat};
    for (int k = 0; k < 17; ++k)
      addMember(m, k + 1, bars[k][0], bars[k][1], areaA1[k] ? 1 : 2, 1);
    // A bar truss: no bending anywhere, so every rotation is restrained, and
    // the plane problem restrains u_z.
    for (int n = 1; n <= 9; ++n)
      if (n != 9) fix(m, n, {2, 3, 4, 5});
    fix(m, 10, {2, 3, 4, 5});
    const bool therm = lc == 0 || lc == 3, force = lc == 1 || lc == 3,
               settle = lc == 2 || lc == 3;
    fix(m, 1, {0});
    prescribe(m, 1, 1, settle ? -0.020 : 0.0);
    prescribe(m, 6, 1, settle ? -0.030 : 0.0);
    // C: skew frame rotated 30 degrees about z; v' fixed, u' free.
    BoundaryCondition bc;
    bc.node = 9;
    bc.frame = std::array<std::array<double, 3>, 3>{
        {{c30, s30, 0.0}, {-s30, c30, 0.0}, {0.0, 0.0, 1.0}}};
    bc.fixed = {false, true, true, true, true, true};
    bc.prescribed[1] = settle ? -0.015 : 0.0;
    m.bcs.push_back(bc);
    if (force) {
      m.loads.push_back(NodalLoad{4, 0.0, -150.0e3, 0.0, 0.0, 0.0, 0.0});
      m.loads.push_back(NodalLoad{8, 0.0, -100.0e3, 0.0, 0.0, 0.0, 0.0});
    }
    if (therm)
      for (int k = 1; k <= 17; ++k) m.memberStrains.push_back(MemberStrain{k, 0.0, 30.0, 0.0, 0.0});
    return m;
  };

  Result res[4];
  for (int lc = 0; lc < 4; ++lc) {
    Model m = build(lc);
    res[lc] = solve(m);
    const std::string cn = std::string(" [") + caseName[lc] + "]";
    for (int k = 0; k < 17; ++k) {
      char q[32];
      std::snprintf(q, sizeof q, "N(M%02d) vs VALE_CALC", k + 1);
      // Only the three tabulated bars go in the printed table; all 17 assert.
      if (k == 9 || k == 15 || k == 16)
        cmp(C, std::string(q) + cn, mf(res[lc], k + 1).axialTension, calc[lc][k], 1e-8,
            "code-to-code");
      else
        lptest::check_rel(mf(res[lc], k + 1).axialTension, calc[lc][k], 1e-8,
                          std::string("SSLL12 ") + q + cn);
    }
    if (lc == 1) {
      cmp(C, "v(E) [m] vs VALE_CALC [forces]", disp(m, res[lc], 4, 1), -0.010580049399825,
          1e-8, "code-to-code");
    }
    // The skew constraint itself: displacement of C along the inclined normal.
    const double vC = -s30 * disp(m, res[lc], 9, 0) + c30 * disp(m, res[lc], 9, 1);
    lptest::check_near(vC, (lc >= 2) ? -0.015 : 0.0, 1e-15,
                       "SSLL12 C stays on its inclined surface" + cn);
  }

  // Against the published reference. These figures do NOT satisfy nodal
  // equilibrium among themselves: at node D, bars M12, M13, M15, M16 carry the
  // printed forces below, and their resultant should vanish (no load at D).
  // It misses by about 2e-3 of the largest bar force there, in every load
  // case. loadpath's and Code_Aster's forces close it to round-off. So the
  // reference was carried by hand with about three-figure arithmetic, and no
  // posing of this truss can reproduce it to its printed five figures. The bar
  // used against it is Code_Aster's own declared PRECISION (5e-3), labelled as
  // that, and the inconsistency is asserted so it cannot quietly go away.
  {
    // Printed reference forces at D, case 2 (forces): M12, M13, M15, M16.
    const double nD[4] = {-87137.0, 15340.0, -102480.0, 24158.0};
    const int oth[4] = {6, 7, 8, 9};  // B, N04, F, C (1-based node)
    double fx = 0.0, fy = 0.0, big = 0.0;
    for (int i = 0; i < 4; ++i) {
      const double dx = xy[oth[i] - 1][0] - 25.0, dy = xy[oth[i] - 1][1] - 0.0;
      const double L = std::hypot(dx, dy);
      fx += nD[i] * dx / L;
      fy += nD[i] * dy / L;
      big = std::max(big, std::fabs(nD[i]));
    }
    const double resid = std::hypot(fx, fy) / big;
    std::printf("  SSLL12 published reference, node D, forces case: equilibrium "
                "residual %.4g N (%.2e of the largest bar)\n",
                std::hypot(fx, fy), resid);
    lptest::check_true(resid > 1.0e-3,
                       "SSLL12 the published reference really is out of equilibrium at D");
    // Ours at the same node closes.
    double gx = 0.0, gy = 0.0;
    const int idx[4] = {11, 12, 14, 15};  // M12, M13, M15, M16 (0-based)
    for (int i = 0; i < 4; ++i) {
      const double dx = xy[oth[i] - 1][0] - 25.0, dy = xy[oth[i] - 1][1] - 0.0;
      const double L = std::hypot(dx, dy);
      gx += mf(res[1], idx[i] + 1).axialTension * dx / L;
      gy += mf(res[1], idx[i] + 1).axialTension * dy / L;
    }
    lptest::check_near(std::hypot(gx, gy), 0.0, 1e-9 * big,
                       "SSLL12 loadpath's forces close equilibrium at D");
  }
  const int tab[3] = {10, 16, 17};
  for (int lc = 0; lc < 4; ++lc)
    for (int i = 0; i < 3; ++i) {
      char q[48];
      std::snprintf(q, sizeof q, "N(M%02d) vs reference [%s]", tab[i], caseName[lc]);
      cmp(C, q, mf(res[lc], tab[i]).axialTension, ref[lc][i], 5.0e-3,
          "Aster PRECISION 5e-3");
    }
  {
    Model m = build(1);
    cmp(C, "v(E) [m] vs reference [forces]", disp(m, res[1], 4, 1), -1.0566e-2, 5.0e-3,
        "Aster PRECISION 5e-3");
  }
}

// ===========================================================================
// SSLL100 modelisation B — a symmetric plane frame with a bend, V3.01.100.
// Strength REFE: the reference is another code's validation file (EDF's POUX,
// fiche STA.MPACO/B, 1988), "solution numérique fonction de la
// discrétisation" in the note's own words. The current note carries only
// modelisation B; the modelisation A named in docs/TODO.md is no longer
// published.
//
//   In the y-z plane: A(-2,-2), B(0,0), C(2,2), D(4, 2 sqrt 2), E(6,2),
//   F(8,0), G(10,-2) [m]. B-C and E-F straight, one element each; the bend C-D-E
//   is a circular arc of centre (4,0), radius 2 sqrt 2, as 2 x 20 straight
//   elements whose nodes sit at y = 2.0, 2.1, ..., 6.0 (ssll100b.mmed; the z
//   values are transcribed as stored, rounded to about nine figures).
//   A-B and F-G are translational springs, k = 1e5 N/m along and across the
//   member in the plane, no rotational stiffness (DIS_T, K_T_D_L). Posed here
//   as a member clamped at A with its far-end in-plane rotation released, so
//   it delivers exactly a translational spring of EA/L along and 3EI/L^3
//   across at B, and nothing in rotation.
//   Tube 0.04 / 0.01 m: A = 1.1780973e-3 m^2, I = 1.25172834e-7 m^4,
//   J = 2.50345668e-7 m^4, Timoshenko shear coefficient 1.3096094
//   (As = A / 1.3096094). E = 2.1e11 Pa, nu = 0.3, rho = 7800, alpha = 1e-6.
//   (1) F_z = -1000 N at C and E; (2) A and G displaced (v, w) = (1, 1) and
//   (-1, 1) m; (3) +100 K on the beams; (4) self weight, g = 9.81.
// ===========================================================================
void ssll100() {
  const char* C = "Aster SSLL100";
  // Arc z values at y = 2.1 .. 3.9 (and mirrored), as stored in the mesh.
  const double zArc[19] = {2.09523268, 2.18174242, 2.26053091, 2.33238076, 2.39791576,
                           2.45764115, 2.51197134, 2.5612497,  2.60576284, 2.64575131,
                           2.68141754, 2.712932,   2.7404379,  2.764055,   2.7838822,
                           2.8,        2.8124722,  2.8213472,  2.8266588};
  const double zD = 2.828427;
  // D11 is stored as 2.6457513 (C11 as 2.64575131): transcribed as found.
  const double zD11 = 2.6457513;

  const double Ab = 0.11780973e-2, Ib = 0.125172834e-6, Jb = 0.250345668e-6;
  const double shearK = 1.3096094;
  const double E = 2.1e11, rho = 7800.0, g = 9.81;
  const double kSpring = 1.0e5;

  // nArc = elements per half of the bend; 20 is the published mesh with its
  // stored coordinates, anything else a refinement on the exact circle with
  // the same equal-y spacing.
  auto build = [&](int lc, int nArc) {
    Model m;
    // Node ids: A=1, B=2, C=3, arc C2..C20 = 4..22, D=23, D2..D20 = 24..42,
    // E=43, F=44, G=45 — the mesh's own order. Plane y-z, x out of plane.
    auto node = [&](NodeId id, double y, double z) {
      m.nodes.push_back(Node{id, 0.0, y, z});
    };
    node(1, -2.0, -2.0);
    node(2, 0.0, 0.0);
    node(3, 2.0, 2.0);
    if (nArc == 20) {
      for (int i = 0; i < 19; ++i) node(4 + i, 2.1 + 0.1 * i, zArc[i]);
      node(23, 4.0, zD);
      for (int i = 0; i < 19; ++i)
        node(24 + i, 4.1 + 0.1 * i, i == 9 ? zD11 : zArc[18 - i]);
    } else {
      for (int k = 1; k < 2 * nArc; ++k) {
        const double y = 2.0 + 2.0 * k / nArc;
        node(3 + k, y, std::sqrt(8.0 - (y - 4.0) * (y - 4.0)));
      }
    }
    const NodeId nE = 3 + 2 * nArc, nF = nE + 1, nG = nE + 2;
    node(nE, 6.0, 2.0);
    node(nF, 8.0, 0.0);
    node(nG, 10.0, -2.0);

    const double Ls = 2.0 * std::sqrt(2.0);
    Section beam, spring;
    beam.id = 1;
    beam.A = Ab;
    beam.Iy = beam.Iz = Ib;
    beam.J = Jb;
    beam.Asy = beam.Asz = Ab / shearK;
    spring.id = 2;
    spring.A = kSpring * Ls / E;                       // EA/L = k
    spring.Iy = kSpring * Ls * Ls * Ls / (3.0 * E);    // 3EI/L^3 = k
    spring.Iz = spring.Iy;
    spring.J = spring.Iy;
    Material mb;
    mb.id = 1;
    mb.E = E;
    mb.nu = 0.3;
    mb.alpha = 1.0e-6;
    Material ms = mb;
    ms.id = 2;
    ms.alpha = 0.0;  // the springs carry no thermal strain
    m.sections = {beam, spring};
    m.materials = {mb, ms};

    MemberId id = 1;
    // Springs first (AB, FG), local y = global -X as in the deck, so the
    // in-plane transverse direction is local z and the released rotation is
    // about local y.
    auto springMember = [&](NodeId from, NodeId to) {
      Member mem;
      mem.id = id++;
      mem.fromNode = from;
      mem.toNode = to;
      mem.section = 2;
      mem.material = 2;
      mem.refVector = std::array<double, 3>{-1.0, 0.0, 0.0};
      EndSprings rel;
      rel.kry = 0.0;  // in-plane rotation released at the beam end
      MemberJoint j;
      j.end2 = rel;
      mem.joint = j;
      m.members.push_back(mem);
    };
    springMember(1, 2);   // A -> B
    springMember(nG, nF);  // G -> F
    for (NodeId n = 2; n < nF; ++n) addMember(m, id++, n, n + 1, 1, 1);

    // NPOUTRE: DX = DRY = DRZ = 0 on every beam node; A and G fully held.
    for (NodeId n = 2; n <= nF; ++n) fix(m, n, {0, 4, 5});
    for (NodeId n : {NodeId{1}, nG}) fix(m, n, {0, 1, 2, 3, 4, 5});
    if (lc == 1) {
      prescribe(m, 1, 1, 1.0);
      prescribe(m, 1, 2, 1.0);
      prescribe(m, nG, 1, -1.0);
      prescribe(m, nG, 2, 1.0);
    }
    if (lc == 0) {
      m.loads.push_back(NodalLoad{3, 0.0, 0.0, -1000.0, 0.0, 0.0, 0.0});
      m.loads.push_back(NodalLoad{nE, 0.0, 0.0, -1000.0, 0.0, 0.0, 0.0});
    }
    if (lc == 2)
      for (const Member& mem : m.members)
        if (mem.material == 1) m.memberStrains.push_back(MemberStrain{mem.id, 0.0, 100.0, 0.0, 0.0});
    if (lc == 3)
      for (const Member& mem : m.members)
        if (mem.material == 1) {
          MemberLoad ml;
          ml.member = mem.id;
          ml.wz = -rho * Ab * g;  // per unit member length, global -Z
          m.memberLoads.push_back(ml);
        }
    return m;
  };

  // {node, dof(1=v,2=w), VALE_CALC, VALE_REFE, Aster PRECISION} per case.
  struct Q {
    NodeId n;
    int d;
    const char* name;
    double calc, refe, prec;
  };
  const char* caseName[4] = {"nodal forces", "settlements", "thermal", "self weight"};
  const std::vector<std::vector<Q>> qs = {
      {{2, 1, "v_B", -8.1209431296278e-03, -8.120e-3, 1e-3},
       {2, 2, "w_B", -9.9999999999261e-03, -1.000e-2, 1e-3},
       {3, 1, "v_C", 7.3863101419738e-03, 7.389e-3, 1e-3},
       {3, 2, "w_C", -0.025527970198516, -2.553e-2, 1e-3},
       {44, 1, "v_F", 8.1209431296163e-03, 8.120e-3, 1e-3}},
      {{2, 1, "v_B", 0.98584710908609, 0.9858, 1e-3},
       {2, 2, "w_B", 0.99999999999259, 1.000, 1e-3},
       {3, 1, "v_C", 0.17373661571033, 0.1738, 1e-3},
       {3, 2, "w_C", 1.8120943129518, 1.812, 1e-3}},
      {{2, 1, "v_B", -5.6611563663398e-06, -5.660e-6, 1e-3},
       {3, 1, "v_C", -1.3050535372887e-04, -1.305e-4, 1e-3},
       {3, 2, "w_C", 5.2483772519294e-04, 5.248e-4, 1e-3}},
      {{2, 1, "v_B", -3.11448681e-03, -3.111e-3, 5e-3},
       {2, 2, "w_B", -4.55210405e-03, -4.552e-3, 5e-3},
       {3, 1, "v_C", 1.14092460e-03, 1.180e-3, 5e-2},
       {3, 2, "w_C", -8.81482287e-03, -8.850e-3, 5e-3}}};

  for (int lc = 0; lc < 4; ++lc) {
    Model m = build(lc, 20);
    Result r = solve(m);
    const std::string cn = std::string(" [") + caseName[lc] + "]";
    for (const Q& q : qs[static_cast<std::size_t>(lc)]) {
      const double ours = disp(m, r, q.n, q.d);
      // VALE_CALC for the self-weight case is printed to 9 figures, the rest
      // to 14; the code-to-code bar is 1e-8 either way.
      cmp(C, std::string(q.name) + " vs VALE_CALC" + cn, ours, q.calc, 1e-8, "code-to-code");
      char bar[40];
      std::snprintf(bar, sizeof bar, "Aster PRECISION %.0e", q.prec);
      cmp(C, std::string(q.name) + " vs POUX reference" + cn, ours, q.refe, q.prec, bar);
    }
    // Symmetry about y = 4: v antisymmetric, w symmetric, at C and E.
    lptest::check_rel(disp(m, r, 43, 1), -disp(m, r, 3, 1), 1e-6,
                      "SSLL100 symmetry v_E = -v_C" + cn);
    lptest::check_rel(disp(m, r, 43, 2), disp(m, r, 3, 2), 1e-6,
                      "SSLL100 symmetry w_E = w_C" + cn);
  }

  // The self-weight v_C sits 3.3% from POUX, and the note attributes that to
  // the straight-element discretisation of the bend. It is not: refining the
  // bend fourfold on the exact circle moves v_C by 0.1% (2x320 moves it a
  // further 0.006%), and the converged value is still 3.2% short of POUX. A
  // curved element would converge to that same limit, so the gap is some
  // other difference between POUX's posing and this one, which we could not
  // determine. It is recorded, not explained away.
  //
  // A second, smaller discrepancy in the note: its §3.3 table labels the
  // fourth quantity of each case "D, w_D", but the deck tests node C, DZ, and
  // the numbers are C's (w_D under self weight is -6.65e-3, not -8.85e-3).
  // The deck is followed here.
  {
    Model m80 = build(3, 80);
    Result r80 = solve(m80);
    const double v20 = 1.14092460e-03, v80 = disp(m80, r80, 3, 1);
    std::printf("  SSLL100 self weight v_C: 2x20 %.7e, 2x80 %.7e, POUX %.4e"
                " (refined still %.2f%% short)\n",
                v20, v80, 1.180e-3, 100.0 * (1.0 - v80 / 1.180e-3));
    lptest::check_true(std::fabs(v80 / v20 - 1.0) < 2e-3,
                       "SSLL100 refining the bend moves self-weight v_C by under 0.2%");
    lptest::check_true(1.0 - v80 / 1.180e-3 > 0.03,
                       "SSLL100 the refined bend is still over 3% from POUX");
  }
}

}  // namespace

int main() {
  ssll10();
  ssll12();
  ssll100();
  printTable();
  return lptest::finish("test_reference_aster_ssll");
}
