// test_joint_block — coupled 6x6 joint compliance (EndSprings::block,
// joint_condensation.hpp).
//
// The independent witness is the other choice of unknown. joint_condensation
// eliminates the spring EXTENSION; here the beam's own end DOFs are carried as
// extra unknowns of an augmented system, the spring block joins node to beam
// end, and the beam DOFs are eliminated by a plain Schur complement. The two
// are the same element in exact arithmetic and share no code beyond the base
// beam stiffness.
//
//   (A) a diagonal block is the six scalar rates, to the bit;
//   (B) a dense random SPD block at end 1, at end 2 and at both ends, with
//       and without a span load: stiffness and load vector against the
//       augmented system;
//   (C) a cantilever whose root joint couples bending about local y to local
//       z: a tip moment about local y alone turns the tip about local z too,
//       by exactly (Rb^-1)_zy M, with the beam's own M L / E Iy on top;
//   (D) refusals: an asymmetric block, an indefinite one, a negative
//       diagonal, a block beside a scalar rate, and a YAML block that is not
//       6 x 6; the block round-trips through YAML and solves the same;
//   (E) the payoff sweep's rate scaling scales a block too.
//
// DEMONSTRATED FAILING (2026-10-18): with only the block's diagonal added to
// k[P,P], 8 failures: the 6 (B) rows and both (C) rows; with the definiteness
// check disabled, (D)'s indefinite refusal; with the serializer dropping the
// block, (D)'s 2 round-trip rows; with scaleJoint leaving the block alone,
// (E). With the block transposed on its way into the 12 x 12 nothing fails,
// as it must not for a symmetric block; (D)'s asymmetric refusal is what
// guards the input.
//
// @design 2026-10-18 — coupled joint compliance (docs/TODO.md §2).

#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string>

#include "loadpath/beam_element.hpp"
#include "loadpath/joint_condensation.hpp"
#include "loadpath/joint_payoff.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/span_load.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

using Block = std::array<std::array<double, 6>, 6>;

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

// A random SPD block with the units of a joint: translations ~1e5 N/mm,
// rotations ~1e9 N.mm/rad, and coupling between every pair. B = D C D with C a
// random correlation-like SPD matrix and D the unit scales.
Block randomBlock(std::mt19937& rng) {
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  Matrix G(6, 6, 0.0);
  for (std::size_t r = 0; r < 6; ++r)
    for (std::size_t c = 0; c < 6; ++c) G(r, c) = u(rng);
  Matrix C = G * G.transpose();
  for (std::size_t r = 0; r < 6; ++r) C(r, r) += 1.0;
  const double D[6] = {3e2, 2e2, 2.5e2, 4e4, 3e4, 3.5e4};  // sqrt of the unit scales
  Block B{};
  for (std::size_t r = 0; r < 6; ++r)
    for (std::size_t c = 0; c < 6; ++c) B[r][c] = D[r] * C(r, c) * D[c];
  for (std::size_t r = 0; r < 6; ++r)
    for (std::size_t c = r + 1; c < 6; ++c) B[c][r] = B[r][c];
  return B;
}

// The augmented system: node DOFs [un1, un2], plus the beam's own end DOFs at
// each sprung end; eliminate the beam DOFs by Schur complement.
void augmented(const Matrix& kbb, const Vector& f, const Block* b1, const Block* b2,
               Matrix& kEff, Vector& fEff) {
  const std::size_t nb = (b1 ? 6 : 0) + (b2 ? 6 : 0), n = 12 + nb;
  Matrix K(n, n, 0.0);
  Vector F(n, 0.0);
  // Where each beam DOF lives in the augmented system.
  std::array<std::size_t, 12> beamAt{};
  std::size_t next = 12;
  for (std::size_t d = 0; d < 6; ++d) beamAt[d] = b1 ? next + d : d;
  if (b1) next += 6;
  for (std::size_t d = 0; d < 6; ++d) beamAt[6 + d] = b2 ? next + d : 6 + d;
  for (std::size_t r = 0; r < 12; ++r) {
    F[beamAt[r]] += f[r];
    for (std::size_t c = 0; c < 12; ++c) K(beamAt[r], beamAt[c]) += kbb(r, c);
  }
  auto spring = [&](const Block& B, std::size_t node0, std::size_t beam0) {
    for (std::size_t r = 0; r < 6; ++r)
      for (std::size_t c = 0; c < 6; ++c) {
        K(node0 + r, node0 + c) += B[r][c];
        K(beam0 + r, beam0 + c) += B[r][c];
        K(node0 + r, beam0 + c) -= B[r][c];
        K(beam0 + r, node0 + c) -= B[r][c];
      }
  };
  if (b1) spring(*b1, 0, beamAt[0]);
  if (b2) spring(*b2, 6, beamAt[6]);
  Matrix Kbb(nb, nb, 0.0);
  for (std::size_t r = 0; r < nb; ++r)
    for (std::size_t c = 0; c < nb; ++c) Kbb(r, c) = K(12 + r, 12 + c);
  LDLT fac(Kbb);
  kEff = Matrix(12, 12, 0.0);
  fEff.assign(12, 0.0);
  Vector Fb(nb);
  for (std::size_t r = 0; r < nb; ++r) Fb[r] = F[12 + r];
  const Vector y = fac.solve(Fb);
  for (std::size_t c = 0; c < 12; ++c) {
    Vector col(nb);
    for (std::size_t r = 0; r < nb; ++r) col[r] = K(12 + r, c);
    const Vector x = fac.solve(col);
    for (std::size_t r = 0; r < 12; ++r) {
      double s = 0.0;
      for (std::size_t k = 0; k < nb; ++k) s += K(r, 12 + k) * x[k];
      kEff(r, c) = K(r, c) - s;
    }
  }
  for (std::size_t r = 0; r < 12; ++r) {
    double s = 0.0;
    for (std::size_t k = 0; k < nb; ++k) s += K(r, 12 + k) * y[k];
    fEff[r] = F[r] - s;
  }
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
  std::mt19937 rng(61018u);
  const ElementProps p{70000.0, 26300.0, 1200.0, 850.0, 1.9e6, 0.8e6, 1.1e6, 600.0, 420.0};
  const Matrix kbb = localStiffness(p);
  const Vector f = linearSpanLoadLocal(p, 150.0, 1000.0, {0.3, -1.1, 0.8}, {-0.2, 0.4, 1.7});

  // (A) diagonal block == scalar rates.
  {
    MemberJoint s, b;
    s.end1.ka = 8e5; s.end1.ksy = 3e5; s.end1.ksz = 2e5;
    s.end1.krx = 4e8; s.end1.kry = 6e8; s.end1.krz = 3e8;
    Block B{};
    B[0][0] = 8e5; B[1][1] = 3e5; B[2][2] = 2e5; B[3][3] = 4e8; B[4][4] = 6e8; B[5][5] = 3e8;
    b.end1.block = B;
    const CondensedElement cs = condenseEndSprings(kbb, p, s, f);
    const CondensedElement cb = condenseEndSprings(kbb, p, b, f);
    check_near(relDiffM(cb.k, cs.k), 0.0, 0.0, "(A) diagonal block stiffness == scalar rates");
    check_near(relDiffV(cb.fEq, cs.fEq), 0.0, 0.0, "(A) diagonal block load == scalar rates");
  }

  // (B) dense blocks against the augmented system.
  {
    const Block B1 = randomBlock(rng), B2 = randomBlock(rng);
    struct Case { const char* name; const Block* b1; const Block* b2; };
    const Case cases[3] = {{"end 1", &B1, nullptr}, {"end 2", nullptr, &B2}, {"both ends", &B1, &B2}};
    for (const Case& c : cases) {
      MemberJoint j;
      if (c.b1) j.end1.block = *c.b1;
      if (c.b2) j.end2.block = *c.b2;
      const CondensedElement ce = condenseEndSprings(kbb, p, j, f);
      Matrix kRef;
      Vector fRef;
      augmented(kbb, f, c.b1, c.b2, kRef, fRef);
      check_near(relDiffM(ce.k, kRef), 0.0, 1e-9,
                 std::string("(B) stiffness == augmented system, ") + c.name);
      check_near(relDiffV(ce.fEq, fRef), 0.0, 1e-9,
                 std::string("(B) span-load vector == augmented system, ") + c.name);
    }
  }

  // (C) bending coupling at the root of a cantilever.
  {
    const double L = 1500.0, E = 70000.0, Iy = 2.0e6, M = 4.0e6;
    const double a = 5e8, b = 3e8, cxy = 2e8;  // Rb = [[a, c], [c, b]] over (ry, rz)
    Model m;
    m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
    m.sections = {Section{0, 900.0, Iy, 1.2e6, 1.5e6, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = E; mat.nu = 0.33;
    m.materials = {mat};
    Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
    Block B{};
    B[0][0] = B[1][1] = B[2][2] = 1e12;  // translations and torsion all but rigid,
    B[3][3] = 1e15;                      // and uncoupled from bending
    B[4][4] = a; B[5][5] = b; B[4][5] = B[5][4] = cxy;
    MemberJoint j;
    j.end1.block = B;
    mem.joint = j;
    m.members = {mem};
    BoundaryCondition fix; fix.node = 0; fix.fixed = {true, true, true, true, true, true};
    m.bcs = {fix};
    // A moment about LOCAL y, written in global axes through the member's
    // own direction cosines (rows = local axes in global coordinates).
    const Mat3 R = directionCosines({0, 0, 0}, {L, 0, 0});
    NodalLoad ld;
    ld.node = 1;
    ld.Mx = M * R[1][0];
    ld.My = M * R[1][1];
    ld.Mz = M * R[1][2];
    m.loads = {ld};
    const Result r = solve(m);
    const Vec3 thG = {r.displacements[9], r.displacements[10], r.displacements[11]};
    const double thY = vdot(R[1], thG), thZ = vdot(R[2], thG);
    const double det = a * b - cxy * cxy;
    check_rel(thY, M * L / (E * Iy) + M * b / det, 1e-9,
              "(C) tip rotation about local y = ML/EIy + (Rb^-1)_yy M");
    check_rel(thZ, -M * cxy / det, 1e-9, "(C) coupled tip rotation about local z = (Rb^-1)_zy M");
  }

  // (D) refusals and YAML.
  {
    Block B = randomBlock(rng);
    MemberJoint j;
    Block asym = B;
    asym[1][4] *= 1.001;
    j.end1.block = asym;
    check_true(throwsWith([&] { condenseEndSprings(kbb, p, j); }, "not symmetric"),
               "(D) an asymmetric block is refused");
    Block indef = B;
    indef[4][5] = indef[5][4] = 1.5 * std::sqrt(B[4][4] * B[5][5]);
    j.end1.block = indef;
    check_true(throwsWith([&] { condenseEndSprings(kbb, p, j); }, "not positive semi-definite"),
               "(D) an indefinite block is refused");
    Block neg{};
    neg[0][0] = -1.0;
    j.end1.block = neg;
    check_true(throwsWith([&] { condenseEndSprings(kbb, p, j); }, "not positive semi-definite"),
               "(D) a negative diagonal is refused");
    j.end1.block = B;
    j.end1.krz = 1e8;
    check_true(throwsWith([&] { condenseEndSprings(kbb, p, j); }, "beside scalar rates"),
               "(D) a block beside a scalar rate is refused");

    auto deck = [&](const std::string& joint) {
      return "materials:\n  - {id: al, E_MPa: 70000, poisson: 0.33}\n"
             "sections:\n  - {id: s, A_mm2: 900, Iy_mm4: 2e6, Iz_mm4: 1.2e6, J_mm4: 1.5e6}\n"
             "nodes:\n  - {id: A, x: 0, y: 0, z: 0}\n  - {id: B, x: 1500, y: 200, z: -100}\n"
             "members:\n  - {id: m, from: A, to: B, section: s, material: al, joint: " +
             joint + "}\n"
             "supports:\n  - {node: A, fix: [true, true, true, true, true, true]}\n"
             "loads:\n  - {node: B, Fy: 300, Fz: -500, Mx: 2e5}\n";
    };
    std::string rows = "[";
    for (std::size_t r = 0; r < 6; ++r) {
      rows += (r ? ", [" : "[");
      for (std::size_t c = 0; c < 6; ++c) {
        char buf[40];
        std::snprintf(buf, sizeof buf, "%s%.17g", c ? ", " : "", B[r][c]);
        rows += buf;
      }
      rows += "]";
    }
    rows += "]";
    const ModelDoc d = parseModel(deck("{end1: {block: " + rows + "}}"));
    const ModelDoc back = parseModel(serializeModel(d));
    check_true(back.model.members[0].joint.has_value() &&
                   back.model.members[0].joint->end1.block.has_value() &&
                   *back.model.members[0].joint->end1.block == B,
               "(D) a block round-trips through YAML to the bit");
    check_near(relDiffV(solve(back.model).displacements, solve(d.model).displacements), 0.0, 0.0,
               "(D) the reparsed deck solves the same");
    check_true(throwsWith([&] { parseModel(deck("{end1: {block: [[1, 2], [2, 1]]}}")); },
                          "6 rows of 6"),
               "(D) a YAML block that is not 6 x 6 is refused");
    check_true(throwsWith([&] { parseModel(deck("{end1: {krz: 1e8, block: " + rows + "}}")); },
                          "beside scalar rates"),
               "(D) a YAML block beside a scalar rate is refused");
  }

  // (E) the payoff sweep scales a block with the rates.
  {
    MemberJoint j;
    j.end2.block = randomBlock(rng);
    const MemberJoint s = detail_payoff::scaleJoint(j, 3.0);
    check_true(s.end2.block.has_value() && (*s.end2.block)[2][4] == 3.0 * (*j.end2.block)[2][4],
               "(E) scaleJoint scales a block");
  }

  return finish("test_joint_block");
}
