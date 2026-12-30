// test_skyline — the sparse solve (skyline.hpp, solver.hpp).
//
// The independent witness is the dense path solve() used before 2026-10-18,
// kept here verbatim in outline: assemble the full K, rotate it by the full
// support-frame T, partition, dense LDL^T (linalg.hpp). Nothing on that side
// touches skyline.hpp or the reverse Cuthill-McKee numbering.
//
//   (A) Skyline factor + solve equals the dense LDLT on random SPD matrices
//       with a ragged envelope, at sizes and bandwidths either side of the
//       eight rows the factor takes at a time;
//   (B) refusals: an entry outside the envelope, a singular matrix (the dense
//       path's message), a solve before the factor;
//   (C) reverse Cuthill-McKee is a permutation, and on a scrambled grid it
//       shrinks the envelope at least fivefold;
//   (D) solve() equals the dense path on the generic 2-door spaceframe with
//       fixed supports, a skew pin, a settlement, nodal and span loads, an
//       initial strain and a semi-rigid joint: displacements, reactions and
//       member end forces;
//   (E) a 10,000-element cantilever (60,006 DOFs; the dense K alone would be
//       28.8 GB) solves to PL^3/3EI whichever end its nodes are listed from,
//       because supported nodes are eliminated last.
//
// DEMONSTRATED FAILING (2026-10-18): with the envelope's first column taken
// from the row alone (no element coupling), every solve throws "outside the
// envelope" and the run aborts; with the factor's inner sum started at
// first[j] instead of max(first[i], first[j]), the run aborts on a false
// "not positive definite"; with the element matrices left unrotated at a
// skew-supported node, the 5 (D) rows fail; with the settlement left out of
// the right-hand side, the same 5; with the identity order in place of
// reverse Cuthill-McKee, (C)'s envelope row and the root-first (E) row fail
// (the tip is 2 % short: eliminating a long cantilever from the root loses
// it to cancellation); with the support anchor ignored, the tip-first (E)
// row fails the same way.
//
// DEMONSTRATED FAILING (2026-12-30), for the eight-row factor: rows of one group not
// reduced against each other; the inner sum started at first[j]; the last few terms
// of a sum dropped; the group's start column taken from its first row only; the
// group's rows sharing one work array. Each aborts the run on a false "not positive
// definite".
//
// @inferred 2026-10-18 — the dense path eliminated in node-list order, so a
// long cantilever listed root first lost the same 2 % there; the dense LDL^T
// performs the same operations on the same numbers, zeros aside. Not run at
// 60,006 DOFs, where its K alone would be 28.8 GB.
//
// @design 2026-10-18 — sparse solver (docs/TODO.md §5).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/frame_gen.hpp"
#include "loadpath/skyline.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/support_frame.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

// The dense path, as solve() ran it before the skyline.
Result denseSolve(const Model& m) {
  DofMap dm(m);
  const std::size_t ndof = dm.nDof();
  std::vector<ElementCache> cache;
  Matrix K = assembleStiffness(m, dm, &cache);
  Vector f = assembleLoads(m, dm, &cache);
  const Matrix T = supportFrameTransform(m, dm);
  K = T.transpose() * (K * T);
  f = T.transpose() * f;
  std::vector<char> con(ndof, 0);
  Vector pre(ndof, 0.0);
  for (const BoundaryCondition& bc : m.bcs)
    for (int d = 0; d < 6; ++d)
      if (bc.fixed[d]) {
        con[dm.dof(bc.node, d)] = 1;
        pre[dm.dof(bc.node, d)] = bc.prescribed[d];
      }
  std::vector<std::size_t> fr;
  for (std::size_t i = 0; i < ndof; ++i)
    if (!con[i]) fr.push_back(i);
  Matrix Kff(fr.size(), fr.size(), 0.0);
  Vector rhs(fr.size(), 0.0);
  for (std::size_t a = 0; a < fr.size(); ++a) {
    rhs[a] = f[fr[a]];
    for (std::size_t g = 0; g < ndof; ++g)
      if (con[g]) rhs[a] -= K(fr[a], g) * pre[g];
    for (std::size_t b = 0; b < fr.size(); ++b) Kff(a, b) = K(fr[a], fr[b]);
  }
  const Vector uf = solve_spd(Kff, rhs);
  Vector u = pre;
  for (std::size_t a = 0; a < fr.size(); ++a) u[fr[a]] = uf[a];
  const Vector Ku = K * u;
  Vector r(ndof, 0.0);
  for (std::size_t i = 0; i < ndof; ++i)
    if (con[i]) r[i] = Ku[i] - f[i];
  Result res;
  res.displacements = T * u;
  res.reactions = T * r;
  for (const ElementCache& ec : cache) {
    Vector d(12, 0.0);
    for (int k = 0; k < 6; ++k) d[k] = res.displacements[dm.dof(ec.ni, k)];
    for (int k = 0; k < 6; ++k) d[6 + k] = res.displacements[dm.dof(ec.nj, k)];
    Vector fl = memberEndForces(ec.kLocal, ec.T, d);
    for (std::size_t k = 0; k < 12; ++k) fl[k] -= ec.fEqLocal[k];
    res.memberForces.push_back(MemberForce{ec.id, ec.ni, ec.nj, fl, -fl[0]});
  }
  return res;
}

double relDiff(const Vector& a, const Vector& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    num = std::max(num, std::fabs(a[i] - b[i]));
    den = std::max(den, std::fabs(b[i]));
  }
  return den > 0.0 ? num / den : num;
}

// Sum over rows of (i - first[i] + 1) for a graph numbered by `order`.
std::size_t envelope(const std::vector<std::vector<std::size_t>>& adj,
                     const std::vector<std::size_t>& order) {
  std::vector<std::size_t> pos(adj.size());
  for (std::size_t k = 0; k < order.size(); ++k) pos[order[k]] = k;
  std::size_t total = 0;
  for (std::size_t v = 0; v < adj.size(); ++v) {
    std::size_t lo = pos[v];
    for (std::size_t u : adj[v]) lo = std::min(lo, pos[u]);
    total += pos[v] - lo + 1;
  }
  return total;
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
  std::mt19937 rng(20261018u);
  std::uniform_real_distribution<double> uni(-1.0, 1.0);

  // (A) random SPD matrix with a ragged envelope: A = B B^T + n I, B lower
  // with random bandwidth per row, so A's profile is ragged. The factor takes
  // eight rows at a time, so the sizes sit on both sides of a multiple of
  // eight, and the bandwidths both inside one group of rows and across several.
  for (std::size_t n : {1, 7, 8, 9, 60, 131})
    for (std::size_t band : {3, 9, 40}) {
      std::vector<std::size_t> firstB(n);
      for (std::size_t i = 0; i < n; ++i)
        firstB[i] = i - std::min<std::size_t>(i, static_cast<std::size_t>(rng() % band));
      Matrix B(n, n, 0.0);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = firstB[i]; j <= i; ++j) B(i, j) = uni(rng);
      Matrix A = B * B.transpose();
      for (std::size_t i = 0; i < n; ++i) A(i, i) += static_cast<double>(n);
      std::vector<std::size_t> first(n);
      std::size_t inside = 0;
      for (std::size_t i = 0; i < n; ++i) {
        first[i] = i;
        for (std::size_t j = 0; j < i; ++j)
          if (A(i, j) != 0.0) { first[i] = j; break; }
        inside += i - first[i] + 1;
      }
      Skyline S(first);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = first[i]; j <= i; ++j) S.add(i, j, A(i, j));
      S.factor();
      Vector b(n);
      for (double& v : b) v = uni(rng);
      const std::string at = " (n = " + std::to_string(n) + ", band " + std::to_string(band) + ")";
      check_near(relDiff(S.solve(b), solve_spd(A, b)), 0.0, 1e-12, "(A) skyline solve == dense LDLT" + at);
      check_true(S.stored() == inside, "(A) nothing outside the envelope is stored" + at);
    }

  // (B) refusals.
  {
    Skyline S({0, 1, 1});
    check_true(throwsWith([&] { S.add(2, 0, 1.0); }, "outside the envelope"),
               "(B) an entry outside the envelope is refused");
    check_true(throwsWith([&] { S.solve({1.0, 1.0, 1.0}); }, "before factor"),
               "(B) solve before factor is refused");
    Skyline Z({0, 0});
    Z.add(0, 0, 1.0);
    Z.add(1, 0, 1.0);
    Z.add(1, 1, 1.0);  // [[1,1],[1,1]] is singular
    check_true(throwsWith([&] { Z.factor(); }, "not positive definite"),
               "(B) a singular matrix throws the dense path's message");
  }

  // (C) reverse Cuthill-McKee on a 30 x 30 grid numbered at random.
  {
    const std::size_t g = 30, nv = g * g;
    std::vector<std::size_t> label(nv);
    std::iota(label.begin(), label.end(), 0);
    std::shuffle(label.begin(), label.end(), rng);
    std::vector<std::vector<std::size_t>> adj(nv);
    auto link = [&](std::size_t a, std::size_t b) {
      adj[label[a]].push_back(label[b]);
      adj[label[b]].push_back(label[a]);
    };
    for (std::size_t r = 0; r < g; ++r)
      for (std::size_t c = 0; c < g; ++c) {
        if (c + 1 < g) link(r * g + c, r * g + c + 1);
        if (r + 1 < g) link(r * g + c, (r + 1) * g + c);
      }
    const std::vector<std::size_t> order = reverseCuthillMcKee(adj);
    std::vector<std::size_t> sorted = order;
    std::sort(sorted.begin(), sorted.end());
    std::vector<std::size_t> ident(nv);
    std::iota(ident.begin(), ident.end(), 0);
    check_true(sorted == ident, "(C) RCM order is a permutation");
    const std::size_t eRcm = envelope(adj, order), eNat = envelope(adj, ident);
    std::printf("  (C) envelope: scrambled %zu, RCM %zu\n", eNat, eRcm);
    check_true(5 * eRcm <= eNat, "(C) RCM shrinks the scrambled grid's envelope fivefold");
  }

  // (D) the generic 2-door spaceframe, against the dense path.
  {
    ModelDoc doc = generate2door();
    Model m = doc.model;
    m.loads.clear();
    m.memberLoads.clear();
    m.bcs.clear();
    // Lowest four nodes by z (then x): two fixed, one skew pin with a
    // settlement along its frame normal, one roller.
    std::vector<std::size_t> ix(m.nodes.size());
    std::iota(ix.begin(), ix.end(), 0);
    std::sort(ix.begin(), ix.end(), [&](std::size_t a, std::size_t b) {
      return m.nodes[a].z != m.nodes[b].z ? m.nodes[a].z < m.nodes[b].z
                                          : m.nodes[a].x < m.nodes[b].x;
    });
    for (int k = 0; k < 4; ++k) {
      BoundaryCondition bc;
      bc.node = m.nodes[ix[static_cast<std::size_t>(k)]].id;
      if (k < 2) {
        bc.fixed = {true, true, true, true, true, true};
      } else if (k == 2) {
        bc.fixed = {true, true, true, false, false, false};
        const double c = std::cos(0.5), s = std::sin(0.5);
        bc.frame = std::array<std::array<double, 3>, 3>{
            {{c, 0.0, -s}, {0.0, 1.0, 0.0}, {s, 0.0, c}}};
        bc.prescribed[2] = -0.8;
      } else {
        bc.fixed = {false, false, true, false, false, false};
      }
      m.bcs.push_back(bc);
    }
    const std::size_t top = ix.back(), mid = ix[ix.size() / 2];
    m.loads.push_back(NodalLoad{m.nodes[top].id, 1200.0, -900.0, -15000.0, 2.0e5, 0.0, -1.0e5});
    m.loads.push_back(NodalLoad{m.nodes[mid].id, 0.0, 4000.0, -2500.0, 0.0, 3.0e4, 0.0});
    for (std::size_t e = 0; e < m.members.size(); e += 7) {
      MemberLoad ml;
      ml.member = m.members[e].id;
      ml.wz = -0.6;
      if (e % 2 == 0) { ml.localFrame = true; ml.wz = 0.0; ml.wy = -0.4; }
      m.memberLoads.push_back(ml);
    }
    MemberStrain ms;
    ms.member = m.members[m.members.size() / 3].id;
    ms.eps = 2.0e-4;
    m.memberStrains.push_back(ms);
    MemberJoint j;
    j.end1.kry = 3.0e8;
    j.end2.krz = 1.0e8;
    m.members[m.members.size() / 2].joint = j;

    const Result a = solve(m), b = denseSolve(m);
    std::printf("  (D) %zu nodes, %zu members\n", m.nodes.size(), m.members.size());
    check_near(relDiff(a.displacements, b.displacements), 0.0, 1e-10,
               "(D) displacements == dense path");
    check_near(relDiff(a.reactions, b.reactions), 0.0, 1e-9, "(D) reactions == dense path");
    double worst = 0.0;
    for (std::size_t e = 0; e < a.memberForces.size(); ++e)
      worst = std::max(worst, relDiff(a.memberForces[e].fLocal, b.memberForces[e].fLocal));
    check_near(worst, 0.0, 1e-8, "(D) member end forces == dense path");
  }

  // (D) continued: a braced 3 x 3 x 10 tower whose nodes are inserted in a
  // random order, so the numbering the solver starts from is scrambled.
  {
    Model m;
    const int nx = 3, ny = 3, nz = 10;
    std::vector<int> ids(nx * ny * nz);
    std::iota(ids.begin(), ids.end(), 0);
    std::shuffle(ids.begin(), ids.end(), rng);
    auto id = [&](int i, int j, int k) { return (k * ny + j) * nx + i; };
    for (int n : ids) {
      const int i = n % nx, j = (n / nx) % ny, k = n / (nx * ny);
      m.nodes.push_back(Node{n, 1500.0 * i, 1500.0 * j, 1200.0 * k});
    }
    m.sections = {Section{0, 1500.0, 2.0e6, 1.2e6, 1.5e6, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = 70000.0; mat.nu = 0.33;
    m.materials = {mat};
    auto mem = [&](int a2, int b2) {
      Member mm;
      mm.id = static_cast<MemberId>(m.members.size());
      mm.fromNode = a2; mm.toNode = b2; mm.section = 0; mm.material = 0;
      m.members.push_back(mm);
    };
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          if (i + 1 < nx) mem(id(i, j, k), id(i + 1, j, k));
          if (j + 1 < ny) mem(id(i, j, k), id(i, j + 1, k));
          if (k + 1 < nz) {
            mem(id(i, j, k), id(i, j, k + 1));
            if (i + 1 < nx) mem(id(i, j, k), id(i + 1, j, k + 1));
          }
        }
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        BoundaryCondition bc;
        bc.node = id(i, j, 0);
        bc.fixed = {true, true, true, true, true, true};
        if (i == 1 && j == 1) {
          bc.fixed = {true, true, true, false, false, false};
          const double c = std::cos(0.3), s = std::sin(0.3);
          bc.frame = std::array<std::array<double, 3>, 3>{
              {{1.0, 0.0, 0.0}, {0.0, c, s}, {0.0, -s, c}}};
          bc.prescribed[1] = 0.5;
        }
        m.bcs.push_back(bc);
      }
    m.loads.push_back(NodalLoad{id(2, 2, nz - 1), 8000.0, -3000.0, -20000.0, 0.0, 5.0e5, 0.0});
    MemberLoad wind;
    wind.member = 5;
    wind.wx = 1.5;
    m.memberLoads.push_back(wind);
    const Result a = solve(m), b = denseSolve(m);
    check_near(relDiff(a.displacements, b.displacements), 0.0, 1e-10,
               "(D) tower displacements == dense path");
    check_near(relDiff(a.reactions, b.reactions), 0.0, 1e-9, "(D) tower reactions == dense path");
  }

  // (E) a 10,000-element cantilever along X, tip load along -Z, with its
  // nodes listed root first and then tip first. The supported root must be
  // eliminated last either way.
  for (bool tipFirst : {false, true}) {
    const std::size_t ne = 10000;
    const double L = 20000.0, P = 5.0, E = 200000.0, I = 8.0e7;
    Model m;
    for (std::size_t k = 0; k <= ne; ++k) {
      const std::size_t q = tipFirst ? ne - k : k;
      m.nodes.push_back(Node{static_cast<NodeId>(q), L * static_cast<double>(q) / ne, 0.0, 0.0});
    }
    m.sections = {Section{0, 1.0e4, I, I, 1.0e8, std::nullopt, std::nullopt}};
    Material mat; mat.id = 0; mat.E = E; mat.nu = 0.3;
    m.materials = {mat};
    for (std::size_t k = 0; k < ne; ++k) {
      Member mem;
      mem.id = static_cast<MemberId>(k);
      mem.fromNode = static_cast<NodeId>(k);
      mem.toNode = static_cast<NodeId>(k + 1);
      mem.section = 0;
      mem.material = 0;
      m.members.push_back(mem);
    }
    BoundaryCondition root; root.node = 0; root.fixed = {true, true, true, true, true, true};
    m.bcs = {root};
    NodalLoad tip; tip.node = static_cast<NodeId>(ne); tip.Fz = -P;
    m.loads = {tip};
    const Result r = solve(m);
    check_rel(r.displacements[DofMap(m).dof(static_cast<NodeId>(ne), 2)],
              -P * L * L * L / (3.0 * E * I), 1e-9,
              std::string("(E) 60,006-DOF cantilever tip w = PL^3/3EI, nodes listed ") +
                  (tipFirst ? "tip first" : "root first"));
  }

  return finish("test_skyline");
}
