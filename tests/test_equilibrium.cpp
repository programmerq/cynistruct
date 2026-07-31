// test_equilibrium — global sanity gate for a genuinely 3D multi-member frame:
//   (a) all six components of global equilibrium: the applied loads plus all
//       support reactions sum to zero force and zero moment about the origin;
//   (b) nodal equilibrium at a free joint: the member-end forces the connected
//       elements exert on the joint, plus the applied joint load, sum to zero
//       (force and moment).
// No closed-form magnitude here — this checks internal consistency of the whole
// pipeline (assembly, solve, reaction recovery, member-force recovery). It is
// the test that catches a DOF-map or transform bug that individually-clean
// element tests miss. [Cook et al. §2.9 equilibrium check; MGZ §5.2]

#include <array>
#include <cmath>

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

static std::array<double, 3> cross3(const std::array<double, 3>& a,
                                    const std::array<double, 3>& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

int main() {
  Model m;
  // A non-planar (3D) frame: an L in the x-z plane plus an out-of-plane leg.
  m.nodes = {{0, 0, 0, 0},
             {1, 1200, 0, 0},
             {2, 1200, 0, 900},
             {3, 1200, 1500, 900}};
  m.sections = {Section{0, 1000.0, 500000.0, 800000.0, 400000.0, std::nullopt,
                        std::nullopt}};  // Iy != Iz on purpose
  Material mat; mat.id = 0; mat.E = 70000.0; mat.nu = 0.33;
  m.materials = {mat};
  auto mk = [](MemberId id, NodeId a, NodeId b) {
    Member mem; mem.id = id; mem.fromNode = a; mem.toNode = b;
    mem.section = 0; mem.material = 0;
    return mem;
  };
  m.members = {mk(0, 0, 1), mk(1, 1, 2), mk(2, 2, 3)};

  // Supports at the two ends, fully fixed.
  BoundaryCondition s0; s0.node = 0; s0.fixed = {1, 1, 1, 1, 1, 1};
  BoundaryCondition s3; s3.node = 3; s3.fixed = {1, 1, 1, 1, 1, 1};
  m.bcs = {s0, s3};

  // Arbitrary loads at the two free joints (node1 fully loaded, node2 partly).
  NodalLoad l1; l1.node = 1;
  l1.Fx = 500; l1.Fy = -800; l1.Fz = 300; l1.Mx = 1.0e5; l1.My = -2.0e5; l1.Mz = 7.0e4;
  NodalLoad l2; l2.node = 2; l2.Fy = 400; l2.Fz = -600; l2.Mz = -5.0e4;
  m.loads = {l1, l2};

  Result r = solve(m);
  DofMap dm(m);

  // (a) Global equilibrium. Accumulate force and moment (about origin) from
  // every node: applied + reaction.
  std::array<double, 3> F = {0, 0, 0};
  std::array<double, 3> M = {0, 0, 0};
  auto addNode = [&](const Node& n) {
    std::array<double, 3> rpos = {n.x, n.y, n.z};
    // total force at this node = applied + reaction
    std::array<double, 3> f = {0, 0, 0};
    std::array<double, 3> mm = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
      f[d] += r.reactions[dm.dof(n.id, d)];
      mm[d] += r.reactions[dm.dof(n.id, 3 + d)];
    }
    for (int d = 0; d < 3; ++d) F[d] += f[d];
    std::array<double, 3> rxF = cross3(rpos, f);
    for (int d = 0; d < 3; ++d) M[d] += rxF[d] + mm[d];
  };
  for (const Node& n : m.nodes) addNode(n);
  // add applied loads (forces + their moment about origin + applied moments)
  for (const NodalLoad& ld : m.loads) {
    const Node& n = findNode(m, ld.node);
    std::array<double, 3> rpos = {n.x, n.y, n.z};
    std::array<double, 3> f = {ld.Fx, ld.Fy, ld.Fz};
    std::array<double, 3> mm = {ld.Mx, ld.My, ld.Mz};
    for (int d = 0; d < 3; ++d) F[d] += f[d];
    std::array<double, 3> rxF = cross3(rpos, f);
    for (int d = 0; d < 3; ++d) M[d] += rxF[d] + mm[d];
  }
  check_near(F[0], 0.0, 1e-6, "global sum Fx = 0");
  check_near(F[1], 0.0, 1e-6, "global sum Fy = 0");
  check_near(F[2], 0.0, 1e-6, "global sum Fz = 0");
  // Moments ~ r*F ~ 1e3*1e3 = 1e6; double round-off ~ 1e-6 relative => ~1.
  check_near(M[0], 0.0, 1e-3, "global sum Mx = 0");
  check_near(M[1], 0.0, 1e-3, "global sum My = 0");
  check_near(M[2], 0.0, 1e-3, "global sum Mz = 0");

  // (b) Nodal equilibrium at free joint node1. Members 0 (0->1, node1 is j) and
  // 1 (1->2, node1 is i) meet there. The force an element exerts ON the joint is
  // -(T^T f_local); sum over members + applied load at node1 must be zero.
  std::array<double, 6> joint = {0, 0, 0, 0, 0, 0};
  auto accumulate = [&](const MemberForce& mfc, bool atJnode_is_j) {
    const Node& ni = findNode(m, mfc.ni);
    const Node& nj = findNode(m, mfc.nj);
    Mat3 R = directionCosines({ni.x, ni.y, ni.z}, {nj.x, nj.y, nj.z});
    Matrix T = transform12(R);
    Vector fGlobal = T.transpose() * mfc.fLocal;  // forces joints exert ON elem
    const int off = atJnode_is_j ? 6 : 0;
    for (int d = 0; d < 6; ++d) joint[d] += -fGlobal[off + d];  // elem ON joint
  };
  accumulate(r.memberForces[0], /*node1 is j*/ true);
  accumulate(r.memberForces[1], /*node1 is i*/ false);
  // Add applied load at node1.
  joint[0] += l1.Fx; joint[1] += l1.Fy; joint[2] += l1.Fz;
  joint[3] += l1.Mx; joint[4] += l1.My; joint[5] += l1.Mz;

  check_near(joint[0], 0.0, 1e-6, "node1 equilibrium Fx");
  check_near(joint[1], 0.0, 1e-6, "node1 equilibrium Fy");
  check_near(joint[2], 0.0, 1e-6, "node1 equilibrium Fz");
  check_near(joint[3], 0.0, 1e-3, "node1 equilibrium Mx");
  check_near(joint[4], 0.0, 1e-3, "node1 equilibrium My");
  check_near(joint[5], 0.0, 1e-3, "node1 equilibrium Mz");

  return finish("test_equilibrium");
}
