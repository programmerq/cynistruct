// test_propped_cantilever — a beam fixed at one end (A) and simply supported at
// the other (B), central point load P. Classic closed-form reactions/moment
// (Hibbeler, "Structural Analysis", propped-cantilever central load; also
// Roark Table 8.1 case 1d):
//   fixed-end vertical reaction R_A = 11P/16
//   prop reaction              R_B =  5P/16
//   fixed-end moment           M_A =  3PL/16   (hogging)
//
// Modeled as a planar (x-y plane) bending problem: members along +X with
// identity local frame (refVector +Y), so x-y bending uses Iz; all out-of-plane
// DOFs (u_z, theta_x, theta_y) are restrained at every node to isolate the plane.

#include <cmath>

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double L = 4000.0, half = L / 2.0;
  const double A = 1000.0, Iz = 1.0e6, Iy = 1.0e6, J = 1.0e6;
  const double E = 70000.0, nu = 0.33;
  const double P = 1000.0;  // applied downward (-Y) at midspan
  const double rtol = 1e-6;

  Model m;
  m.nodes = {{0, 0, 0, 0}, {1, half, 0, 0}, {2, L, 0, 0}};
  m.sections = {Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt}};
  Material mat; mat.id = 0; mat.E = E; mat.nu = nu;
  m.materials = {mat};

  auto mkMember = [](MemberId id, NodeId a, NodeId b) {
    Member mem; mem.id = id; mem.fromNode = a; mem.toNode = b;
    mem.section = 0; mem.material = 0;
    mem.refVector = std::array<double, 3>{0.0, 1.0, 0.0};  // identity R
    return mem;
  };
  m.members = {mkMember(0, 0, 1), mkMember(1, 1, 2)};

  // Out-of-plane restraint mask helper: fix u_z(2), theta_x(3), theta_y(4).
  auto planarFix = [](BoundaryCondition& bc) {
    bc.fixed[2] = true;  // u_z
    bc.fixed[3] = true;  // theta_x
    bc.fixed[4] = true;  // theta_y
  };

  BoundaryCondition a;  // node0: fully fixed (built-in support A)
  a.node = 0; a.fixed = {true, true, true, true, true, true};
  BoundaryCondition c;  // node1: planar only
  c.node = 1; planarFix(c);
  BoundaryCondition b;  // node2: roller — fix vertical u_y, free u_x
  b.node = 2; planarFix(b); b.fixed[1] = true;  // u_y fixed
  m.bcs = {a, c, b};

  NodalLoad ld; ld.node = 1; ld.Fy = -P;  // downward
  m.loads = {ld};

  Result r = solve(m);

  // node0 dofs 0..5 ; node2 dofs 12..17.
  double RA = r.reactions[1];        // node0 Fy
  double RB = r.reactions[13];       // node2 Fy
  double MA = r.reactions[5];        // node0 Mz (fixed-end moment)

  check_rel(RA, 11.0 * P / 16.0, rtol, "R_A = 11P/16");
  check_rel(RB, 5.0 * P / 16.0, rtol, "R_B = 5P/16");
  check_rel(std::fabs(MA), 3.0 * P * L / 16.0, rtol, "|M_A| = 3PL/16");

  // Vertical equilibrium: reactions balance the applied downward P.
  check_rel(RA + RB, P, rtol, "R_A + R_B = P");

  return finish("test_propped_cantilever");
}
