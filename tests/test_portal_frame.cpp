// test_portal_frame — a symmetric single-bay portal frame (two columns + beam),
// fixed bases, lateral load H at beam level, planar (X-Y plane) bending.
//
// The beam is made effectively rigid (axial + flexural stiffness 1e6x the
// columns) so the frame reduces to the classic rigid-beam portal, for which the
// sidesway and base actions are closed form (Hibbeler, "Structural Analysis",
// portal frames; McCormac, "Structural Analysis"):
//   lateral stiffness  = 24 E I_col / h^3   (two fixed-base guided columns)
//   sidesway     Delta = H h^3 / (24 E I_col)
//   base shear / column = H/2
//   base moment / column = H h / 4
// These are the rigid-beam ASYMPTOTIC values; the finite 1e6 stiffness ratio
// leaves a ~1e-6 residual, so they are checked at rtol 1e-3. Global horizontal
// equilibrium (sum of base shears = -H) is exact and checked tightly.
//
// Columns run along global +Y, beam along +X; sections use Iy=Iz so the choice
// of in-plane bending axis is immaterial. Out-of-plane DOFs are restrained.

#include <cmath>

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double h = 3000.0, L = 4000.0;
  const double E = 70000.0, nu = 0.33;
  const double Icol = 1.0e6, Acol = 1000.0, Jcol = 1.0e6;
  const double stiff = 1.0e5;  // beam rigidity multiplier (rigid-beam limit)
  const double H = 10000.0;    // lateral load (N) at top-left joint

  Model m;
  m.nodes = {{0, 0, 0, 0},      // base left
             {1, 0, h, 0},      // top left
             {2, L, h, 0},      // top right
             {3, L, 0, 0}};     // base right
  m.sections = {
      Section{0, Acol, Icol, Icol, Jcol, std::nullopt, std::nullopt},  // column
      Section{1, Acol * stiff, Icol * stiff, Icol * stiff, Jcol * stiff,
              std::nullopt, std::nullopt}};                            // rigid beam
  Material mat; mat.id = 0; mat.E = E; mat.nu = nu;
  m.materials = {mat};

  auto mk = [](MemberId id, NodeId a, NodeId b, SectionId s) {
    Member mem; mem.id = id; mem.fromNode = a; mem.toNode = b;
    mem.section = s; mem.material = 0;
    return mem;
  };
  m.members = {mk(0, 0, 1, 0),   // left column
               mk(1, 1, 2, 1),   // beam (rigid)
               mk(2, 3, 2, 0)};  // right column

  // Planar restraint (fix u_z, theta_x, theta_y) at every node.
  auto planar = [](BoundaryCondition& bc) {
    bc.fixed[2] = bc.fixed[3] = bc.fixed[4] = true;
  };
  BoundaryCondition b0; b0.node = 0; b0.fixed = {1, 1, 1, 1, 1, 1};  // fixed base
  BoundaryCondition b3; b3.node = 3; b3.fixed = {1, 1, 1, 1, 1, 1};  // fixed base
  BoundaryCondition b1; b1.node = 1; planar(b1);
  BoundaryCondition b2; b2.node = 2; planar(b2);
  m.bcs = {b0, b1, b2, b3};

  NodalLoad ld; ld.node = 1; ld.Fx = H;  // lateral, +X
  m.loads = {ld};

  Result r = solve(m);

  const double rtol = 1e-3;
  double Delta = H * h * h * h / (24.0 * E * Icol);

  // Sidesway of both tops (dofs: node1 u_x = 6, node2 u_x = 12).
  check_rel(r.displacements[6], Delta, rtol, "sidesway node1 = Hh^3/24EI");
  check_rel(r.displacements[12], Delta, rtol, "sidesway node2 = Hh^3/24EI");

  // Base shears (node0 dof0=Fx, node3 dof0=18). Each -H/2 (react opposite load).
  double R0x = r.reactions[0];
  double R3x = r.reactions[18];
  check_rel(R0x, -H / 2.0, rtol, "base shear left = -H/2");
  check_rel(R3x, -H / 2.0, rtol, "base shear right = -H/2");

  // Global horizontal equilibrium — exact in principle; here limited by the
  // conditioning of the near-rigid beam, so checked to ~1e-6 of the load.
  check_near(R0x + R3x, -H, 1e-6 * H, "sum base shear = -H (equilibrium)");

  // Base moments (node0 dof5=Mz, node3 dof23). Magnitude Hh/4.
  check_rel(std::fabs(r.reactions[5]), H * h / 4.0, rtol, "|M_base left| = Hh/4");
  check_rel(std::fabs(r.reactions[23]), H * h / 4.0, rtol, "|M_base right| = Hh/4");

  return finish("test_portal_frame");
}
