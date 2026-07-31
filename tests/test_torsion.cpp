// test_torsion — a fixed-free shaft with an end torque T twists by T L/(G J).
// Source: any mechanics-of-materials text (St-Venant torsion); Roark Table 10.1.

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double L = 1500.0, A = 800.0, Iy = 400.0, Iz = 400.0, J = 900.0;
  const double E = 70000.0, nu = 0.33;
  const double T = 2.5e6;  // N.mm
  const double G = E / (2.0 * (1.0 + nu));

  Model m;
  m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
  m.sections = {Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt}};
  Material mat; mat.id = 0; mat.E = E; mat.nu = nu;
  m.materials = {mat};
  Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1;
  mem.section = 0; mem.material = 0;
  m.members = {mem};
  BoundaryCondition bc; bc.node = 0;
  bc.fixed = {true, true, true, true, true, true};
  m.bcs = {bc};
  NodalLoad ld; ld.node = 1; ld.Mx = T;  // torque about local x (member axis)
  m.loads = {ld};

  Result r = solve(m);
  double twist = T * L / (G * J);
  // node1 theta_x is global dof 9.
  check_rel(r.displacements[9], twist, 1e-6, "twist = TL/GJ");

  // Recovered member torque about local x must equal applied T:
  //   spec §5: T = f_local[9] = -f_local[3].
  check_rel(r.memberForces[0].fLocal[9], T, 1e-6, "member torque f_local[9]=T");
  check_rel(-r.memberForces[0].fLocal[3], T, 1e-6, "member torque -f_local[3]=T");

  return finish("test_torsion");
}
