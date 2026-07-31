// test_cantilever_bending — horizontal cantilever, exact Euler-Bernoulli tip
// responses. Uses refVector +Y so local axes coincide with global (identity R),
// making every closed form direct:
//   load in local y (uses Iz):  tip delta_y = P L^3/(3 E Iz), slope PL^2/(2EIz)
//   load in local z (uses Iy):  tip delta_z = P L^3/(3 E Iy), slope -PL^2/(2EIy)
//   tip moment about z (Iz):    end rotation = M L/(E Iz)
//   tip moment about y (Iy):    end rotation = M L/(E Iy)
//   axial P:                    elongation  = P L/(E A)
// Iy != Iz deliberately so an Iy/Iz swap flips exactly one plane.
// Source: Logan, "A First Course in the FEM", Ch.5 cantilever; Roark's Table 8.1.

#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

// Build a single-member +X cantilever (identity local frame via refVector +Y),
// node0 fully fixed, one nodal load on node1.
static Model cantilever(double L, double A, double Iy, double Iz, double J,
                        double E, double nu, const NodalLoad& load) {
  Model m;
  m.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
  m.sections = {Section{0, A, Iy, Iz, J, std::nullopt, std::nullopt}};
  Material mat;
  mat.id = 0; mat.E = E; mat.nu = nu;
  m.materials = {mat};
  Member mem;
  mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
  mem.refVector = std::array<double, 3>{0.0, 1.0, 0.0};  // identity R
  m.members = {mem};
  BoundaryCondition bc;
  bc.node = 0; bc.fixed = {true, true, true, true, true, true};
  m.bcs = {bc};
  m.loads = {load};
  return m;
}

int main() {
  const double L = 2000.0, A = 1000.0, Iy = 500.0, Iz = 3000.0, J = 800.0;
  const double E = 70000.0, nu = 0.33;   // structural-aluminium-ish
  const double P = 1000.0, M = 1.0e6;
  const double rtol = 1e-6;

  // node1 dofs are global 6..11: [ux,uy,uz,tx,ty,tz].

  // --- Load in local y (Fy=P): uses Iz. ---
  {
    NodalLoad ld; ld.node = 1; ld.Fy = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));
    double delta = P * L * L * L / (3.0 * E * Iz);
    double slope = P * L * L / (2.0 * E * Iz);
    check_rel(r.displacements[7], delta, rtol, "Fy: u_y = PL^3/3EIz");
    check_rel(r.displacements[11], slope, rtol, "Fy: theta_z = PL^2/2EIz");
    // Cross-plane must stay zero.
    check_near(r.displacements[8], 0.0, 1e-6, "Fy: u_z ~ 0");
  }

  // --- Load in local z (Fz=P): uses Iy (catches Iy/Iz swap). ---
  {
    NodalLoad ld; ld.node = 1; ld.Fz = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));
    double delta = P * L * L * L / (3.0 * E * Iy);
    double slope = -P * L * L / (2.0 * E * Iy);  // theta_y = -du_z/dx (By flip)
    check_rel(r.displacements[8], delta, rtol, "Fz: u_z = PL^3/3EIy");
    check_rel(r.displacements[10], slope, rtol, "Fz: theta_y = -PL^2/2EIy");
    check_near(r.displacements[7], 0.0, 1e-6, "Fz: u_y ~ 0");
  }

  // --- Tip moment about z (Mz=M): end rotation uses Iz. ---
  {
    NodalLoad ld; ld.node = 1; ld.Mz = M;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));
    double rot = M * L / (E * Iz);
    check_rel(r.displacements[11], rot, rtol, "Mz: theta_z = ML/EIz");
  }

  // --- Tip moment about y (My=M): end rotation uses Iy. ---
  {
    NodalLoad ld; ld.node = 1; ld.My = M;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));
    double rot = M * L / (E * Iy);
    check_rel(r.displacements[10], rot, rtol, "My: theta_y = ML/EIy");
  }

  // --- Axial (Fx=P): elongation PL/EA. ---
  {
    NodalLoad ld; ld.node = 1; ld.Fx = P;
    Result r = solve(cantilever(L, A, Iy, Iz, J, E, nu, ld));
    double elong = P * L / (E * A);
    check_rel(r.displacements[6], elong, rtol, "Fx: u_x = PL/EA");
    // Member axial force must equal the applied tension P.
    check_rel(r.memberForces[0].axialTension, P, rtol, "Fx: N = +P (tension)");
  }

  return finish("test_cantilever_bending");
}
