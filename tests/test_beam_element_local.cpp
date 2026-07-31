// test_beam_element_local — representative entries of the 12x12 local stiffness
// against the spec §2.1 closed forms, plus symmetry / uncoupling / By-sign-flip.

#include "loadpath/beam_element.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  // Known, deliberately Iy != Iz so an Iy/Iz swap would show.
  ElementProps p;
  p.E = 200000.0;  // MPa
  p.G = 80000.0;   // MPa
  p.L = 1000.0;    // mm
  p.A = 1000.0;    // mm^2
  p.Iz = 3000.0;   // mm^4  (x-y plane bending)
  p.Iy = 500.0;    // mm^4  (x-z plane bending)
  p.J = 2000.0;    // mm^4
  p.Asy = 0.0;     // Euler-Bernoulli (shear off)
  p.Asz = 0.0;

  Matrix k = localStiffness(p);

  const double L = p.L, L2 = L * L, L3 = L2 * L;
  const double EA_L = p.E * p.A / L;                 // 200000
  const double GJ_L = p.G * p.J / L;                 // 160000
  const double Az = 12.0 * p.E * p.Iz / L3;          // 7.2
  const double Bz = 6.0 * p.E * p.Iz / L2;           // 3600
  const double Cz = 4.0 * p.E * p.Iz / L;            // 2.4e6
  const double Dz = 2.0 * p.E * p.Iz / L;            // 1.2e6
  const double Ay = 12.0 * p.E * p.Iy / L3;          // 1.2
  const double By = 6.0 * p.E * p.Iy / L2;           // 600
  const double Cy = 4.0 * p.E * p.Iy / L;            // 400000

  // Axial EA/L (idx 0,6).
  check_rel(k(0, 0), EA_L, 1e-12, "k(0,0)=EA/L");
  check_rel(k(0, 6), -EA_L, 1e-12, "k(0,6)=-EA/L");
  // Torsion GJ/L (idx 3,9).
  check_rel(k(3, 3), GJ_L, 1e-12, "k(3,3)=GJ/L");
  check_rel(k(3, 9), -GJ_L, 1e-12, "k(3,9)=-GJ/L");
  // x-y bending (Iz): 12EIz/L^3, 6EIz/L^2, 4EIz/L.
  check_rel(k(1, 1), Az, 1e-12, "k(1,1)=12EIz/L^3");
  check_rel(k(1, 5), Bz, 1e-12, "k(1,5)=+6EIz/L^2");
  check_rel(k(1, 7), -Az, 1e-12, "k(1,7)=-12EIz/L^3");
  check_rel(k(5, 5), Cz, 1e-12, "k(5,5)=4EIz/L");
  check_rel(k(5, 11), Dz, 1e-12, "k(5,11)=2EIz/L");

  // x-z bending (Iy) with the By SIGN FLIP: k(2,4) must be NEGATIVE, unlike
  // the x-y counterpart k(1,5) which is positive. This is the §2.2 flip.
  check_rel(k(2, 2), Ay, 1e-12, "k(2,2)=12EIy/L^3");
  check_rel(k(2, 4), -By, 1e-12, "k(2,4)=-6EIy/L^2 (By flip)");
  check_rel(k(4, 2), -By, 1e-12, "k(4,2)=-6EIy/L^2");
  check_rel(k(4, 8), By, 1e-12, "k(4,8)=+6EIy/L^2");
  check_rel(k(2, 10), -By, 1e-12, "k(2,10)=-6EIy/L^2");
  check_rel(k(4, 4), Cy, 1e-12, "k(4,4)=4EIy/L");
  // Cross-plane sanity: same-role term has opposite sign between planes.
  check_true(k(1, 5) > 0.0 && k(2, 4) < 0.0, "By flip: sign opposite to Bz");

  // Symmetry.
  double maxasym = 0.0;
  for (std::size_t i = 0; i < 12; ++i)
    for (std::size_t j = 0; j < 12; ++j)
      maxasym = std::max(maxasym, std::fabs(k(i, j) - k(j, i)));
  check_near(maxasym, 0.0, 1e-9, "k symmetric");

  // Uncoupling: axial row 0 and torsion row 3 must be zero in all bending cols.
  const int bendCols[8] = {1, 2, 4, 5, 7, 8, 10, 11};
  for (int c : bendCols) {
    check_near(k(0, c), 0.0, 1e-12, "axial row uncoupled from bending");
    check_near(k(3, c), 0.0, 1e-12, "torsion row uncoupled from bending");
  }

  // Rigid-body null space: a unit axial translation of both nodes => zero force.
  Vector rb(12, 0.0);
  rb[0] = 1.0; rb[6] = 1.0;  // u_x = 1 at both nodes
  Vector f = k * rb;
  double nrm = 0.0;
  for (double v : f) nrm += v * v;
  check_near(std::sqrt(nrm), 0.0, 1e-6, "rigid-body axial translation => 0");

  return finish("test_beam_element_local");
}
