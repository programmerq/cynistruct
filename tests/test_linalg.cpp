// test_linalg — LDL^T solve of a known SPD system + singular detection.

#include "loadpath/linalg.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  // Known SPD system. A symmetric, leading minors 4, 11, 43 all > 0 => SPD.
  //   A = [[4,1,2],[1,3,0],[2,0,5]]
  // Chosen exact solution x = (1,2,3) gives b = A x = (12,7,17) by hand.
  Matrix A(3, 3, 0.0);
  A(0, 0) = 4; A(0, 1) = 1; A(0, 2) = 2;
  A(1, 0) = 1; A(1, 1) = 3; A(1, 2) = 0;
  A(2, 0) = 2; A(2, 1) = 0; A(2, 2) = 5;
  Vector b = {12.0, 7.0, 17.0};

  Vector x = solve_spd(A, b);
  check_rel(x[0], 1.0, 1e-12, "x0");
  check_rel(x[1], 2.0, 1e-12, "x1");
  check_rel(x[2], 3.0, 1e-12, "x2");

  // Residual A x - b ~ 0.
  Vector r = A * x;
  check_near(r[0], b[0], 1e-9, "residual0");
  check_near(r[1], b[1], 1e-9, "residual1");
  check_near(r[2], b[2], 1e-9, "residual2");

  // Singular / non-SPD detection: [[2,2],[2,2]] has a zero pivot => must throw.
  Matrix S(2, 2, 0.0);
  S(0, 0) = 2; S(0, 1) = 2; S(1, 0) = 2; S(1, 1) = 2;
  bool threw = false;
  try {
    (void)solve_spd(S, Vector{1.0, 1.0});
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check_true(threw, "singular matrix detected");

  // Indefinite detection: [[1,2],[2,1]] (eigenvalues 3, -1) => must throw.
  Matrix I2(2, 2, 0.0);
  I2(0, 0) = 1; I2(0, 1) = 2; I2(1, 0) = 2; I2(1, 1) = 1;
  bool threw2 = false;
  try {
    (void)solve_spd(I2, Vector{1.0, 1.0});
  } catch (const std::runtime_error&) {
    threw2 = true;
  }
  check_true(threw2, "indefinite matrix detected");

  return finish("test_linalg");
}
