// test_eigensolver — drives the REAL cyclic-Jacobi symmetric eigensolver
// (loadpath::jacobiEigenSymmetric) on small matrices with HAND-computed
// eigenvalues, and on constructed matrices where the closed-form checks are
// orthonormality (VᵀV = I), the eigenpair residual (A v = λ v), and the
// reconstruction A = V Λ Vᵀ. This is the isolation test the completeness spec
// (§D.6 adversarial lock) requires before the eigensolver is trusted by B2.
//
// @design 2026-07-21 — every assertion routes through the production symbol
// jacobiEigenSymmetric(); no reimplementation. Cites Golub & Van Loan §8.5.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "loadpath/eigensolver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

double maxAbs(const Matrix& A) {
  double s = 0.0;
  for (std::size_t i = 0; i < A.rows(); ++i)
    for (std::size_t j = 0; j < A.cols(); ++j) s = std::max(s, std::fabs(A(i, j)));
  return s;
}

// VᵀV == I (columns are orthonormal).
void checkOrthonormal(const Matrix& V, const std::string& tag) {
  const std::size_t n = V.rows();
  double worst = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      double s = 0.0;
      for (std::size_t k = 0; k < n; ++k) s += V(k, i) * V(k, j);
      worst = std::max(worst, std::fabs(s - (i == j ? 1.0 : 0.0)));
    }
  check_true(worst < 1e-12, tag + ": eigenvectors orthonormal (VtV=I)");
}

// A == V diag(values) Vᵀ.
void checkReconstruct(const Matrix& A, const SymEig& e, const std::string& tag) {
  const std::size_t n = A.rows();
  Matrix Recon(n, n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      double s = 0.0;
      for (std::size_t k = 0; k < n; ++k)
        s += e.vectors(i, k) * e.values[k] * e.vectors(j, k);
      Recon(i, j) = s;
    }
  const double tol = 1e-10 * std::max(maxAbs(A), 1.0);
  check_true(A.max_abs_diff(Recon) < tol, tag + ": A = V L V^T reconstruction");
}

// Each column j is an eigenvector: ||A v - λ v|| ~ 0.
void checkEigenpairs(const Matrix& A, const SymEig& e, const std::string& tag) {
  const std::size_t n = A.rows();
  const double scale = std::max(maxAbs(A), 1.0);
  double worst = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    Vector v(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) v[k] = e.vectors(k, j);
    Vector Av = A * v;
    double r = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
      const double d = Av[k] - e.values[j] * v[k];
      r += d * d;
    }
    worst = std::max(worst, std::sqrt(r));
  }
  check_true(worst < 1e-10 * scale, tag + ": A v = lambda v residual small");
}

// The multiset of computed eigenvalues matches `expected` (order-independent).
void checkValues(const SymEig& e, std::vector<double> expected, double tol,
                 const std::string& tag) {
  std::vector<double> got = e.values;
  std::sort(got.begin(), got.end());
  std::sort(expected.begin(), expected.end());
  bool ok = got.size() == expected.size();
  for (std::size_t i = 0; i < expected.size() && ok; ++i)
    if (std::fabs(got[i] - expected[i]) > tol) ok = false;
  check_true(ok, tag + ": eigenvalues match hand values");
}

}  // namespace

int main() {
  // ---- Diagonal matrix: eigenvalues ARE the diagonal -----------------------
  {
    Matrix A(3, 3, 0.0);
    A(0, 0) = 3.0; A(1, 1) = 1.0; A(2, 2) = 2.0;
    SymEig e = jacobiEigenSymmetric(A);
    checkValues(e, {1.0, 2.0, 3.0}, 1e-12, "diag");
    checkOrthonormal(e.vectors, "diag");
    checkReconstruct(A, e, "diag");
    checkEigenpairs(A, e, "diag");
  }

  // ---- 2x2 [[2,1],[1,2]] -> eigenvalues 1 and 3 ----------------------------
  {
    Matrix A(2, 2, 0.0);
    A(0, 0) = 2.0; A(0, 1) = 1.0; A(1, 0) = 1.0; A(1, 1) = 2.0;
    SymEig e = jacobiEigenSymmetric(A);
    checkValues(e, {1.0, 3.0}, 1e-12, "2x2");
    checkOrthonormal(e.vectors, "2x2");
    checkReconstruct(A, e, "2x2");
    checkEigenpairs(A, e, "2x2");
  }

  // ---- 3x3 with a REPEATED eigenvalue: [[2,0,0],[0,3,1],[0,1,3]] -----------
  // Eigenvalues {2, 2, 4} — a degenerate multiplet Jacobi must resolve without
  // dropping a member (the property B2 relies on for the 6-fold RBM multiplet).
  {
    Matrix A(3, 3, 0.0);
    A(0, 0) = 2.0;
    A(1, 1) = 3.0; A(1, 2) = 1.0; A(2, 1) = 1.0; A(2, 2) = 3.0;
    SymEig e = jacobiEigenSymmetric(A);
    checkValues(e, {2.0, 2.0, 4.0}, 1e-12, "3x3-repeat");
    checkOrthonormal(e.vectors, "3x3-repeat");
    checkReconstruct(A, e, "3x3-repeat");
    checkEigenpairs(A, e, "3x3-repeat");
  }

  // ---- 4x4 with widely-separated magnitudes: relative accuracy on the SMALL
  // eigenvalue (the Jacobi selling point). Built as V0 diag(L) V0^T from a known
  // orthonormal V0 (two 2x2 rotations), L = {1e-6, 1.0, 5.0, 1e6}. --------------
  {
    const double l0 = 1e-6, l1 = 1.0, l2 = 5.0, l3 = 1e6;
    const double c = std::cos(0.7), s = std::sin(0.7);
    const double c2 = std::cos(1.3), s2 = std::sin(1.3);
    Matrix V0(4, 4, 0.0);
    V0(0, 0) = c;  V0(0, 1) = -s; V0(1, 0) = s;  V0(1, 1) = c;   // rotate (0,1)
    V0(2, 2) = c2; V0(2, 3) = -s2; V0(3, 2) = s2; V0(3, 3) = c2; // rotate (2,3)
    Matrix L(4, 4, 0.0);
    L(0, 0) = l0; L(1, 1) = l1; L(2, 2) = l2; L(3, 3) = l3;
    Matrix A = V0 * L * V0.transpose();
    SymEig e = jacobiEigenSymmetric(A);
    checkValues(e, {l0, l1, l2, l3}, 1e-12 * l3, "4x4-spread");
    checkOrthonormal(e.vectors, "4x4-spread");
    checkReconstruct(A, e, "4x4-spread");
    checkEigenpairs(A, e, "4x4-spread");
    // The tiny eigenvalue must be resolved to good RELATIVE accuracy.
    double smallest = e.values[0];
    for (double v : e.values) smallest = std::min(smallest, v);
    check_rel(smallest, l0, 1e-6, "4x4-spread: tiny eigenvalue resolved relatively");
  }

  return finish("test_eigensolver");
}
