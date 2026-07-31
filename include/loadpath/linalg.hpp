#ifndef LOADPATH_LINALG_HPP
#define LOADPATH_LINALG_HPP

// linalg.hpp — a small, dependency-free dense linear-algebra core: a row-major
// Matrix, a Vector, the handful of dense ops the solver needs, and an LDL^T
// factorization + solve for a symmetric (positive-definite) system.
//
// @design 2026-07-20 — deliberately a "solver you could have written in the
// '90s": std lib only, no BLAS/Eigen. Global stiffness matrices in matrix
// structural analysis are symmetric and (once boundary conditions remove the
// rigid-body modes) positive definite, so LDL^T is the natural, stable choice
// and needs no pivoting for an SPD matrix. Reference: Golub & Van Loan,
// "Matrix Computations", §4.1 (Cholesky / LDL^T); Cook et al., FEA, App. on
// equation solving.
//
// Non-SPD / singular systems are caught (a non-positive pivot in D) and
// reported by throwing std::runtime_error, so a mechanism (unconstrained
// structure) fails loudly instead of returning garbage.

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace loadpath {

// ---------------------------------------------------------------------------
// Vector — thin wrapper over std::vector<double> with the ops we use.
// ---------------------------------------------------------------------------
using Vector = std::vector<double>;

inline double dot(const Vector& a, const Vector& b) {
  if (a.size() != b.size())
    throw std::runtime_error("dot: size mismatch");
  double s = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

inline double norm2(const Vector& a) { return std::sqrt(dot(a, a)); }

// ---------------------------------------------------------------------------
// Matrix — dense, row-major.
// ---------------------------------------------------------------------------
class Matrix {
 public:
  Matrix() : rows_(0), cols_(0) {}
  Matrix(std::size_t rows, std::size_t cols, double v = 0.0)
      : rows_(rows), cols_(cols), data_(rows * cols, v) {}

  std::size_t rows() const { return rows_; }
  std::size_t cols() const { return cols_; }

  double& operator()(std::size_t r, std::size_t c) {
    return data_[r * cols_ + c];
  }
  double operator()(std::size_t r, std::size_t c) const {
    return data_[r * cols_ + c];
  }

  static Matrix identity(std::size_t n) {
    Matrix m(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i) m(i, i) = 1.0;
    return m;
  }

  Matrix transpose() const {
    Matrix t(cols_, rows_, 0.0);
    for (std::size_t i = 0; i < rows_; ++i)
      for (std::size_t j = 0; j < cols_; ++j) t(j, i) = (*this)(i, j);
    return t;
  }

  // Matrix-matrix product.
  Matrix operator*(const Matrix& b) const {
    if (cols_ != b.rows_)
      throw std::runtime_error("Matrix*: inner dimension mismatch");
    Matrix c(rows_, b.cols_, 0.0);
    for (std::size_t i = 0; i < rows_; ++i)
      for (std::size_t k = 0; k < cols_; ++k) {
        const double aik = (*this)(i, k);
        if (aik == 0.0) continue;
        for (std::size_t j = 0; j < b.cols_; ++j) c(i, j) += aik * b(k, j);
      }
    return c;
  }

  // Matrix-vector product.
  Vector operator*(const Vector& x) const {
    if (cols_ != x.size())
      throw std::runtime_error("Matrix*vector: dimension mismatch");
    Vector y(rows_, 0.0);
    for (std::size_t i = 0; i < rows_; ++i) {
      double s = 0.0;
      for (std::size_t j = 0; j < cols_; ++j) s += (*this)(i, j) * x[j];
      y[i] = s;
    }
    return y;
  }

  // Maximum absolute difference vs another same-shape matrix (test helper).
  double max_abs_diff(const Matrix& o) const {
    if (rows_ != o.rows_ || cols_ != o.cols_)
      throw std::runtime_error("max_abs_diff: shape mismatch");
    double m = 0.0;
    for (std::size_t i = 0; i < data_.size(); ++i)
      m = std::max(m, std::fabs(data_[i] - o.data_[i]));
    return m;
  }

 private:
  std::size_t rows_, cols_;
  std::vector<double> data_;
};

// ---------------------------------------------------------------------------
// LDL^T factorization of a symmetric matrix A = L D L^T, L unit-lower-
// triangular, D diagonal. For an SPD matrix all D[i] > 0. We use only the
// lower triangle of A on input (A is assumed symmetric).
//
// Reference: Golub & Van Loan §4.1.2 (outer-product LDL^T). No pivoting: valid
// for SPD; a non-positive pivot signals not-positive-definite (singular /
// indefinite) and is reported.
// ---------------------------------------------------------------------------
class LDLT {
 public:
  // `spd_pivot_tol` — a pivot D[i] <= tol * (scale) is treated as non-SPD.
  explicit LDLT(const Matrix& A, double spd_pivot_tol = 1e-12) {
    const std::size_t n = A.rows();
    if (A.cols() != n)
      throw std::runtime_error("LDLT: matrix must be square");
    n_ = n;
    L_ = Matrix::identity(n);
    D_.assign(n, 0.0);

    for (std::size_t j = 0; j < n; ++j) {
      // D[j] = A[j,j] - sum_{k<j} L[j,k]^2 * D[k]
      double d = A(j, j);
      for (std::size_t k = 0; k < j; ++k) d -= L_(j, k) * L_(j, k) * D_[k];
      // Per-row-relative SPD floor. A genuine mechanism collapses the pivot to
      // ~rounding relative to this row's OWN diagonal magnitude; a legitimately
      // soft-but-grounded DOF keeps d comparable to |A(j,j)|. Scaling the floor
      // to the GLOBAL max diagonal (as a naive version would) false-positives
      // soft DOFs whenever the model mixes very stiff and very flexible members
      // (e.g. a near-rigid link). @design 2026-07-20.
      const double ajj = std::fabs(A(j, j));
      const double pivot_floor = spd_pivot_tol * (ajj > 0.0 ? ajj : 1.0);
      if (d <= pivot_floor) {
        throw std::runtime_error(
            "LDLT: matrix is not positive definite (non-positive pivot at "
            "index " +
            std::to_string(j) +
            "). The system is singular or indefinite — commonly an "
            "unconstrained / mechanism structure.");
      }
      D_[j] = d;
      // L[i,j] = (A[i,j] - sum_{k<j} L[i,k]*L[j,k]*D[k]) / D[j], for i>j
      for (std::size_t i = j + 1; i < n; ++i) {
        double s = A(i, j);
        for (std::size_t k = 0; k < j; ++k) s -= L_(i, k) * L_(j, k) * D_[k];
        L_(i, j) = s / d;
      }
    }
  }

  // Solve A x = b using the stored factorization.
  Vector solve(const Vector& b) const {
    if (b.size() != n_)
      throw std::runtime_error("LDLT::solve: rhs size mismatch");
    // Forward: L y = b
    Vector y(n_, 0.0);
    for (std::size_t i = 0; i < n_; ++i) {
      double s = b[i];
      for (std::size_t k = 0; k < i; ++k) s -= L_(i, k) * y[k];
      y[i] = s;  // L unit diagonal
    }
    // Diagonal: D z = y
    Vector z(n_, 0.0);
    for (std::size_t i = 0; i < n_; ++i) z[i] = y[i] / D_[i];
    // Backward: L^T x = z
    Vector x(n_, 0.0);
    for (std::size_t ii = 0; ii < n_; ++ii) {
      const std::size_t i = n_ - 1 - ii;
      double s = z[i];
      for (std::size_t k = i + 1; k < n_; ++k) s -= L_(k, i) * x[k];
      x[i] = s;  // L^T unit diagonal
    }
    return x;
  }

  const std::vector<double>& D() const { return D_; }

 private:
  std::size_t n_ = 0;
  Matrix L_;
  std::vector<double> D_;
};

// Convenience: factor + solve in one call. Throws on non-SPD.
inline Vector solve_spd(const Matrix& A, const Vector& b) {
  LDLT f(A);
  return f.solve(b);
}

}  // namespace loadpath

#endif  // LOADPATH_LINALG_HPP
