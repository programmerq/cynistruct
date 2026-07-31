#ifndef LOADPATH_EIGENSOLVER_HPP
#define LOADPATH_EIGENSOLVER_HPP

// eigensolver.hpp — a dependency-free symmetric-eigenvalue solver: the classical
// CYCLIC JACOBI rotation method (Golub & Van Loan, "Matrix Computations", §8.5.2;
// Bathe, "Finite Element Procedures", §11.3.3).
//
// Chosen for the load-path completeness diagnostics' spectral tier (the B2 check;
// scope and limitations in docs/validation.md). The decisive properties for
// null-space work:
//   * era-appropriate (1990s-classical) and std-lib only — no BLAS/LAPACK/Eigen,
//     matching linalg.hpp's "solver you could have written in the '90s" posture;
//   * computes ALL eigenpairs of a small dense symmetric matrix in one shot;
//   * resolves the TINY eigenvalues — exactly the near-zero null-space modes B2
//     hunts — to high RELATIVE accuracy, and never silently drops a member of a
//     degenerate multiplet (a free 3-D body has SIX identical-λ rigid-body modes).
// Tridiagonalize-then-QR loses relative precision on the smallest eigenvalues (the
// ones we care about); Jacobi keeps it — the standard classic-FE reason (G&VL
// §8.5 intro; Bathe §11.3.3). For our sizes (Tier 3 only fires on an already-
// flagged, typically small free block) O(n^3) per sweep is a non-issue.
//
// @design 2026-07-21 — spectral tier of the completeness spec (§B2). The Jacobi
// result is cross-checked at the call site against the pivot-sign (Sturm /
// Sylvester inertia) count on the same matrix, within a SHARED near-zero band; a
// residual disagreement flags a genuinely near-singular model and is RECORDED as
// a diagnostic finding, never a throw — the diagnostics layer classifies rather
// than fails (spec §B2, §D.6). `converged` / `off_norm` on SymEig expose whether
// the sweep budget sufficed, so a non-converged decomposition is surfaced instead
// of silently trusted. Cites: Golub & Van Loan §8.5; Bathe §11.3.3.

#include <cmath>
#include <cstddef>
#include <vector>

#include "loadpath/linalg.hpp"

namespace loadpath {

// Result of a symmetric eigen-decomposition A = V Λ Vᵀ. `values[j]` is the
// eigenvalue whose (unit) eigenvector is COLUMN j of `vectors`. V is orthonormal.
struct SymEig {
  std::vector<double> values;
  Matrix vectors;  // column j == eigenvector j
  // Convergence telemetry (spec §B2 robustness). `converged` is false when the
  // sweep budget was exhausted before the off-diagonal Frobenius norm fell below
  // tol_rel*‖A‖_F; `off_norm` is that final norm. Lets a caller surface a
  // non-converged decomposition instead of trusting possibly-inaccurate
  // diagonals. For n<=1 the matrix is already diagonal (converged, off_norm 0).
  bool converged = true;
  double off_norm = 0.0;
};

// Cyclic Jacobi eigen-decomposition of a symmetric matrix `A` (only the symmetric
// part is used; the input is defensively symmetrized). Returns V, Λ with
// A = V Λ Vᵀ. Sweeps annihilate every super-diagonal entry in row-major order;
// iteration stops once the off-diagonal Frobenius norm falls below
// `tol_rel * ‖A‖_F` or `max_sweeps` sweeps elapse (cyclic Jacobi converges
// quadratically, so a handful of sweeps reaches machine precision). Defaults are
// tight so degenerate null modes resolve cleanly for the diagnostics layer.
inline SymEig jacobiEigenSymmetric(const Matrix& A, double tol_rel = 1e-15,
                                   int max_sweeps = 100) {
  const std::size_t n = A.rows();
  SymEig out;
  out.vectors = Matrix::identity(n);
  out.values.assign(n, 0.0);
  if (n == 0) return out;

  Matrix S = A;  // working copy, rotated toward diagonal form
  Matrix& V = out.vectors;

  // Defensive symmetrization: S <- (S + Sᵀ)/2 so any tiny asymmetry from the
  // caller cannot bias the rotation angles.
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = i + 1; j < n; ++j) {
      const double avg = 0.5 * (S(i, j) + S(j, i));
      S(i, j) = avg;
      S(j, i) = avg;
    }

  double froSq = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) froSq += S(i, j) * S(i, j);
  const double fro = std::sqrt(froSq);
  const double thresh = tol_rel * (fro > 0.0 ? fro : 1.0);

  auto offNorm = [&]() {
    double s = 0.0;
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = p + 1; q < n; ++q) s += 2.0 * S(p, q) * S(p, q);
    return std::sqrt(s);
  };

  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    if (offNorm() <= thresh) break;
    for (std::size_t p = 0; p < n; ++p) {
      for (std::size_t q = p + 1; q < n; ++q) {
        const double apq = S(p, q);
        if (apq == 0.0) continue;  // already annihilated
        const double app = S(p, p), aqq = S(q, q);
        // Jacobi rotation annihilating S(p,q); take the smaller-angle root for
        // stability (G&VL eq. 8.5.4 / Bathe §11.3.3).
        const double tau = (aqq - app) / (2.0 * apq);
        double t;
        if (tau >= 0.0)
          t = 1.0 / (tau + std::sqrt(1.0 + tau * tau));
        else
          t = -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        // Rotate the other rows/columns k != p,q (S stays symmetric).
        for (std::size_t k = 0; k < n; ++k) {
          if (k == p || k == q) continue;
          const double skp = S(k, p), skq = S(k, q);
          S(k, p) = c * skp - s * skq;
          S(p, k) = S(k, p);
          S(k, q) = s * skp + c * skq;
          S(q, k) = S(k, q);
        }
        // The 2x2 pivot block: the off-diagonal becomes exactly zero.
        S(p, p) = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        S(q, q) = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        S(p, q) = 0.0;
        S(q, p) = 0.0;

        // Accumulate the eigenvectors: V <- V * J (columns p,q rotate).
        for (std::size_t k = 0; k < n; ++k) {
          const double vkp = V(k, p), vkq = V(k, q);
          V(k, p) = c * vkp - s * vkq;
          V(k, q) = s * vkp + c * vkq;
        }
      }
    }
  }

  for (std::size_t i = 0; i < n; ++i) out.values[i] = S(i, i);
  out.off_norm = offNorm();
  out.converged = (out.off_norm <= thresh);
  return out;
}

}  // namespace loadpath

#endif  // LOADPATH_EIGENSOLVER_HPP
