#ifndef LOADPATH_SKYLINE_HPP
#define LOADPATH_SKYLINE_HPP

// skyline.hpp — sparse storage and factorization for the solve: a symmetric
// matrix kept in variable-band (skyline, "profile") form, its in-place LDL^T,
// and a reverse Cuthill-McKee node ordering that keeps the profile narrow.
//
// THE METHOD. Row i stores its entries from its first nonzero column first[i]
// to the diagonal. LDL^T creates fill only inside that envelope, so the factor
// overwrites the storage and nothing outside it is ever touched (A. George and
// J. W. H. Liu, "Computer Solution of Large Sparse Positive Definite Systems",
// Prentice-Hall, 1981, ch. 4, envelope methods; the section number could not
// be determined, as no copy was to hand). Cost is the sum over rows of the row
// width squared, against n^3/3 for the dense LDL^T; storage is the envelope,
// against n^2. Reverse Cuthill-McKee numbers the nodes breadth-first from a
// pseudo-peripheral start, lowest degree first, then reverses the order:
// E. Cuthill and J. McKee, "Reducing the bandwidth of sparse symmetric
// matrices", Proc. 24th ACM National Conference (1969) 157-172,
// doi:10.1145/800195.805928; the start-node search is George and Liu, "An
// implementation of a pseudoperipheral node finder", ACM TOMS 5(3) (1979)
// 284-295, doi:10.1145/355841.355845. On a frame that is long in one
// direction the envelope becomes a band a few nodes wide.
//
// @design 2026-12-30 — eight rows are reduced together (reduce()); same arithmetic,
// summed in a different order.
//
// The pivot test is the dense LDLT's (linalg.hpp): a pivot at or below
// 1e-12 x |A_ii| is not positive definite and throws, so a mechanism fails
// as loudly here as it did there.
//
// What this deliberately does NOT do: pivot (an SPD stiffness needs none),
// choose an ordering better than RCM (nested dissection or minimum degree
// would beat it on a squat 3D mesh, at the cost of a general sparse factor),
// store anything outside the envelope, or serve the diagnostics, which still
// read the dense K (diagnostics.hpp) and so stay a tool for decks of hundreds
// of members, not tens of thousands.
//
// @design 2026-10-18 — replaces the dense K and dense LDL^T in solve()
// (docs/TODO.md §5, "No sparse solver").

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/linalg.hpp"

namespace loadpath {

class Skyline {
 public:
  // `first[i]` <= i is row i's first stored column.
  explicit Skyline(std::vector<std::size_t> first) : first_(std::move(first)) {
    const std::size_t n = first_.size();
    start_.assign(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i) {
      if (first_[i] > i) throw std::runtime_error("Skyline: first column past the diagonal");
      start_[i + 1] = start_[i] + (i - first_[i] + 1);
    }
    val_.assign(start_[n], 0.0);
  }

  std::size_t size() const { return first_.size(); }
  std::size_t stored() const { return val_.size(); }
  std::size_t first(std::size_t i) const { return first_[i]; }

  // Entry (i, j) of the lower triangle, j <= i and inside the envelope.
  double& at(std::size_t i, std::size_t j) { return val_[start_[i] + (j - first_[i])]; }
  double at(std::size_t i, std::size_t j) const { return val_[start_[i] + (j - first_[i])]; }

  // Add v to (i, j) and its mirror: the lower-triangle entry is what is kept.
  void add(std::size_t i, std::size_t j, double v) {
    if (j > i) std::swap(i, j);
    if (j < first_[i]) throw std::runtime_error("Skyline: entry outside the envelope");
    at(i, j) += v;
  }

  // In-place LDL^T: strictly-lower entries become L, the diagonal becomes D.
  void factor(double spd_pivot_tol = 1e-12) {
    reduce([&](std::size_t i, double aii, double d) {
      const double floor = spd_pivot_tol * (std::fabs(aii) > 0.0 ? std::fabs(aii) : 1.0);
      if (!(d > floor))
        throw std::runtime_error(
            "LDLT: matrix is not positive definite (non-positive pivot at "
            "index " +
            std::to_string(i) +
            "). The system is singular or indefinite — commonly an "
            "unconstrained / mechanism structure.");
      if (std::fabs(aii) > maxRatio_ * d) {
        maxRatio_ = std::fabs(aii) / d;
        maxRatioRow_ = i;
      }
      return d;
    });
    factored_ = true;
  }

  // In-place LDL^T of a matrix that need not be positive definite. Returns how
  // many pivots are negative, which is how many eigenvalues are (Sylvester's law
  // of inertia). No pivoting, so only for counting, not for solving.
  std::size_t countNegative() {
    std::size_t negative = 0;
    reduce([&](std::size_t, double aii, double d) {
      const double scale = std::fabs(aii) > 0.0 ? std::fabs(aii) : 1.0;
      if (std::fabs(d) < 1e-14 * scale) d = 1e-14 * scale;
      negative += d < 0.0;
      return d;
    });
    return negative;
  }

  // Largest |A_ii| / D_i seen while factoring (Nastran's MAXRATIO) and its row.
  double maxPivotRatio() const { return maxRatio_; }
  std::size_t maxPivotRatioRow() const { return maxRatioRow_; }

  // Solve A x = b with the factor.
  Vector solve(const Vector& b) const {
    if (!factored_) throw std::runtime_error("Skyline::solve before factor");
    const std::size_t n = size();
    if (b.size() != n) throw std::runtime_error("Skyline::solve: rhs size mismatch");
    Vector x = b;
    for (std::size_t i = 0; i < n; ++i) {  // L y = b
      double s = x[i];
      for (std::size_t k = first_[i]; k < i; ++k) s -= at(i, k) * x[k];
      x[i] = s;
    }
    for (std::size_t i = 0; i < n; ++i) x[i] /= at(i, i);  // D z = y
    for (std::size_t ii = n; ii-- > 0;) {                  // L^T x = z
      const double xi = x[ii];
      for (std::size_t k = first_[ii]; k < ii; ++k) x[k] -= at(ii, k) * xi;
    }
    return x;
  }

 private:
  // Sum of a[k] b[k], in eight running sums the compiler can keep in vector registers.
  static double dot(const double* a, const double* b, std::size_t n) {
    double part[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    std::size_t k = 0;
    for (; k + 8 <= n; k += 8)
      for (std::size_t l = 0; l < 8; ++l) part[l] += a[k + l] * b[k + l];
    double s = 0.0;
    for (; k < n; ++k) s += a[k] * b[k];
    for (double v : part) s += v;
    return s;
  }

  // Row-oriented Crout elimination; w holds L(i,k) D(k) for each row being reduced.
  // Eight rows go against the finished ones together, so a finished row is read from
  // memory once for the eight. pivot(i, A_ii, d) returns the D_i to keep, or throws.
  template <class Pivot>
  void reduce(Pivot pivot) {
    constexpr std::size_t kRows = 8;
    const std::size_t n = size();
    std::vector<double> w(kRows * n, 0.0);
    const auto eliminate = [&](std::size_t i, std::size_t j, double* wi) {
      const std::size_t k0 = std::max(first_[i], first_[j]);
      const double s = at(i, j) - (k0 < j ? dot(wi + k0, &at(j, k0), j - k0) : 0.0);
      wi[j] = s;
      at(i, j) = s / at(j, j);
    };
    for (std::size_t top = 0; top < n; top += kRows) {
      const std::size_t end = std::min(n, top + kRows);
      std::size_t lo = top;
      for (std::size_t i = top; i < end; ++i) lo = std::min(lo, first_[i]);
      for (std::size_t j = lo; j < top; ++j)
        for (std::size_t i = top; i < end; ++i)
          if (j >= first_[i]) eliminate(i, j, &w[(i - top) * n]);
      for (std::size_t i = top; i < end; ++i) {
        double* wi = &w[(i - top) * n];
        for (std::size_t j = std::max(top, first_[i]); j < i; ++j) eliminate(i, j, wi);
        const double aii = at(i, i);
        const std::size_t fi = first_[i];
        at(i, i) = pivot(i, aii, aii - (fi < i ? dot(wi + fi, &at(i, fi), i - fi) : 0.0));
      }
    }
  }

  std::vector<std::size_t> first_;
  std::vector<std::size_t> start_;
  std::vector<double> val_;
  bool factored_ = false;
  double maxRatio_ = 0.0;
  std::size_t maxRatioRow_ = 0;
};

// Reverse Cuthill-McKee order of a graph given as adjacency lists. Returns
// order[k] = the vertex numbered k. Each connected component is started from
// a pseudo-peripheral vertex (George and Liu 1979, above: repeat breadth-first
// searches from the farthest, lowest-degree vertex until the depth stops
// growing). Ties break on vertex index, so the order is deterministic.
//
// `anchor` (optional, one flag per vertex): when exactly one end of the
// pseudo-peripheral pair is anchored, Cuthill-McKee starts there, so after the
// reversal it is numbered LAST. The solver anchors supported nodes, so
// elimination runs from free ends toward the supports. That is a numerical
// choice, not a bandwidth one: a 10,000-element cantilever eliminated root
// first loses 2 % of its tip deflection to cancellation, and tip first loses
// nothing measurable (tests/test_skyline.cpp (E)).
inline std::vector<std::size_t> reverseCuthillMcKee(
    const std::vector<std::vector<std::size_t>>& adj,
    const std::vector<char>& anchor = std::vector<char>()) {
  const std::size_t n = adj.size();
  std::vector<std::size_t> order;
  order.reserve(n);
  std::vector<char> placed(n, 0);
  std::vector<std::size_t> level(n);
  auto byDegree = [&](std::size_t a, std::size_t b) {
    return adj[a].size() != adj[b].size() ? adj[a].size() < adj[b].size() : a < b;
  };
  // Breadth-first depth from `s` over unplaced vertices; `far` gets the
  // lowest-degree vertex of the last level.
  std::vector<std::size_t> seen(n, n);
  std::size_t stamp = 0;
  auto depthFrom = [&](std::size_t s, std::size_t& far) {
    ++stamp;
    std::queue<std::size_t> q;
    q.push(s);
    seen[s] = stamp;
    level[s] = 0;
    std::size_t depth = 0;
    far = s;
    while (!q.empty()) {
      const std::size_t v = q.front();
      q.pop();
      if (level[v] > depth || (level[v] == depth && byDegree(v, far))) {
        depth = level[v];
        far = v;
      }
      for (std::size_t u : adj[v])
        if (!placed[u] && seen[u] != stamp) {
          seen[u] = stamp;
          level[u] = level[v] + 1;
          q.push(u);
        }
    }
    return depth;
  };
  for (std::size_t root = 0; root < n; ++root) {
    if (placed[root]) continue;
    // Lowest-degree vertex of this component as the first guess.
    std::size_t start = root, far = root;
    depthFrom(root, far);
    for (std::size_t v = 0; v < n; ++v)
      if (!placed[v] && seen[v] == stamp && byDegree(v, start)) start = v;
    std::size_t depth = depthFrom(start, far);
    for (int it = 0; it < 8; ++it) {
      std::size_t far2 = far;
      const std::size_t d2 = depthFrom(far, far2);
      if (d2 <= depth) break;
      start = far;
      depth = d2;
      far = far2;
    }
    auto anchored = [&](std::size_t v) { return v < anchor.size() && anchor[v] != 0; };
    if (anchored(far) && !anchored(start)) start = far;
    // Cuthill-McKee from `start`.
    const std::size_t begin = order.size();
    order.push_back(start);
    placed[start] = 1;
    for (std::size_t h = begin; h < order.size(); ++h) {
      std::vector<std::size_t> next;
      for (std::size_t u : adj[order[h]])
        if (!placed[u]) { placed[u] = 1; next.push_back(u); }
      std::sort(next.begin(), next.end(), byDegree);
      order.insert(order.end(), next.begin(), next.end());
    }
  }
  std::reverse(order.begin(), order.end());
  return order;
}

}  // namespace loadpath

#endif  // LOADPATH_SKYLINE_HPP
