#ifndef LOADPATH_TEST_UTIL_HPP
#define LOADPATH_TEST_UTIL_HPP

// Minimal test harness: no framework, just a counter and check macros so each
// test is a plain main() returning nonzero on failure (CTest reads the code).

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace lptest {

inline int& failures() {
  static int f = 0;
  return f;
}

inline void report(bool ok, const std::string& what, double got, double exp) {
  if (!ok) {
    ++failures();
    std::printf("  FAIL: %s  (got %.12g, expected %.12g, diff %.3g)\n",
                what.c_str(), got, exp, got - exp);
  }
}

// Absolute closeness.
inline void check_near(double got, double exp, double tol,
                       const std::string& what) {
  report(std::fabs(got - exp) <= tol, what, got, exp);
}

// Relative closeness (falls back to absolute near zero).
inline void check_rel(double got, double exp, double rtol,
                      const std::string& what) {
  const double denom = std::max(std::fabs(exp), 1e-30);
  const bool ok = (std::fabs(exp) < 1e-14)
                      ? std::fabs(got - exp) <= rtol
                      : std::fabs(got - exp) / denom <= rtol;
  report(ok, what, got, exp);
}

inline void check_true(bool cond, const std::string& what) {
  if (!cond) {
    ++failures();
    std::printf("  FAIL: %s (condition false)\n", what.c_str());
  }
}

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("PASS: %s\n", name);
    return 0;
  }
  std::printf("FAILED: %s (%d failure(s))\n", name, failures());
  return 1;
}

}  // namespace lptest

#endif  // LOADPATH_TEST_UTIL_HPP
