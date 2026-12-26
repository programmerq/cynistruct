#ifndef LOADPATH_SHELL_ELEMENT_HPP
#define LOADPATH_SHELL_ELEMENT_HPP

// shell_element.hpp — a flat four-node shell: a sheet that stretches, shears in
// its own plane, bends, and shears through its thickness. Six DOFs per node, in
// the beam element's order, so beams and shells join by sharing nodes.
//
// FOUR PARTS, one stiffness:
//   In-plane    bilinear quadrilateral with Wilson's four bending modes, made to
//               pass the patch test by evaluating their Jacobian at the centre
//               and scaling (Taylor, Beresford & Wilson 1976,
//               doi:10.1002/nme.1620100602). Condensed out inside the element.
//   Drilling    the nodal rotation about the normal is tied to the sheet's own
//               in-plane rotation by a penalty on their difference, stiffness
//               G t / 10 (Hughes & Brezzi 1989, doi:10.1016/0045-7825(89)90124-2). The
//               bending modes take part in it, so a beam joined in the plane of
//               the sheet turns with the sheet and not against a made-up spring.
//   Bending     bilinear rotations, 2 x 2 integration.
//   Shear       MITC4: transverse shear sampled at the four edge midpoints and
//               interpolated, which is what keeps a thin sheet from locking
//               (Dvorkin & Bathe 1984, doi:10.1108/eb023562).
//
// LAYERS. The element reads a ShellStiffness: the 6 x 6 matrix from mid-surface
// strain and curvature to force and moment per length, coupling included, and a
// 2 x 2 for transverse shear. isotropicShell() fills it for one uniform sheet.
// A laminate or sandwich fills the same struct, so it needs no new element.
//
// LOCAL FRAME. z is the normal, by the right hand from the node order; x runs
// from the middle of edge 4-1 to the middle of edge 2-3. Nodes that are not
// coplanar are joined to the mean plane by rigid links along the normal.
//
// What this deliberately does NOT do: large deflection, so a sheet past its
// buckling load reads too stiff; curved geometry (a curve is facets); triangles;
// thermal strain; a stress singularity at a point load, which only grows with
// refinement. Badly tapered elements are still stiff when bent in their plane
// (test_shell_element.cpp, the trapezoid rows): keep corners near 90 degrees.
//
// THE DRILLING STIFFNESS is a choice, not physics. At G t a coarse doubly curved
// sheet locks (hemisphere, 4 x 4: 0.14 of the published deflection). At G t / 1000
// a twisted strip goes soft (1.31 of it). At G t / 10 the twisted strip is within
// 0.4 % and the hemisphere reaches 0.58 at 4 x 4 and 0.94 at 8 x 8. The sweep is
// in docs/validation.md.
//
// @design 2026-12-27

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/linalg.hpp"

namespace loadpath {

// {Nx, Ny, Nxy, Mx, My, Mxy} = C {ex, ey, gxy, kx, ky, kxy}, {Qx, Qy} = S {gxz, gyz}.
// A point at height z strains by e + z k, so M is positive with tension on +z.
struct ShellStiffness {
  std::array<std::array<double, 6>, 6> C{};
  std::array<std::array<double, 2>, 2> S{};
  double drill = 0.0;  // N/mm, penalty on the drilling rotation
};

inline ShellStiffness isotropicShell(double E, double nu, double G, double t) {
  if (!(t > 0.0) || !std::isfinite(t)) throw std::runtime_error("shell: thickness must be > 0");
  if (!(E > 0.0) || !(G > 0.0) || !(nu > -1.0 && nu < 1.0))
    throw std::runtime_error("shell: needs E > 0, G > 0 and -1 < poisson < 1");
  ShellStiffness s;
  const double m = E / (1.0 - nu * nu);
  const double q[3][3] = {{m, nu * m, 0}, {nu * m, m, 0}, {0, 0, G}};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j) {
      s.C[i][j] = q[i][j] * t;
      s.C[3 + i][3 + j] = q[i][j] * t * t * t / 12.0;
    }
  s.S[0][0] = s.S[1][1] = 5.0 / 6.0 * G * t;
  s.drill = 0.1 * G * t;
  return s;
}

// The element's geometry: mean-plane frame (rows e1, e2, e3) and node positions
// in it. z is each node's height off the mean plane, zero for a flat element.
struct ShellGeometry {
  Mat3 R{};
  std::array<double, 4> x{}, y{}, z{};
  double area = 0.0;
};

inline ShellGeometry shellGeometry(const std::array<Vec3, 4>& p) {
  ShellGeometry g;
  const Vec3 d13 = vsub(p[2], p[0]), d24 = vsub(p[3], p[1]);
  const Vec3 n = vcross(d13, d24);
  const double twiceA = vnorm(n), size = vnorm(d13) * vnorm(d24);
  if (!(twiceA > 1e-9 * size)) throw std::runtime_error("shell: nodes enclose no area");
  const Vec3 e3 = {n[0] / twiceA, n[1] / twiceA, n[2] / twiceA};
  Vec3 a = vsub(d13, d24);  // (p2 + p3) - (p1 + p4), twice the mid-edge line
  const double off = vdot(a, e3);
  for (std::size_t k = 0; k < 3; ++k) a[k] -= off * e3[k];
  const double la = vnorm(a);
  const Vec3 e1 = {a[0] / la, a[1] / la, a[2] / la};
  g.R = {e1, vcross(e3, e1), e3};
  Vec3 c = {0, 0, 0};
  for (const Vec3& q : p)
    for (std::size_t k = 0; k < 3; ++k) c[k] += q[k] / 4.0;
  for (std::size_t i = 0; i < 4; ++i) {
    const Vec3 r = vsub(p[i], c);
    g.x[i] = vdot(g.R[0], r);
    g.y[i] = vdot(g.R[1], r);
    g.z[i] = vdot(g.R[2], r);
  }
  g.area = twiceA / 2.0;
  // Every corner must turn the same way, or the mapping folds over.
  for (std::size_t i = 0; i < 4; ++i) {
    const std::size_t j = (i + 1) % 4, k = (i + 2) % 4;
    const double turn = (g.x[j] - g.x[i]) * (g.y[k] - g.y[j]) - (g.y[j] - g.y[i]) * (g.x[k] - g.x[j]);
    if (!(turn > 1e-9 * size))
      throw std::runtime_error("shell: nodes must go around the edge in order and form a convex shape");
  }
  return g;
}

namespace detail_shell {

constexpr double kXi[4] = {-1, 1, 1, -1}, kEta[4] = {-1, -1, 1, 1};
constexpr std::size_t kDof = 24, kModes = 4, kAll = kDof + kModes;

struct Shape {
  std::array<double, 4> N{}, dx{}, dy{};  // values and x, y slopes
  double detJ = 0.0;
  double j[2][2] = {{0, 0}, {0, 0}};      // {{x,xi  y,xi}, {x,eta  y,eta}}
};

inline Shape shapeAt(const ShellGeometry& g, double xi, double eta) {
  Shape s;
  double dxi[4], deta[4];
  for (std::size_t i = 0; i < 4; ++i) {
    s.N[i] = 0.25 * (1 + kXi[i] * xi) * (1 + kEta[i] * eta);
    dxi[i] = 0.25 * kXi[i] * (1 + kEta[i] * eta);
    deta[i] = 0.25 * kEta[i] * (1 + kXi[i] * xi);
    s.j[0][0] += dxi[i] * g.x[i];
    s.j[0][1] += dxi[i] * g.y[i];
    s.j[1][0] += deta[i] * g.x[i];
    s.j[1][1] += deta[i] * g.y[i];
  }
  s.detJ = s.j[0][0] * s.j[1][1] - s.j[0][1] * s.j[1][0];
  for (std::size_t i = 0; i < 4; ++i) {
    s.dx[i] = (s.j[1][1] * dxi[i] - s.j[0][1] * deta[i]) / s.detJ;
    s.dy[i] = (-s.j[1][0] * dxi[i] + s.j[0][0] * deta[i]) / s.detJ;
  }
  return s;
}

// Strains at a point from the 24 mean-plane DOFs and the 4 bending modes. Rows:
// 0-2 mid-surface strain, 3-5 curvature, 6-7 transverse shear, 8 drilling gap.
using BMat = std::array<std::array<double, kAll>, 9>;

inline BMat strainMatrix(const ShellGeometry& g, double xi, double eta, double& detJ) {
  BMat B{};
  const Shape s = shapeAt(g, xi, eta);
  detJ = s.detJ;
  for (std::size_t i = 0; i < 4; ++i) {
    const std::size_t o = 6 * i;  // u v w rx ry rz
    B[0][o] = s.dx[i];
    B[1][o + 1] = s.dy[i];
    B[2][o] = s.dy[i];
    B[2][o + 1] = s.dx[i];
    B[3][o + 4] = s.dx[i];
    B[4][o + 3] = -s.dy[i];
    B[5][o + 4] = s.dy[i];
    B[5][o + 3] = -s.dx[i];
    B[8][o] = -0.5 * s.dy[i];
    B[8][o + 1] = 0.5 * s.dx[i];
    B[8][o + 5] = -s.N[i];
  }
  // Bending modes 1 - xi^2 and 1 - eta^2 in u, then in v.
  const Shape c = shapeAt(g, 0, 0);
  const double md[2][2] = {{-2 * xi, 0}, {0, -2 * eta}};
  for (std::size_t k = 0; k < 2; ++k) {
    const double dx = (c.j[1][1] * md[k][0] - c.j[0][1] * md[k][1]) / s.detJ;
    const double dy = (-c.j[1][0] * md[k][0] + c.j[0][0] * md[k][1]) / s.detJ;
    B[0][kDof + k] = dx;
    B[2][kDof + k] = dy;
    B[8][kDof + k] = -0.5 * dy;
    B[1][kDof + 2 + k] = dy;
    B[2][kDof + 2 + k] = dx;
    B[8][kDof + 2 + k] = 0.5 * dx;
  }
  // MITC4 transverse shear: the component along each edge, taken at its middle.
  std::array<double, kAll> gXi{}, gEta{};
  for (int side = -1; side <= 1; side += 2) {
    const Shape a = shapeAt(g, 0, side), b = shapeAt(g, side, 0);
    const double wa = 0.5 * (1 + side * eta), wb = 0.5 * (1 + side * xi);
    for (std::size_t i = 0; i < 4; ++i) {
      const std::size_t o = 6 * i;
      gXi[o + 2] += wa * 0.25 * kXi[i] * (1 + kEta[i] * side);
      gXi[o + 3] -= wa * a.j[0][1] * a.N[i];
      gXi[o + 4] += wa * a.j[0][0] * a.N[i];
      gEta[o + 2] += wb * 0.25 * kEta[i] * (1 + kXi[i] * side);
      gEta[o + 3] -= wb * b.j[1][1] * b.N[i];
      gEta[o + 4] += wb * b.j[1][0] * b.N[i];
    }
  }
  for (std::size_t a = 0; a < kDof; ++a) {
    B[6][a] = (s.j[1][1] * gXi[a] - s.j[0][1] * gEta[a]) / s.detJ;
    B[7][a] = (-s.j[1][0] * gXi[a] + s.j[0][0] * gEta[a]) / s.detJ;
  }
  return B;
}

constexpr double kGauss = 0.57735026918962576451;

}  // namespace detail_shell

// Global node DOFs -> mean-plane DOFs: rotate, then the rigid link to the plane.
inline Matrix shellTransform(const ShellGeometry& g) {
  Matrix T(24, 24, 0.0);
  for (std::size_t n = 0; n < 4; ++n) {
    const std::size_t o = 6 * n;
    for (std::size_t r = 0; r < 3; ++r)
      for (std::size_t c = 0; c < 3; ++c) T(o + r, o + c) = T(o + 3 + r, o + 3 + c) = g.R[r][c];
    for (std::size_t c = 0; c < 3; ++c) {  // the plane is -z from the node
      T(o, o + 3 + c) = -g.z[n] * g.R[1][c];
      T(o + 1, o + 3 + c) = g.z[n] * g.R[0][c];
    }
  }
  return T;
}

// Condensed 24 x 24 stiffness in the local frame, and the matrix that gives the
// four bending modes from the 24 DOFs (for stress recovery).
struct ShellMatrices {
  Matrix k{24, 24, 0.0};
  Matrix modes{4, 24, 0.0};
};

inline ShellMatrices shellLocalStiffness(const ShellGeometry& g, const ShellStiffness& s) {
  using namespace detail_shell;
  std::array<std::array<double, kAll>, kAll> K{};
  for (int gp = 0; gp < 4; ++gp) {
    double dJ = 0.0;
    const BMat B = strainMatrix(g, kGauss * kXi[gp], kGauss * kEta[gp], dJ);
    BMat DB{};
    for (std::size_t a = 0; a < kAll; ++a) {
      for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j) DB[i][a] += s.C[i][j] * B[j][a];
      for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j) DB[6 + i][a] += s.S[i][j] * B[6 + j][a];
      DB[8][a] = s.drill * B[8][a];
    }
    for (std::size_t r = 0; r < 9; ++r)
      for (std::size_t a = 0; a < kAll; ++a) {
        if (B[r][a] == 0.0) continue;
        for (std::size_t b = 0; b < kAll; ++b) K[a][b] += dJ * B[r][a] * DB[r][b];
      }
  }
  Matrix kmm(kModes, kModes, 0.0);
  for (std::size_t i = 0; i < kModes; ++i)
    for (std::size_t j = 0; j < kModes; ++j) kmm(i, j) = K[kDof + i][kDof + j];
  const LDLT f(kmm);
  ShellMatrices out;
  for (std::size_t b = 0; b < kDof; ++b) {
    Vector rhs(kModes);
    for (std::size_t i = 0; i < kModes; ++i) rhs[i] = -K[kDof + i][b];
    const Vector a = f.solve(rhs);
    for (std::size_t i = 0; i < kModes; ++i) out.modes(i, b) = a[i];
  }
  for (std::size_t a = 0; a < kDof; ++a)
    for (std::size_t b = 0; b < kDof; ++b) {
      double v = K[a][b];
      for (std::size_t i = 0; i < kModes; ++i) v += K[a][kDof + i] * out.modes(i, b);
      out.k(a, b) = v;
    }
  return out;
}

// Force and moment per length at one point, in the local frame.
struct ShellResultants {
  std::array<double, 3> N{};  // Nx, Ny, Nxy     N/mm, tension positive
  std::array<double, 3> M{};  // Mx, My, Mxy     N.mm/mm, tension on +z positive
  std::array<double, 2> Q{};  // Qx, Qy          N/mm
};

// Resultants at the four integration points from the 24 local DOFs.
inline std::array<ShellResultants, 4> shellResultants(const ShellGeometry& g, const ShellStiffness& s,
                                                      const Matrix& modes, const Vector& d) {
  using namespace detail_shell;
  std::array<double, kAll> q{};
  for (std::size_t a = 0; a < kDof; ++a) q[a] = d[a];
  for (std::size_t i = 0; i < kModes; ++i)
    for (std::size_t a = 0; a < kDof; ++a) q[kDof + i] += modes(i, a) * d[a];
  std::array<ShellResultants, 4> out{};
  for (std::size_t gp = 0; gp < 4; ++gp) {
    double dJ = 0.0;
    const BMat B = strainMatrix(g, kGauss * kXi[gp], kGauss * kEta[gp], dJ);
    double e[8] = {};
    for (std::size_t r = 0; r < 8; ++r)
      for (std::size_t a = 0; a < kAll; ++a) e[r] += B[r][a] * q[a];
    for (std::size_t i = 0; i < 6; ++i) {
      double v = 0.0;
      for (std::size_t j = 0; j < 6; ++j) v += s.C[i][j] * e[j];
      (i < 3 ? out[gp].N[i] : out[gp].M[i - 3]) = v;
    }
    for (std::size_t i = 0; i < 2; ++i) out[gp].Q[i] = s.S[i][0] * e[6] + s.S[i][1] * e[7];
  }
  return out;
}

// Share of a uniform load per area that each node takes: integral of N_i dA.
inline std::array<double, 4> shellNodeAreas(const ShellGeometry& g) {
  using namespace detail_shell;
  std::array<double, 4> a{};
  for (int gp = 0; gp < 4; ++gp) {
    const Shape s = shapeAt(g, kGauss * kXi[gp], kGauss * kEta[gp]);
    for (std::size_t i = 0; i < 4; ++i) a[i] += s.N[i] * s.detJ;
  }
  return a;
}

// von Mises stress of a plane state {sx, sy, txy}.
inline double planeVonMises(double sx, double sy, double txy) {
  return std::sqrt(sx * sx - sx * sy + sy * sy + 3.0 * txy * txy);
}

}  // namespace loadpath

#endif  // LOADPATH_SHELL_ELEMENT_HPP
