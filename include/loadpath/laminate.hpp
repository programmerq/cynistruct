#ifndef LOADPATH_LAMINATE_HPP
#define LOADPATH_LAMINATE_HPP

// laminate.hpp — a stack of bonded layers (fibre plies, foam or honeycomb core,
// metal faces) turned into the stiffness the shell element reads, and the
// element's forces turned back into stress in each layer.
//
// Classical lamination: strain is linear through the whole thickness, each layer
// is in plane stress and orthotropic about its own fibre direction. The 6 x 6 then
// couples stretching to bending wherever the stack is not symmetric.
//
// TRANSVERSE SHEAR. Shear stress is not uniform through a stack: a sandwich carries
// nearly all of it in the core. So it is worked out by equilibrium. A bending
// moment that changes along x at rate Q changes each layer's direct stress, and the
// shear stress that balances the change follows by integrating up from the bottom
// face. S is the stiffness with the same energy. For one uniform sheet it is
// 5/6 G t; for thin faces on a core it is Gc (hc + tf)^2 / hc.
// It takes Qx as coming from Mx alone and Qy from My alone, along the laminate's own
// axes. For a stack of skew layers that choice of axes has a small effect.
//
// CONVENTIONS. Layers run from the -z face to the +z face, z the element's normal.
// Angles are in degrees from the laminate's 0 direction, positive turning about +z.
//
// What this deliberately does NOT do:
//   - failure: layer_failure.hpp judges the stresses found here;
//   - peel, or stress concentrations at free edges, holes and joints;
//   - crushing of the core, or wrinkling of a face on it. Both can come before
//     the buckling that buckling.hpp finds;
//   - a stiff layer bending on its own over a very soft one. Two 2.1 mm glass
//     plies on 1.1 MPa film come out about 20% too soft pressed on the face, and
//     their buckling load falls without limit as the mesh is refined. Give each
//     stiff layer a sheet of its own there (experiments/windshield_frame.py);
//   - heat, moisture, or stress left by curing;
//   - the coupling of mass to rotation where an unsymmetric stack has layers of
//     different density.
//
// @design 2026-12-30

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"
#include "loadpath/shell_element.hpp"

namespace loadpath {

inline const Laminate& findLaminate(const Model& m, LaminateId id) {
  if (id < 0 || static_cast<std::size_t>(id) >= m.laminates.size())
    throw std::runtime_error("unknown laminate " + std::to_string(id));
  return m.laminates[static_cast<std::size_t>(id)];
}

inline double laminateThickness(const Laminate& l) {
  double t = 0;
  for (const Ply& p : l.plies) t += p.t;
  return t;
}

namespace detail_laminate {

using M3 = std::array<std::array<double, 3>, 3>;
using M2 = std::array<std::array<double, 2>, 2>;

inline const Material& plyMaterial(const Model& m, const Ply& p) {
  if (p.material < 0 || static_cast<std::size_t>(p.material) >= m.materials.size())
    throw std::runtime_error("laminate: a layer has no material");
  return m.materials[static_cast<std::size_t>(p.material)];
}

// Elastic constants of a layer in its own axes, 1 along the fibres.
struct Constants {
  double E1 = 0, E2 = 0, nu12 = 0, G12 = 0, G13 = 0, G23 = 0;
};

inline Constants constants(const Material& m) {
  Constants c{m.E, m.E, m.nu, m.shearModulus(), m.shearModulus(), m.shearModulus()};
  if (m.ply.has_value()) c.E2 = m.ply->E2, c.G13 = m.ply->G13, c.G23 = m.ply->G23;
  if (!(c.E1 > 0 && c.E2 > 0 && c.G12 > 0 && c.G13 > 0 && c.G23 > 0) || !(c.nu12 * c.nu12 < c.E1 / c.E2))
    throw std::runtime_error("laminate: every layer needs E, G > 0 and poisson^2 < E1 / E2");
  return c;
}

// {s1, s2, t12} = Q {e1, e2, g12}.
inline M3 layerStiffness(const Constants& c) {
  const double nu21 = c.nu12 * c.E2 / c.E1, d = 1 - c.nu12 * nu21;
  return {{{c.E1 / d, c.nu12 * c.E2 / d, 0}, {c.nu12 * c.E2 / d, c.E2 / d, 0}, {0, 0, c.G12}}};
}

// Strain {ex, ey, gxy} in axes turned by `angle` from x to y.
inline M3 strainTurn(double angle) {
  const double c = std::cos(angle), s = std::sin(angle);
  return {{{c * c, s * s, c * s}, {s * s, c * c, -c * s}, {-2 * c * s, 2 * c * s, c * c - s * s}}};
}

// R^T Q R: a stiffness given in axes turned by `angle`, seen from x, y.
inline M3 turnBack(const M3& q, double angle) {
  const M3 r = strainTurn(angle);
  M3 out{};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      for (std::size_t k = 0; k < 3; ++k)
        for (std::size_t l = 0; l < 3; ++l) out[i][j] += r[k][i] * q[k][l] * r[l][j];
  return out;
}

inline M2 turnBack(const M2& q, double angle) {
  const double c = std::cos(angle), s = std::sin(angle);
  const double r[2][2] = {{c, s}, {-s, c}};
  M2 out{};
  for (std::size_t i = 0; i < 2; ++i)
    for (std::size_t j = 0; j < 2; ++j)
      for (std::size_t k = 0; k < 2; ++k)
        for (std::size_t l = 0; l < 2; ++l) out[i][j] += r[k][i] * q[k][l] * r[l][j];
  return out;
}

inline double radians(double degrees) { return degrees * std::acos(-1.0) / 180.0; }

// C^-1, column by column.
inline Matrix compliance(const ShellStiffness& s) {
  Matrix c(6, 6);
  for (std::size_t i = 0; i < 6; ++i)
    for (std::size_t j = 0; j < 6; ++j) c(i, j) = s.C[i][j];
  const LDLT f(c);
  Matrix out(6, 6);
  for (std::size_t j = 0; j < 6; ++j) {
    Vector e(6, 0.0);
    e[j] = 1;
    const Vector x = f.solve(e);
    for (std::size_t i = 0; i < 6; ++i) out(i, j) = x[i];
  }
  return out;
}

}  // namespace detail_laminate

// The stack's stiffness in its own axes, x along the 0 direction.
inline ShellStiffness laminateStiffness(const Model& m, const Laminate& l) {
  using namespace detail_laminate;
  if (l.plies.empty()) throw std::runtime_error("laminate: no layers");
  std::vector<M3> Q;
  std::vector<double> z = {-0.5 * laminateThickness(l)};
  ShellStiffness s;
  for (const Ply& p : l.plies) {
    if (!(p.t > 0) || !std::isfinite(p.t)) throw std::runtime_error("laminate: every layer needs a thickness > 0");
    Q.push_back(turnBack(layerStiffness(constants(plyMaterial(m, p))), radians(p.angleDeg)));
    const double a = z.back(), b = a + p.t;
    z.push_back(b);
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j) {
        const double q = Q.back()[i][j];
        s.C[i][j] += q * (b - a);
        s.C[i][3 + j] += q * (b * b - a * a) / 2;
        s.C[3 + i][j] += q * (b * b - a * a) / 2;
        s.C[3 + i][3 + j] += q * (b * b * b - a * a * a) / 3;
      }
  }

  // Strain and curvature rates under dMx/dx = 1 (Qx = 1), then dMy/dy = 1 (Qy = 1).
  const Matrix inv = compliance(s);
  M2 flex{};             // energy per unit area: Q^T flex Q / 2
  double carried[2][2] = {};  // {txz, tyz} at the bottom of the layer, per unit {Qx, Qy}
  for (std::size_t k = 0; k < l.plies.size(); ++k) {
    const Constants c = constants(plyMaterial(m, l.plies[k]));
    const M2 G = turnBack(M2{{{c.G13, 0}, {0, c.G23}}}, radians(l.plies[k].angleDeg));
    const double det = G[0][0] * G[1][1] - G[0][1] * G[1][0];
    const M2 g = {{{G[1][1] / det, -G[0][1] / det}, {-G[1][0] / det, G[0][0] / det}}};
    // Stress rate at height z for load q, component i of {sx, sy, txy}: b + a z.
    double at[2][3] = {}, slope[2][3] = {};
    for (std::size_t q = 0; q < 2; ++q)
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
          at[q][i] += Q[k][i][j] * inv(j, 3 + q);
          slope[q][i] += Q[k][i][j] * inv(3 + j, 3 + q);
        }
    auto shear = [&](double h, double out[2][2]) {  // out[direction][load]
      const double lo = z[k];
      for (std::size_t q = 0; q < 2; ++q)
        for (std::size_t d = 0; d < 2; ++d) {
          const std::size_t i = d == q ? q : 2;  // direct stress, or in-plane shear
          out[d][q] = carried[d][q] - at[q][i] * (h - lo) - slope[q][i] * (h * h - lo * lo) / 2;
        }
    };
    const double half = 0.5 * (z[k + 1] - z[k]), mid = 0.5 * (z[k + 1] + z[k]);
    const double x[3] = {-std::sqrt(0.6), 0, std::sqrt(0.6)}, w[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};
    double t[2][2];
    for (int gp = 0; gp < 3; ++gp) {
      shear(mid + half * x[gp], t);
      for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j)
          for (std::size_t a = 0; a < 2; ++a)
            for (std::size_t b = 0; b < 2; ++b) flex[i][j] += half * w[gp] * t[a][i] * g[a][b] * t[b][j];
    }
    shear(z[k + 1], t);
    for (std::size_t a = 0; a < 2; ++a)
      for (std::size_t b = 0; b < 2; ++b) carried[a][b] = t[a][b];
  }
  const double det = flex[0][0] * flex[1][1] - flex[0][1] * flex[1][0];
  s.S = {{{flex[1][1] / det, -flex[0][1] / det}, {-flex[1][0] / det, flex[0][0] / det}}};
  // Shear stiffness averaged over every direction: G t for a uniform sheet.
  s.drill = 0.1 * (s.C[0][0] + s.C[1][1] - 2 * s.C[0][1] + 4 * s.C[2][2]) / 8;
  return s;
}

// The same stiffness seen from axes in which the 0 direction lies at `angle`
// [rad], x to y.
inline ShellStiffness turnLaminate(const ShellStiffness& s, double angle) {
  using namespace detail_laminate;
  ShellStiffness out = s;
  for (std::size_t bi = 0; bi < 6; bi += 3)
    for (std::size_t bj = 0; bj < 6; bj += 3) {
      M3 q{};
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) q[i][j] = s.C[bi + i][bj + j];
      q = turnBack(q, angle);
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) out.C[bi + i][bj + j] = q[i][j];
    }
  out.S = turnBack(s.S, angle);
  return out;
}

// Angle [rad] from an element's local x to the laminate's 0 direction, laid flat on
// the element. No direction given means local x itself.
inline double laminateAngle(const Mat3& R, const std::array<double, 3>& direction) {
  const double size = vnorm(direction);
  if (size == 0) return 0;
  const double x = vdot(R[0], direction), y = vdot(R[1], direction);
  if (!(std::hypot(x, y) > 1e-3 * size))
    throw std::runtime_error("its laminate direction points along its normal");
  return std::atan2(y, x);
}

// Stiffness of any shell of the model, in its local axes.
inline ShellStiffness shellStiffness(const Model& m, const Shell& sh, const ShellGeometry& g) {
  if (sh.laminate.has_value())
    return turnLaminate(laminateStiffness(m, findLaminate(m, *sh.laminate)), laminateAngle(g.R, sh.direction));
  if (sh.material < 0 || static_cast<std::size_t>(sh.material) >= m.materials.size())
    throw std::runtime_error("unknown material " + std::to_string(sh.material));
  const Material& mat = m.materials[static_cast<std::size_t>(sh.material)];
  if (mat.ply.has_value()) throw std::runtime_error("its material is a ply; put it in a laminate");
  return isotropicShell(mat.E, mat.nu, mat.shearModulus(), sh.t);
}

// Mass of a sheet per unit area [tonne/mm^2], and its second moment about the
// middle surface [tonne].
struct SheetMass {
  double area = 0, turning = 0;
  bool complete = true;  // every layer has a density
};

inline SheetMass sheetMass(const Model& m, const Shell& sh) {
  SheetMass out;
  auto add = [&](const std::optional<double>& density, double a, double b) {
    if (!density.has_value() || !(*density > 0)) {
      out.complete = false;
      return;
    }
    out.area += *density * (b - a);
    out.turning += *density * (b * b * b - a * a * a) / 3;
  };
  if (!sh.laminate.has_value()) {
    if (sh.material < 0 || static_cast<std::size_t>(sh.material) >= m.materials.size())
      throw std::runtime_error("shell: unknown material " + std::to_string(sh.material));
    add(m.materials[static_cast<std::size_t>(sh.material)].density, -sh.t / 2, sh.t / 2);
    return out;
  }
  const Laminate& l = findLaminate(m, *sh.laminate);
  double z = -0.5 * laminateThickness(l);
  for (const Ply& p : l.plies) {
    add(detail_laminate::plyMaterial(m, p).density, z, z + p.t);
    z += p.t;
  }
  return out;
}

// Stress in one layer at one of its faces, in its own axes: along its fibres,
// across them, and in-plane shear [MPa].
struct PlyStress {
  std::size_t ply = 0;
  bool top = false;
  std::array<double, 3> s{};
};

// Every layer's two faces, from forces in the element's local axes. `angle` is
// laminateAngle().
inline std::vector<PlyStress> plyStresses(const Model& m, const Laminate& l, double angle, const ShellResultants& r) {
  using namespace detail_laminate;
  const Matrix inv = compliance(turnLaminate(laminateStiffness(m, l), angle));
  const double f[6] = {r.N[0], r.N[1], r.N[2], r.M[0], r.M[1], r.M[2]};
  double e[6] = {};
  for (std::size_t i = 0; i < 6; ++i)
    for (std::size_t j = 0; j < 6; ++j) e[i] += inv(i, j) * f[j];
  std::vector<PlyStress> out;
  double z = -0.5 * laminateThickness(l);
  for (std::size_t k = 0; k < l.plies.size(); ++k) {
    const M3 q = layerStiffness(constants(plyMaterial(m, l.plies[k])));
    const M3 turn = strainTurn(angle + radians(l.plies[k].angleDeg));
    for (int face = 0; face < 2; ++face) {
      const double h = z + face * l.plies[k].t;
      PlyStress p{k, face == 1, {}};
      for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
          for (std::size_t n = 0; n < 3; ++n) p.s[i] += q[i][j] * turn[j][n] * (e[n] + h * e[3 + n]);
      out.push_back(p);
    }
    z += l.plies[k].t;
  }
  return out;
}

}  // namespace loadpath

#endif  // LOADPATH_LAMINATE_HPP
