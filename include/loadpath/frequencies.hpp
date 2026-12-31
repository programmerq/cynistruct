#ifndef LOADPATH_FREQUENCIES_HPP
#define LOADPATH_FREQUENCIES_HPP

// frequencies.hpp — the natural frequencies of an unloaded structure and the shapes
// it vibrates in: K v = w^2 M v.
//
// The mass is spread along each element by the same shapes as its stiffness:
//
//   beam    the cubic beam's, both planes, and twist about its axis with
//           density (Iy + Iz); a taper's area is linear along it
//   sheet   density t along each direction, density t^3 / 12 about each axis
//   masses  the deck's point masses, as translation only
//
// A member not lying in a sheet's mesh is cut into four, so that it can vibrate
// between its ends. modes.hpp finds the frequencies and counts that none was missed.
//
// Nothing need hold the structure. A free body's rigid motions come out at 0 Hz and
// are counted, not listed. A supported structure with any is a mechanism.
//
// PANELS RIDING ALONG. A thin flat panel drums at a few Hz, long before the
// structure it belongs to bends or twists, and a body has dozens. bodyFrequencies()
// leaves the drumming out: it moves each panel's mass to its four corners, as
// though the panel were one element of the same mass and stayed flat between them.
// Weight and turning inertia stay exact and so does every stiffness, but the sheet
// between the corners has nothing left to vibrate. This is an idealisation. In the
// real thing a panel that drums near a body frequency splits it into several.
//
// What this deliberately does NOT do:
//   - stiffen or soften with load: tension does not raise a frequency here;
//   - damping, or the response to a shaking force;
//   - a beam's rotary inertia in bending, so a stubby member's higher
//     frequencies read high (shear flexibility counts where a section gives it);
//   - the swinging of a point mass about its own centre: give it no size.
//
// UNITS: N, mm, tonne, so K / M is in (rad/s)^2.
//
// @design 2026-12-27

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/mass_model.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/modes.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

struct VibrationMode {
  double hz = 0;
  double residual = 0;
  Vector shape;  // global DOFs of Vibration::model, largest translation 1
  double moving = 0;  // share of the mass that moves with it, 0 to 1: see movingShare
};

// How much of the mass takes part in a shape: (sum m u^2)^2 / (M sum m u^4), with u
// how far each node moves. 1 when everything moves alike, n / N when n of N equal
// masses do and the rest stand still. A supported bar bending has 2/3.
inline double movingShare(const MassModel& mass, const Vector& shape) {
  double two = 0, four = 0, all = 0;
  for (std::size_t n = 0; n < mass.nodeMass.size(); ++n) {
    double u = 0;
    for (std::size_t d = 0; d < 3; ++d) u += shape[6 * n + d] * shape[6 * n + d];
    all += mass.nodeMass[n], two += mass.nodeMass[n] * u, four += mass.nodeMass[n] * u * u;
  }
  return four > 0 ? two * two / (all * four) : 0;
}

struct Vibration : CutModel {
  std::vector<VibrationMode> modes;  // lowest first, rigid motions left out
  std::size_t rigid = 0;             // motions that nothing resists
  std::size_t missed = 0;            // frequencies counted but not found
  bool converged = false;
  double mass = 0;                   // tonne
  std::size_t massless = 0;          // members and sheets whose material has no density
  bool riding = false;               // panels' mass moved to their corners
  std::size_t looseCorners = 0;      // of those, panels with a corner nothing holds flat
  std::size_t looseShells = 0;       // sheet elements in no panel, which can still drum
  bool trustworthy() const { return converged && missed == 0; }
};

// Mass of a beam whose area runs from A1 to A2, local DOFs. Four Gauss points make
// it exact.
inline Matrix beamMass(double density, double A1, double A2, double L, double polarRadiusSq) {
  Matrix m(12, 12, 0.0);
  const double p = std::sqrt(3.0 / 7 - 2.0 / 7 * std::sqrt(1.2)), q = std::sqrt(3.0 / 7 + 2.0 / 7 * std::sqrt(1.2));
  const double wp = (18 + std::sqrt(30.0)) / 36, wq = (18 - std::sqrt(30.0)) / 36;
  const double at[4] = {-q, -p, p, q}, weight[4] = {wq, wp, wp, wq};
  for (int g = 0; g < 4; ++g) {
    const double x = 0.5 * (1 + at[g]), w = 0.5 * L * weight[g] * density * (A1 + (A2 - A1) * x);
    const double a = 1 - 3 * x * x + 2 * x * x * x, b = L * x * (1 - x) * (1 - x), c = 1 - a, d = L * x * x * (x - 1);
    const Vector u = {1 - x, 0, 0, 0, 0, 0, x, 0, 0, 0, 0, 0};
    const Vector v = {0, a, 0, 0, 0, b, 0, c, 0, 0, 0, d};
    const Vector z = {0, 0, a, 0, -b, 0, 0, 0, c, 0, -d, 0};
    const Vector t = {0, 0, 0, 1 - x, 0, 0, 0, 0, 0, x, 0, 0};
    for (std::size_t i = 0; i < 12; ++i)
      for (std::size_t j = 0; j < 12; ++j)
        m(i, j) += w * (u[i] * u[j] + v[i] * v[j] + z[i] * z[j] + polarRadiusSq * t[i] * t[j]);
  }
  return m;
}

// Mass of a sheet. The same about every axis, so local and global agree.
inline Matrix shellMass(const ShellGeometry& g, const SheetMass& sheet) {
  using namespace detail_shell;
  Matrix m(kDof, kDof, 0.0);
  for (std::size_t gp = 0; gp < 4; ++gp) {
    const double xi = kGauss * kXi[gp], eta = kGauss * kEta[gp], w = shapeAt(g, xi, eta).detJ;
    double n[4];
    for (std::size_t i = 0; i < 4; ++i) n[i] = 0.25 * (1 + kXi[i] * xi) * (1 + kEta[i] * eta);
    for (std::size_t i = 0; i < 4; ++i)
      for (std::size_t j = 0; j < 4; ++j)
        for (std::size_t c = 0; c < 6; ++c) m(6 * i + c, 6 * j + c) += w * n[i] * n[j] * (c < 3 ? sheet.area : sheet.turning);
  }
  return m;
}

// The lowest `count` natural frequencies above zero. The model's loads are ignored.
// With `riding`, those panels carry their mass at their corners; bodyFrequencies()
// is the way to ask for that.
inline Vibration vibrate(const Model& m, std::size_t count = 6, int pieces = 4,
                         const std::vector<Panel>* riding = nullptr) {
  if (count < 1 || count > 20) throw std::runtime_error("vibrate: ask for 1 to 20 modes");
  Vibration out;
  static_cast<CutModel&>(out) = cutMembers(m, pieces);
  const Model& c = out.model;
  out.mass = buildMassModel(m).total();
  if (!(out.mass > 0)) throw std::runtime_error("vibrate: nothing here has mass; give a material density_kg_m3");
  for (const Member& mem : m.members) out.massless += !(memberSelfMassTonne(m, mem) > 0);
  for (const Shell& s : m.shells) out.massless += !sheetMass(m, s).complete;

  const DofMap dm(c);
  const std::vector<ElementCache> cache = buildElements(c);
  std::vector<ShellCache> shells = buildShells(c, dm);
  std::vector<Matrix> g;
  for (std::size_t i = 0; i < cache.size(); ++i) {
    const Member& mem = c.members[i];
    const Node &a = findNode(c, mem.fromNode), &b = findNode(c, mem.toNode);
    const Section& s = findSection(c, mem.section);
    const double A2 = mem.sectionEnd ? findSection(c, *mem.sectionEnd).A : s.A;
    const double L = vnorm({b.x - a.x, b.y - a.y, b.z - a.z});
    const Matrix local = beamMass(findMaterial(c, mem.material).density.value_or(0.0), s.A, A2, L, (s.Iy + s.Iz) / s.A);
    g.push_back(globalStiffness(local, cache[i].toBeam * cache[i].T));
  }
  for (std::size_t i = 0; i < shells.size(); ++i)
    g.push_back(shellMass(shells[i].geometry, sheetMass(c, c.shells[i])));
  std::vector<double> own(g.size(), 0.0);  // each element's mass, before any moves off it
  for (std::size_t e = 0; e < g.size(); ++e)
    for (std::size_t i = 0; i < g[e].rows(); ++i)
      if (i % 6 < 3) own[e] += g[e](i, i);
  std::vector<std::array<NodeId, 4>> corners;
  if (riding) {
    out.riding = true;
    out.looseShells = shells.size();
    for (const Panel& p : *riding) {
      std::array<Vec3, 4> at{};
      for (std::size_t k = 0; k < 4; ++k) {
        const Node& n = findNode(c, p.corners[k]);
        at[k] = {n.x, n.y, n.z};
      }
      const std::size_t first = static_cast<std::size_t>(p.first), n = static_cast<std::size_t>(p.nx * p.ny);
      SheetMass sheet = sheetMass(c, c.shells.at(first));
      sheet.turning = 0;
      corners.push_back(p.corners);
      g.push_back(shellMass(shellGeometry(at), sheet));
      for (std::size_t e = first; e < first + n; ++e) g[cache.size() + e] = Matrix(24, 24, 0.0);
      out.looseShells -= n;
    }
  }
  const System sys = buildSystem(c, dm, cache, shells, corners);
  // A point mass rides on any one element at its node.
  for (const PointMass& pm : c.masses) {
    const std::size_t dof = dm.dof(pm.node, 0);
    bool placed = false;
    for (std::size_t e = 0; e < g.size() && !placed; ++e)
      for (std::size_t i = 0; i < sys.maps[e].size() && !placed; i += 6)
        if (sys.maps[e][i] == dof) {
          for (std::size_t d = 0; d < 3; ++d) g[e](i + d, i + d) += pm.mass;
          placed = true;
        }
    if (!placed) throw std::runtime_error("vibrate: a point mass sits on a node that nothing joins");
  }
  for (std::size_t e = 0; e < g.size(); ++e) sys.toFrame(g[e], sys.maps[e]);

  // The elements' own typical w^2, times a millionth: nothing a structure does is
  // slower than a millionth of this. Typical goes by mass, or stiff joints that weigh
  // next to nothing would set it.
  double k = 0, mass = 0, light = 0, slow = 0;
  for (std::size_t e = 0; e < g.size(); ++e) {
    double ke = 0;
    for (std::size_t i = 0; i < g[e].rows(); ++i)
      if (i % 6 < 3) ke += sys.kElem[e](i, i), mass += g[e](i, i);
    k += ke;
    if (e < own.size() && ke > 0) light += own[e], slow += own[e] * own[e] / ke;
  }
  // What rounding in K alone gives a motion that nothing resists: digits of the
  // stiffest joints, over the whole mass. No w^2 near it means anything.
  const double noise = 2.2e-16 * k / mass;
  const double offset = std::max(1e-6 * (slow > 0 ? std::min(k / mass, light / slow) : k / mass), 1e4 * noise);
  const double still = std::max(1e-6 * offset, noise);  // slower than this is not moving

  // Held: start at zero. Supports need not hold everything: half of a free body has
  // them along its centre plane. Among very stiff joints rounding can hide that from
  // the pivots, so a motion that nothing resists is looked for in the answer too.
  EigenModes found;
  bool held = !c.bcs.empty();
  if (held) {
    try {
      found = lowestModes(sys, g, count);
      held = found.pivotRatio < 1e10;  // Skyline gives up at 1e12
      for (const EigenMode& e : found.modes) held = held && e.value > still;
    } catch (const std::runtime_error&) {
      held = false;
    }
  }
  // Not held: start below zero by that offset, so that K still factorises. That much offset costs digits in a very low frequency,
  // so one below a hundredth of it (in Hz) is not vouched for.
  bool blurred = false;
  if (!held) {
    for (std::size_t want = count;;) {
      found = lowestModes(sys, g, want, -offset, 6);
      out.rigid = 0;
      for (const EigenMode& e : found.modes) out.rigid += e.value < still;
      if (found.modes.size() < want || want >= count + out.rigid) break;
      want = count + out.rigid;
      if (want > 26) throw std::runtime_error("vibrate: too many motions that nothing resists; run --diagnose");
    }
    blurred = out.rigid < found.modes.size() && found.modes[out.rigid].value < std::max(1e-4 * offset, 100 * noise);
  }
  const MassModel lumps = buildMassModel(c);
  for (std::size_t i = out.rigid; i < found.modes.size(); ++i) {
    const double moving = movingShare(lumps, found.modes[i].shape);
    out.modes.push_back({std::sqrt(found.modes[i].value) / (2 * std::acos(-1.0)), found.modes[i].residual, std::move(found.modes[i].shape), moving});
  }
  out.missed = found.missed;
  out.converged = found.converged && !blurred;
  return out;
}

// How many panels have a corner that nothing holds flat: no member, support, or
// sheet at more than 20 degrees.
inline std::size_t looseCornerPanels(const ModelDoc& doc) {
  const Model& m = doc.model;
  std::set<NodeId> held;
  for (const Member& mem : m.members) held.insert(mem.fromNode), held.insert(mem.toNode);
  for (const BoundaryCondition& bc : m.bcs)
    if (bc.fixed[0] || bc.fixed[1] || bc.fixed[2]) held.insert(bc.node);
  std::map<NodeId, Vec3> normal;
  for (const Shell& s : m.shells) {
    std::array<Vec3, 4> p{};
    for (std::size_t k = 0; k < 4; ++k) {
      const Node& n = m.nodes[static_cast<std::size_t>(s.nodes[k])];
      p[k] = {n.x, n.y, n.z};
    }
    const Vec3 z = shellGeometry(p).R[2];
    for (NodeId n : s.nodes)
      if (std::fabs(vdot(normal.emplace(n, z).first->second, z)) < 0.94) held.insert(n);
  }
  std::size_t count = 0;
  for (const Panel& p : doc.panels) {
    bool loose = false;
    for (NodeId n : p.corners) loose = loose || !held.count(n);
    count += loose;
  }
  return count;
}

// The lowest frequencies of the structure as a whole, its panels riding along
// without drumming (see the top of this file).
inline Vibration bodyFrequencies(const ModelDoc& doc, std::size_t count = 6, int pieces = 4) {
  if (doc.panels.empty())
    throw std::runtime_error("no panels here to stop drumming; only sheets given under panels: can ride along");
  Vibration out = vibrate(doc.model, count, pieces, &doc.panels);
  out.looseCorners = looseCornerPanels(doc);
  return out;
}

inline std::string vibrationText(const ModelDoc& doc, const Vibration& v) {
  std::ostringstream o;
  char s[200];
  std::snprintf(s, sizeof s, "natural frequencies in Hz, how much of the mass moves, and what moves most (mass %.4g kg):\n", v.mass * 1000);
  o << s;
  for (const VibrationMode& m : v.modes) {
    std::snprintf(s, sizeof s, "  %-12.5g %3.0f%%  %s\n", m.hz, 100 * m.moving, modePlace(doc, v, m.shape).c_str());
    o << s;
  }
  if (v.riding) o << "panels ride along on their corners and do not drum: an idealisation, for finding the body's own modes\n";
  if (v.looseCorners)
    o << v.looseCorners << " panels have a corner nothing holds flat, so the sheet can still drum there; make one panel of\n"
      << "  each stretch of sheet between real supports\n";
  if (v.riding && v.looseShells) o << v.looseShells << " sheet elements belong to no panel and can still drum\n";
  if (v.rigid && doc.model.bcs.empty()) o << "nothing holds this structure: " << v.rigid << " rigid motions at 0 Hz left out\n";
  else if (v.rigid) o << "MECHANISM: " << v.rigid << " motions that nothing resists, at 0 Hz, left out. Run --diagnose.\n";
  if (!v.converged) o << "NOT CONVERGED: do not use these frequencies.\n";
  if (v.missed) o << "INCOMPLETE: " << v.missed << " lower frequencies exist that are not listed.\n";
  if (v.trustworthy()) o << "checked by count: no lower frequency was missed\n";
  if (v.massless) o << "NO DENSITY: " << v.massless << " members or sheets weigh nothing here, so frequencies read high\n";
  if (!doc.model.shells.empty()) o << "sheets read high on a coarse mesh: refine until the frequencies settle\n";
  o << "unloaded and undamped\n";
  return o.str();
}

inline std::string vibrationJson(const ModelDoc& doc, const Vibration& v) {
  using detail_report::jesc;
  using detail_report::jnum;
  std::ostringstream o;
  o << "{\"schema\":\"loadpath-frequencies/1\",\"trustworthy\":" << (v.trustworthy() ? "true" : "false")
    << ",\"mass_kg\":" << jnum(v.mass * 1000) << ",\"rigid_motions\":" << v.rigid << ",\"without_density\":" << v.massless
    << ",\"panels_ride\":" << (v.riding ? "true" : "false") << ",\"loose_corners\":" << v.looseCorners
    << ",\"modes\":[";
  for (std::size_t k = 0; k < v.modes.size(); ++k) {
    const VibrationMode& m = v.modes[k];
    o << (k ? "," : "") << "{\"hz\":" << jnum(m.hz) << ",\"moving\":" << jnum(m.moving) << ",\"at\":\"" << jesc(modePlace(doc, v, m.shape)) << "\",\"shape\":{";
    for (std::size_t n = 0; n < doc.model.nodes.size(); ++n) {
      o << (n ? "," : "") << "\"" << jesc(doc.nodeLabel[n]) << "\":[";
      for (std::size_t d = 0; d < 6; ++d) o << (d ? "," : "") << jnum(m.shape[6 * n + d]);
      o << "]";
    }
    o << "}}";
  }
  o << "]}";
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_FREQUENCIES_HPP
