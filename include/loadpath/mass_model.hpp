#ifndef LOADPATH_MASS_MODEL_HPP
#define LOADPATH_MASS_MODEL_HPP

// mass_model.hpp — the lumped nodal-mass model that drives the inertial /
// crash-analog load cases (scenario_cases.hpp).
//
// @design 2026-07-20 — two mass sources, summed into ONE lumped diagonal nodal
// mass vector (we never form a consistent mass matrix or solve an eigenproblem;
// a diagonal lumped mass is all an equivalent-static g-field needs):
//
//   (1) explicit lumped point masses — Model::masses (battery pack, occupants,
//       powertrain, wheels). Already in TONNE (model_io converts the kg YAML
//       input at parse; units.hpp mass contract).
//   (2) structural self-weight — each member's mass = density * A * L, lumped
//       HALF to each of its two end nodes (the standard 2-node lumped split).
//
// The lumped vector is the mass BOOKKEEPING (totals, per-node mass). It is not
// how self-weight is LOADED: under an acceleration field a member's own weight
// is a uniform load along it, and selfWeightMemberLoads() hands that to
// span_load.hpp, whose consistent vector carries the +-qL^2/12 end moments the
// half-and-half split drops. For a pin-ended bar the two are identical; for a
// member that bends they are not. Only point masses load as nodal forces.
// @design 2026-10-17.
//
// UNITS (units.hpp): mass tonne, length mm, area mm^2, density tonne/mm^3, so
//     member self-mass [tonne] = density[tonne/mm^3] * A[mm^2] * L[mm].
// A member whose material carries no density contributes zero self-weight (and
// a warning is neither raised nor needed — the stiffness solve is unaffected).

#include <array>
#include <cmath>
#include <unordered_map>
#include <vector>

#include "loadpath/assembly.hpp"  // DofMap, findNode/findSection/findMaterial
#include "loadpath/model.hpp"

namespace loadpath {

// Self-weight of one member [tonne] = density * cross-section area * length.
// Returns 0 if the member's material has no density.
inline double memberSelfMassTonne(const Model& m, const Member& mem) {
  const Material& mat = findMaterial(m, mem.material);
  if (!mat.density.has_value() || *mat.density <= 0.0) return 0.0;
  const Section& sec = findSection(m, mem.section);
  // A tapered member's area is linear along it, so its mean is the end mean.
  const double A = mem.sectionEnd.has_value()
                       ? 0.5 * (sec.A + findSection(m, *mem.sectionEnd).A)
                       : sec.A;
  const Node& ni = findNode(m, mem.fromNode);
  const Node& nj = findNode(m, mem.toNode);
  const double L = std::sqrt((nj.x - ni.x) * (nj.x - ni.x) +
                             (nj.y - ni.y) * (nj.y - ni.y) +
                             (nj.z - ni.z) * (nj.z - ni.z));
  return *mat.density * A * L;
}

// Mass of one shell [tonne] = density * thickness * area; 0 with no density.
inline double shellSelfMassTonne(const Model& m, const Shell& sh) {
  const Material& mat = findMaterial(m, sh.material);
  if (!mat.density.has_value() || *mat.density <= 0.0) return 0.0;
  std::array<Vec3, 4> p{};
  for (std::size_t i = 0; i < 4; ++i) {
    const Node& n = findNode(m, sh.nodes[i]);
    p[i] = {n.x, n.y, n.z};
  }
  return *mat.density * sh.t * shellGeometry(p).area;
}

// The assembled lumped nodal-mass model.
struct MassModel {
  std::vector<NodeId> nodeIds;   // in DofMap (insertion) order
  std::vector<double> nodeMass;  // tonne, lumped total per node (parallel)
  std::vector<double> nodePointMass;  // tonne, explicit point masses only (parallel)
  double pointTotal = 0.0;       // tonne, sum of explicit point masses
  double selfTotal = 0.0;        // tonne, sum of member self-weight

  double total() const { return pointTotal + selfTotal; }

  // Mass at a given node id (tonne); 0 if the node carries none.
  double at(NodeId id) const {
    for (std::size_t i = 0; i < nodeIds.size(); ++i)
      if (nodeIds[i] == id) return nodeMass[i];
    return 0.0;
  }
};

// Build the lumped nodal-mass vector: explicit point masses + member self-weight
// (half to each end). Node order matches DofMap (model insertion order).
inline MassModel buildMassModel(const Model& m) {
  MassModel mm;
  std::unordered_map<NodeId, std::size_t> ix;
  mm.nodeIds.reserve(m.nodes.size());
  mm.nodeMass.assign(m.nodes.size(), 0.0);
  mm.nodePointMass.assign(m.nodes.size(), 0.0);
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    mm.nodeIds.push_back(m.nodes[i].id);
    ix[m.nodes[i].id] = i;
  }

  // (1) explicit point masses
  for (const PointMass& pm : m.masses) {
    auto it = ix.find(pm.node);
    if (it == ix.end()) continue;  // orphan mass — silently skipped (loader
                                   // already validates node refs, so this is
                                   // belt-and-braces only)
    mm.nodeMass[it->second] += pm.mass;
    mm.nodePointMass[it->second] += pm.mass;
    mm.pointTotal += pm.mass;
  }

  // (2) member self-weight, half to each end node
  for (const Member& mem : m.members) {
    const double ms = memberSelfMassTonne(m, mem);
    if (ms <= 0.0) continue;
    mm.selfTotal += ms;
    mm.nodeMass[ix[mem.fromNode]] += 0.5 * ms;
    mm.nodeMass[ix[mem.toNode]] += 0.5 * ms;
  }

  // (3) shells, a quarter to each corner
  for (const Shell& sh : m.shells) {
    const double ms = shellSelfMassTonne(m, sh);
    mm.selfTotal += ms;
    for (NodeId n : sh.nodes) mm.nodeMass[ix[n]] += 0.25 * ms;
  }

  return mm;
}

// Member self-weight under a uniform acceleration field `accel` [mm/s^2, global
// vector] as one uniform, full-span, global-direction MemberLoad per member:
// w = density * A * accel [N/mm], since tonne*mm/s^2 = N. A member with no
// density gets no load. Per unit member length, so an inclined member carries
// its own full weight, not its projection.
inline std::vector<MemberLoad> selfWeightMemberLoads(const Model& m,
                                                     const std::array<double, 3>& accel) {
  std::vector<MemberLoad> out;
  for (const Member& mem : m.members) {
    const Material& mat = findMaterial(m, mem.material);
    if (!mat.density.has_value() || *mat.density <= 0.0) continue;
    const double rhoA = *mat.density * findSection(m, mem.section).A;
    MemberLoad ml;
    ml.member = mem.id;
    ml.wx = rhoA * accel[0];
    ml.wy = rhoA * accel[1];
    ml.wz = rhoA * accel[2];
    // A tapered member's area, and so its weight per length, is linear along it.
    if (mem.sectionEnd.has_value()) {
      const double rhoA2 = *mat.density * findSection(m, *mem.sectionEnd).A;
      ml.w2 = std::array<double, 3>{rhoA2 * accel[0], rhoA2 * accel[1], rhoA2 * accel[2]};
    }
    out.push_back(ml);
  }
  return out;
}

// The same for shells: density * t * accel per unit area.
inline std::vector<ShellLoad> selfWeightShellLoads(const Model& m, const std::array<double, 3>& accel) {
  std::vector<ShellLoad> out;
  for (const Shell& sh : m.shells) {
    const Material& mat = findMaterial(m, sh.material);
    if (!mat.density.has_value() || *mat.density <= 0.0) continue;
    const double w = *mat.density * sh.t;
    out.push_back({sh.id, 0.0, w * accel[0], w * accel[1], w * accel[2]});
  }
  return out;
}

}  // namespace loadpath

#endif  // LOADPATH_MASS_MODEL_HPP
