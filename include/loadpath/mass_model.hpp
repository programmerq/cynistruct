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
// UNITS (units.hpp): mass tonne, length mm, area mm^2, density tonne/mm^3, so
//     member self-mass [tonne] = density[tonne/mm^3] * A[mm^2] * L[mm].
// A member whose material carries no density contributes zero self-weight (and
// a warning is neither raised nor needed — the stiffness solve is unaffected).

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
  const Node& ni = findNode(m, mem.fromNode);
  const Node& nj = findNode(m, mem.toNode);
  const double L = std::sqrt((nj.x - ni.x) * (nj.x - ni.x) +
                             (nj.y - ni.y) * (nj.y - ni.y) +
                             (nj.z - ni.z) * (nj.z - ni.z));
  return *mat.density * sec.A * L;
}

// The assembled lumped nodal-mass model.
struct MassModel {
  std::vector<NodeId> nodeIds;   // in DofMap (insertion) order
  std::vector<double> nodeMass;  // tonne, lumped total per node (parallel)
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

  return mm;
}

}  // namespace loadpath

#endif  // LOADPATH_MASS_MODEL_HPP
