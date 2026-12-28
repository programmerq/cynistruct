#ifndef LOADPATH_ASSEMBLY_HPP
#define LOADPATH_ASSEMBLY_HPP

// assembly.hpp — assemble the global stiffness matrix and load vector from a
// Model. Global DOF count = 6 * nNodes; node `n` (in insertion order) owns
// global DOFs [6n .. 6n+5] in the local order [ux,uy,uz,tx,ty,tz].
//
// @design 2026-07-20 — standard direct-stiffness scatter: for each member build
// its 12x12 global stiffness (beam_element.hpp) and add it into K at the DOF
// slots of its two end nodes. References: Cook et al. §2.9; McGuire-Gallagher-
// Ziemian §3.
//
// @design 2026-07-29 — one pass, `buildElements`, now produces BOTH the member
// stiffness and the member's consistent span-load vector, because a span load
// on a member with joint springs is condensed by the same operation that
// condenses its stiffness (joint_condensation.hpp). Splitting them would let
// the load vector and the matrix disagree about what the element is.
// @design 2026-10-13 — initial strains (member_strain.hpp) join the same
// per-element vector, for the same reason.

#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "loadpath/beam_element.hpp"
#include "loadpath/joint_condensation.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/member_strain.hpp"
#include "loadpath/model.hpp"
#include "loadpath/shell_element.hpp"
#include "loadpath/span_load.hpp"
#include "loadpath/tapered.hpp"

namespace loadpath {

// Maps node ids to contiguous 0-based node indices and hands out DOF indices.
class DofMap {
 public:
  explicit DofMap(const Model& m) {
    for (const Node& n : m.nodes) {
      if (nodeIndex_.count(n.id))
        throw std::runtime_error("DofMap: duplicate node id");
      const std::size_t idx = order_.size();
      nodeIndex_[n.id] = idx;
      order_.push_back(n.id);
    }
  }

  std::size_t nNodes() const { return order_.size(); }
  std::size_t nDof() const { return 6 * order_.size(); }

  std::size_t nodeIndex(NodeId id) const {
    auto it = nodeIndex_.find(id);
    if (it == nodeIndex_.end())
      throw std::runtime_error("DofMap: unknown node id");
    return it->second;
  }

  // Global DOF index for (node, localDof in 0..5).
  std::size_t dof(NodeId id, int localDof) const {
    return 6 * nodeIndex(id) + static_cast<std::size_t>(localDof);
  }

 private:
  std::unordered_map<NodeId, std::size_t> nodeIndex_;
  std::vector<NodeId> order_;
};

// Small lookup helpers over the Model's vectors (linear scan; models are small).
inline const Node& findNode(const Model& m, NodeId id) {
  for (const Node& n : m.nodes)
    if (n.id == id) return n;
  throw std::runtime_error("findNode: unknown node id");
}
inline const Section& findSection(const Model& m, SectionId id) {
  for (const Section& s : m.sections)
    if (s.id == id) return s;
  throw std::runtime_error("findSection: unknown section id");
}
inline const Material& findMaterial(const Model& m, MaterialId id) {
  for (const Material& mat : m.materials)
    if (mat.id == id) return mat;
  throw std::runtime_error("findMaterial: unknown material id");
}

// Per-member cached data the solver reuses for load assembly and force recovery.
//   kLocal   — 12x12 LOCAL stiffness the NODE DOFs see (joint-condensed if the
//              member carries springs; the base element otherwise).
//   T        — 12x12 global->local transform.
//   fEqLocal — 12 consistent nodal load in LOCAL node DOFs from this member's
//              span loads, joint-condensed to match kLocal. All zero when the
//              member carries no span load.
struct ElementCache {
  MemberId id;
  NodeId ni, nj;
  Matrix kLocal;
  Matrix T;
  Vector fEqLocal;
  Matrix toBeam;  // LOCAL node DOFs -> the beam's own ends, inside its springs
};

// Build every member's condensed local stiffness, transform, and span-load
// vector. This is the single place a member turns into element matrices.
inline std::vector<ElementCache> buildElements(const Model& m) {
  std::vector<ElementCache> cache;
  cache.reserve(m.members.size());

  for (const Member& mem : m.members) {
    const Node& ni = findNode(m, mem.fromNode);
    const Node& nj = findNode(m, mem.toNode);
    const Section& sec = findSection(m, mem.section);
    const Material& mat = findMaterial(m, mem.material);

    Vec3 pi = {ni.x, ni.y, ni.z};
    Vec3 pj = {nj.x, nj.y, nj.z};
    const double L = vnorm(vsub(pj, pi));

    ElementProps props = makeProps(sec, mat, L);
    std::optional<TaperedProps> taper;
    if (mem.sectionEnd.has_value()) {
      if (mem.iyVariation < 1 || mem.iyVariation > 3 || mem.izVariation < 1 ||
          mem.izVariation > 3)
        throw std::runtime_error("member " + std::to_string(mem.id) +
                                 ": taper variation must be 1, 2 or 3");
      taper = TaperedProps{props, makeProps(findSection(m, *mem.sectionEnd), mat, L),
                           mem.iyVariation, mem.izVariation};
    }
    Matrix kLocal = taper ? taperedLocalStiffness(*taper) : localStiffness(props);

    const double* refPtr =
        mem.refVector.has_value() ? mem.refVector->data() : nullptr;
    const double* rollPtr = mem.roll.has_value() ? &(*mem.roll) : nullptr;
    Mat3 R = directionCosines(pi, pj, refPtr, rollPtr);
    Matrix T = transform12(R);
    if (mem.offset.has_value()) {
      // The member's end moves by u + theta x r. T then maps node DOFs straight
      // to the offset axis, and its transpose carries the forces back.
      const auto& r = *mem.offset;
      Matrix E = Matrix::identity(12);
      for (std::size_t o = 0; o < 12; o += 6) {
        E(o, o + 4) = r[2];
        E(o, o + 5) = -r[1];
        E(o + 1, o + 5) = r[0];
        E(o + 1, o + 3) = -r[2];
        E(o + 2, o + 3) = r[1];
        E(o + 2, o + 4) = -r[0];
      }
      T = T * E;
    }

    // Span loads and initial strains -> the element's equivalent nodal load
    // vector, in the member's LOCAL frame. A global-frame intensity is rotated
    // by R first.
    Vector fEqLocal(12, 0.0);
    if (hasSpanLoad(m.memberLoads, mem.id))
      fEqLocal = taper ? taperedMemberSpanLoadLocal(m.memberLoads, mem.id, R, *taper)
                       : memberSpanLoadLocal(m.memberLoads, mem.id, R, props);
    if (hasMemberStrain(m.memberStrains, mem.id)) {
      const Vector fs = taper ? taperedMemberStrainLocal(m.memberStrains, mem.id, *taper, mat)
                              : memberStrainLocal(m.memberStrains, mem.id, props, mat);
      for (std::size_t d = 0; d < 12; ++d) fEqLocal[d] += fs[d];
    }

    // Optional 6-DOF member-end joint springs (joint spec §1). Applied to the
    // LOCAL stiffness AND the LOCAL load vector BEFORE the T^T k T transform.
    // Absent / all-rigid => both pass through byte-identical (spec §1.3).
    Matrix toBeam = Matrix::identity(12);
    if (mem.joint.has_value()) {
      CondensedElement ce =
          condenseEndSprings(kLocal, props, *mem.joint, fEqLocal);
      kLocal = ce.k;
      fEqLocal = ce.fEq;
      toBeam = ce.toBeam;
    }

    cache.push_back(ElementCache{mem.id, mem.fromNode, mem.toNode,
                                 std::move(kLocal), std::move(T),
                                 std::move(fEqLocal), std::move(toBeam)});
  }
  return cache;
}

// Element DOF -> global DOF map: local 0..5 -> node i, 6..11 -> node j.
inline std::array<std::size_t, 12> elementDofMap(const DofMap& dm, NodeId ni,
                                                 NodeId nj) {
  std::array<std::size_t, 12> map{};
  for (int d = 0; d < 6; ++d) map[static_cast<std::size_t>(d)] = dm.dof(ni, d);
  for (int d = 0; d < 6; ++d)
    map[static_cast<std::size_t>(6 + d)] = dm.dof(nj, d);
  return map;
}

// One shell, ready to add up. k and f are in GLOBAL node DOFs.
struct ShellCache {
  ShellId id = 0;
  std::array<NodeId, 4> nodes{};
  ShellGeometry geometry;
  ShellStiffness stiffness;
  Matrix T, modes;  // global -> local DOFs; local DOFs -> bending modes
  Matrix k;
  Vector f;         // its ShellLoads as nodal forces
};

inline std::vector<ShellCache> buildShells(const Model& m, const DofMap& dm) {
  std::vector<ShellCache> out;
  out.reserve(m.shells.size());
  std::unordered_map<ShellId, std::size_t> ix;
  for (const Shell& sh : m.shells) {
    const Material& mat = findMaterial(m, sh.material);
    std::array<Vec3, 4> p{};
    for (std::size_t i = 0; i < 4; ++i) {
      const Node& n = m.nodes[dm.nodeIndex(sh.nodes[i])];
      p[i] = {n.x, n.y, n.z};
    }
    ShellCache c;
    c.id = sh.id;
    c.nodes = sh.nodes;
    try {
      c.geometry = shellGeometry(p);
      c.stiffness = isotropicShell(mat.E, mat.nu, mat.shearModulus(), sh.t);
    } catch (const std::exception& e) {
      throw std::runtime_error("shell " + std::to_string(sh.id) + ": " + e.what());
    }
    ShellMatrices local = shellLocalStiffness(c.geometry, c.stiffness);
    c.T = shellTransform(c.geometry);
    c.modes = std::move(local.modes);
    c.k = globalStiffness(local.k, c.T);
    c.f.assign(24, 0.0);
    if (!ix.emplace(sh.id, out.size()).second)
      throw std::runtime_error("shell " + std::to_string(sh.id) + ": id used twice");
    out.push_back(std::move(c));
  }
  for (const ShellLoad& ld : m.shellLoads) {
    auto it = ix.find(ld.shell);
    if (it == ix.end())
      throw std::runtime_error("shell load on unknown shell " + std::to_string(ld.shell));
    ShellCache& c = out[it->second];
    const std::array<double, 4> a = shellNodeAreas(c.geometry);
    const Vec3& n = c.geometry.R[2];
    const double q[3] = {ld.wx + ld.pressure * n[0], ld.wy + ld.pressure * n[1],
                         ld.wz + ld.pressure * n[2]};
    for (std::size_t i = 0; i < 4; ++i)
      for (std::size_t k = 0; k < 3; ++k) c.f[6 * i + k] += q[k] * a[i];
  }
  return out;
}

inline std::vector<std::size_t> shellDofMap(const DofMap& dm, const std::array<NodeId, 4>& nodes) {
  std::vector<std::size_t> map;
  for (NodeId n : nodes)
    for (int d = 0; d < 6; ++d) map.push_back(dm.dof(n, d));
  return map;
}

// Assemble global K. Also fills `cache` (one entry per member) if non-null.
inline Matrix assembleStiffness(const Model& m, const DofMap& dm,
                                std::vector<ElementCache>* cache = nullptr) {
  const std::size_t ndof = dm.nDof();
  Matrix K(ndof, ndof, 0.0);

  std::vector<ElementCache> built = buildElements(m);
  for (const ElementCache& ec : built) {
    Matrix kGlobal = globalStiffness(ec.kLocal, ec.T);
    std::array<std::size_t, 12> map = elementDofMap(dm, ec.ni, ec.nj);
    for (std::size_t a = 0; a < 12; ++a)
      for (std::size_t b = 0; b < 12; ++b)
        K(map[a], map[b]) += kGlobal(a, b);
  }
  for (const ShellCache& sc : buildShells(m, dm)) {
    const std::vector<std::size_t> map = shellDofMap(dm, sc.nodes);
    for (std::size_t a = 0; a < 24; ++a)
      for (std::size_t b = 0; b < 24; ++b) K(map[a], map[b]) += sc.k(a, b);
  }

  if (cache) *cache = std::move(built);
  return K;
}

// Assemble the global applied load vector: NodalLoads plus the equivalent nodal
// loads of every span load (MemberLoad) and initial strain (MemberStrain). Pass the cache from
// assembleStiffness to avoid rebuilding the elements; without it, the elements
// are rebuilt here when the model carries span loads.
inline Vector assembleLoads(const Model& m, const DofMap& dm,
                            const std::vector<ElementCache>* cache = nullptr,
                            const std::vector<ShellCache>* shells = nullptr) {
  Vector f(dm.nDof(), 0.0);
  for (const NodalLoad& ld : m.loads) {
    f[dm.dof(ld.node, 0)] += ld.Fx;
    f[dm.dof(ld.node, 1)] += ld.Fy;
    f[dm.dof(ld.node, 2)] += ld.Fz;
    f[dm.dof(ld.node, 3)] += ld.Mx;
    f[dm.dof(ld.node, 4)] += ld.My;
    f[dm.dof(ld.node, 5)] += ld.Mz;
  }
  if (!m.shellLoads.empty()) {
    std::vector<ShellCache> builtShells;
    if (shells == nullptr) {
      builtShells = buildShells(m, dm);
      shells = &builtShells;
    }
    for (const ShellCache& sc : *shells) {
      const std::vector<std::size_t> map = shellDofMap(dm, sc.nodes);
      for (std::size_t a = 0; a < 24; ++a) f[map[a]] += sc.f[a];
    }
  }
  if (m.memberLoads.empty() && m.memberStrains.empty()) return f;

  std::vector<ElementCache> built;
  if (cache == nullptr) {
    built = buildElements(m);
    cache = &built;
  }
  for (const ElementCache& ec : *cache) {
    // f_global = T^T f_local (equal work through the same displacement).
    const Vector fGlobal = ec.T.transpose() * ec.fEqLocal;
    std::array<std::size_t, 12> map = elementDofMap(dm, ec.ni, ec.nj);
    for (std::size_t a = 0; a < 12; ++a) f[map[a]] += fGlobal[a];
  }
  return f;
}

}  // namespace loadpath

#endif  // LOADPATH_ASSEMBLY_HPP
