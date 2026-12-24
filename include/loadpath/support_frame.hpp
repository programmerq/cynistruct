#ifndef LOADPATH_SUPPORT_FRAME_HPP
#define LOADPATH_SUPPORT_FRAME_HPP

// support_frame.hpp — skew (inclined) supports: a BoundaryCondition whose
// fixed/prescribed DOFs are measured along a rotated frame at its node
// (model.hpp BoundaryCondition::frame).
//
// THE METHOD. Exact elimination in rotated nodal coordinates, the textbook
// treatment (Cook et al. §2.10, "skew supports"): write the global unknowns as
// u = T u', where T is the identity except at a skew-supported node, whose two
// 3x3 blocks hold the frame's axes as COLUMNS (R^T). The system becomes
//   K' = T^T K T,   f' = T^T f,
// the support is then an ordinary fixed DOF of u', and the solution maps back
// as u = T u' and reactions R = T R'. T is orthogonal, so nothing is lost and
// no stiffness is invented: unlike a stiff link bar, which is a penalty with an
// error of order k_structure / k_link and a conditioning cost that grows with
// it, this is exact. test_skew_support.cpp holds the penalty alongside it to
// show the difference.
//
// What this deliberately does NOT do: a frame on a node without a
// BoundaryCondition (nothing to measure), multi-point constraints between
// nodes, or a non-orthonormal frame, which is refused rather than normalised.
//
// @design 2026-10-13 — needed by Code_Aster SSLL12, whose roller at C rolls on a
// surface inclined at 30 degrees (LIAISON_OBLIQUE).

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/linalg.hpp"
#include "loadpath/model.hpp"

namespace loadpath {

// True if any BoundaryCondition in the model carries a skew frame.
inline bool hasSkewSupport(const Model& m) {
  for (const BoundaryCondition& bc : m.bcs)
    if (bc.frame.has_value()) return true;
  return false;
}

// Throw unless the frame's rows are orthonormal and right-handed to 1e-12.
inline void checkSupportFrame(const std::array<std::array<double, 3>, 3>& F,
                              NodeId node) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double d = 0.0;
      for (int k = 0; k < 3; ++k) d += F[i][k] * F[j][k];
      if (std::fabs(d - (i == j ? 1.0 : 0.0)) > 1e-12)
        throw std::runtime_error("support frame at node " + std::to_string(node) +
                                 " is not orthonormal");
    }
  const double det = F[0][0] * (F[1][1] * F[2][2] - F[1][2] * F[2][1]) -
                     F[0][1] * (F[1][0] * F[2][2] - F[1][2] * F[2][0]) +
                     F[0][2] * (F[1][0] * F[2][1] - F[1][1] * F[2][0]);
  if (det < 0.0)
    throw std::runtime_error("support frame at node " + std::to_string(node) +
                             " is left-handed");
}

// Each node's support frame, by DofMap node index (unset where the node has
// none), after the same checks supportFrameTransform makes.
inline std::vector<std::optional<std::array<std::array<double, 3>, 3>>> supportFrames(
    const Model& m, const DofMap& dm) {
  std::vector<std::optional<std::array<std::array<double, 3>, 3>>> out(dm.nNodes());
  for (const BoundaryCondition& bc : m.bcs) {
    if (!bc.frame.has_value()) continue;
    for (const BoundaryCondition& other : m.bcs)
      if (&other != &bc && other.node == bc.node)
        throw std::runtime_error(
            "support frame at node " + std::to_string(bc.node) +
            ": a skew-supported node must carry exactly one BoundaryCondition");
    checkSupportFrame(*bc.frame, bc.node);
    out[dm.nodeIndex(bc.node)] = *bc.frame;
  }
  return out;
}

// The ndof x ndof map from support-frame DOFs to global DOFs (u = T u').
inline Matrix supportFrameTransform(const Model& m, const DofMap& dm) {
  const std::size_t ndof = dm.nDof();
  Matrix T(ndof, ndof, 0.0);
  for (std::size_t i = 0; i < ndof; ++i) T(i, i) = 1.0;
  const auto frames = supportFrames(m, dm);
  for (std::size_t nIx = 0; nIx < frames.size(); ++nIx) {
    if (!frames[nIx].has_value()) continue;
    const auto& F = *frames[nIx];
    for (int blk = 0; blk < 2; ++blk) {
      const std::size_t o = 6 * nIx + 3 * static_cast<std::size_t>(blk);
      for (std::size_t r = 0; r < 3; ++r)
        for (std::size_t c = 0; c < 3; ++c) T(o + r, o + c) = F[c][r];
    }
  }
  return T;
}

}  // namespace loadpath

#endif  // LOADPATH_SUPPORT_FRAME_HPP
