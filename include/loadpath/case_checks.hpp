#ifndef LOADPATH_CASE_CHECKS_HPP
#define LOADPATH_CASE_CHECKS_HPP

// case_checks.hpp — what stands between a load case and a number that looks
// like an answer but is not one. Two jobs:
//
//   1. WHERE a case acts. A deck can name its axle, mid-span, jacking and roof
//      nodes (`case_points:`, model_io.hpp). Named points are used as given. A
//      deck that names any point must name every point the requested case needs:
//      mixing named and guessed points is refused. A deck that names none keeps
//      the older bounding-box guess (loadcases.hpp).
//   2. WHETHER the solve means anything. requireDistinct() refuses a case whose
//      supports and loads fall on the same nodes. requireTrustworthy() refuses a
//      solve whose worst pivot ratio exceeds the Nastran MAXRATIO anchor, whose
//      displacements are not finite, or whose reactions do not balance the
//      applied load. requireMoved() refuses a stiffness from zero deflection.
//
// What this deliberately does NOT do: judge whether the model is a good model
// of anything, or check that deflections are small enough for linear theory. A
// deck can pass every check here and still be the wrong structure.
//
// WHY MAXRATIO IS FATAL HERE. diagnostics.hpp only warns at 1e7, because its
// job is to describe a bad model. A load case returns a stiffness somebody will
// quote. The factorisation's own floor (skyline.hpp, 1e-12) lets a mechanism
// through when round-off leaves a tiny positive pivot, and the deflection then
// comes out as large as you like.
//
// @design 2026-12-24.

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

constexpr double kCaseMaxPivotRatio = 1e7;  // Nastran MAXRATIO, as diagnostics.hpp
constexpr double kCaseBalanceTol = 1e-6;    // of the total force / moment in play

namespace detail_cc {

inline std::string nodeName(const ModelDoc& doc, NodeId id) {
  if (id >= 0 && id < static_cast<NodeId>(doc.nodeLabel.size())) return doc.nodeLabel[id];
  return std::to_string(id);
}

inline std::string sci(double v) {
  std::ostringstream o;
  o.precision(3);
  o << v;
  return o.str();
}

}  // namespace detail_cc

// The node a case acts on for `point`: the deck's own choice, else `guess()`.
template <class Guess>
NodeId casePoint(const ModelDoc& doc, const std::string& point, Guess guess) {
  if (doc.casePoints.empty()) return guess();
  auto it = doc.casePoints.find(point);
  if (it == doc.casePoints.end())
    throw std::runtime_error("load case: the deck has case_points: but does not name '" +
                             point + "', which this case needs");
  return it->second;
}

struct NamedPoint {
  const char* name;
  NodeId node;
};

// Every point of a case must be its own node, or a load is applied straight
// into a support and the stiffness is meaningless.
inline void requireDistinct(const ModelDoc& doc, const std::vector<NamedPoint>& pts) {
  for (std::size_t i = 0; i < pts.size(); ++i)
    for (std::size_t j = i + 1; j < pts.size(); ++j)
      if (pts[i].node == pts[j].node)
        throw std::runtime_error(
            std::string("load case: '") + pts[i].name + "' and '" + pts[j].name +
            "' are the same node (" + detail_cc::nodeName(doc, pts[i].node) + "). " +
            (doc.casePoints.empty()
                 ? "They were guessed from the model's extents; name them with case_points: "
                   "in the deck."
                 : "Correct case_points: in the deck."));
}

// A case brings its own supports and loads; a deck's would silently stiffen or
// load the structure underneath them.
inline void requireBareDeck(const ModelDoc& doc) {
  const Model& m = doc.model;
  if (m.bcs.empty() && m.loads.empty() && m.memberLoads.empty() && m.memberStrains.empty() &&
      m.shellLoads.empty())
    return;
  throw std::runtime_error(
      "load case: the deck already has supports, loads or member strains of its own, and a "
      "named case adds its own on top. Solve it as written with --solve, or remove them.");
}

// Refuse a solve that is not an answer. `m` is the model actually solved.
inline void requireTrustworthy(const ModelDoc& doc, const Model& m, const Result& r) {
  if (!(r.maxPivotRatio <= kCaseMaxPivotRatio)) {
    static const char* const kDof[6] = {"ux", "uy", "uz", "rx", "ry", "rz"};
    const std::size_t n = r.worstPivotDof / 6;
    throw std::runtime_error(
        "result refused: the structure is a mechanism or close to one (pivot ratio " +
        detail_cc::sci(r.maxPivotRatio) + ", limit " + detail_cc::sci(kCaseMaxPivotRatio) +
        ", at node " + detail_cc::nodeName(doc, m.nodes.at(n).id) + " " +
        kDof[r.worstPivotDof % 6] + "). Run --diagnose to see how it moves.");
  }
  for (double u : r.displacements)
    if (!std::isfinite(u))
      throw std::runtime_error("result refused: a displacement is not finite");

  DofMap dm(m);
  const Vector applied = assembleLoads(m, dm);
  const auto wa = globalWrench(m, applied);
  const auto wr = globalWrench(m, r.reactions);
  double force = 0.0, moment = 0.0, reach = 0.0;
  for (const Node& nd : m.nodes)
    reach = std::max(reach, std::sqrt(nd.x * nd.x + nd.y * nd.y + nd.z * nd.z));
  for (std::size_t i = 0; i < applied.size(); ++i)
    (i % 6 < 3 ? force : moment) += std::fabs(applied[i]) + std::fabs(r.reactions[i]);
  const double mScale = moment + force * reach;
  for (std::size_t k = 0; k < 6; ++k) {
    const double off = std::fabs(wa[k] + wr[k]);
    if (off > kCaseBalanceTol * (k < 3 ? force : mScale))
      throw std::runtime_error(std::string("result refused: reactions do not balance the applied ") +
                               (k < 3 ? "force" : "moment") + " (off by " + detail_cc::sci(off) +
                               (k < 3 ? " N)" : " N.mm)"));
  }
}

// A stiffness is load over movement, so it needs movement.
inline void requireMoved(double movement, const char* what) {
  if (!(std::fabs(movement) > 0.0) || !std::isfinite(movement))
    throw std::runtime_error(std::string("result refused: ") + what +
                             " is zero or not finite, so there is no stiffness to report");
}

}  // namespace loadpath

#endif  // LOADPATH_CASE_CHECKS_HPP
