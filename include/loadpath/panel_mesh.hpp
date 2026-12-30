#ifndef LOADPATH_PANEL_MESH_HPP
#define LOADPATH_PANEL_MESH_HPP

// panel_mesh.hpp — turn "a sheet between these four nodes" into shells.
//
// A panel is four corner nodes in order round its edge, and how many elements
// lie along its first and second edges. Points inside are bilinear between the
// corners. Two panels that share a pair of corner nodes share the nodes along
// that edge, so they are joined all along it; they must agree on how finely it
// is divided, and a mismatch is refused.
//
// What this deliberately does NOT do: curves (a curved skin is several flat
// panels), triangles, holes, or joining panels that meet anywhere but along a
// whole shared edge. Panels that merely touch or cross are not connected.
//
// @design 2026-12-27

#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "loadpath/model.hpp"

namespace loadpath {

// A meshed panel. Element (i, j), i along corners 1-2 and j along corners 1-4,
// is shell `first + j * nx + i`.
struct Panel {
  std::string label;
  std::array<NodeId, 4> corners{};
  int nx = 1, ny = 1;
  // Distance between real supports along corners 1-2 and 1-4, mm, for the
  // buckling estimate only (panel_buckling.hpp). Zero means the panel's own size.
  std::array<double, 2> bay{};
  ShellId first = 0;
};

// Meshed edges so far: {lower id, higher id} -> every node from one to the other.
using PanelEdges = std::map<std::pair<NodeId, NodeId>, std::vector<NodeId>>;

// The nodes from `a` to `b` in that order, or empty when no panel has that edge.
inline std::vector<NodeId> edgeNodes(const PanelEdges& edges, NodeId a, NodeId b) {
  auto it = edges.find({std::min(a, b), std::max(a, b)});
  if (it == edges.end()) return {};
  std::vector<NodeId> n = it->second;
  if (a > b) std::reverse(n.begin(), n.end());
  return n;
}

// Add the panel's nodes and shells to `m`, each shell a copy of `sheet`. `addNode(node, label)` stores a new
// node and returns its id. New nodes are named `<from>-<to>.<k>` along an edge,
// from the corner given first in the deck, and `<panel>.<i>.<j>` inside.
template <class AddNode>
void meshPanel(Model& m, Panel& p, const Shell& sheet,
               const std::array<std::string, 4>& cornerLabels, PanelEdges& edges, AddNode addNode) {
  const std::string who = "panel '" + p.label + "'";
  if (p.nx < 1 || p.ny < 1 || p.nx > 1000 || p.ny > 1000)
    throw std::runtime_error(who + ": mesh must be 1 to 1000 elements each way");
  std::array<Node, 4> c{};
  for (std::size_t k = 0; k < 4; ++k) c[k] = m.nodes[static_cast<std::size_t>(p.corners[k])];
  auto lerp = [](const Node& a, const Node& b, double s) {
    Node n;
    n.x = a.x + s * (b.x - a.x);
    n.y = a.y + s * (b.y - a.y);
    n.z = a.z + s * (b.z - a.z);
    return n;
  };
  auto edge = [&](std::size_t u, std::size_t v, int n) {
    std::size_t lo = u, hi = v;
    if (p.corners[lo] == p.corners[hi]) throw std::runtime_error(who + ": a corner is repeated");
    if (p.corners[lo] > p.corners[hi]) std::swap(lo, hi);
    auto& nodes = edges[{p.corners[lo], p.corners[hi]}];
    if (nodes.empty()) {
      nodes.push_back(p.corners[lo]);
      for (int k = 1; k < n; ++k)
        nodes.push_back(addNode(lerp(c[lo], c[hi], double(k) / n),
                                cornerLabels[lo] + "-" + cornerLabels[hi] + "." + std::to_string(k)));
      nodes.push_back(p.corners[hi]);
    } else if (static_cast<int>(nodes.size()) != n + 1) {
      throw std::runtime_error(who + ": its edge " + cornerLabels[u] + "-" + cornerLabels[v] + " is divided into " +
                               std::to_string(n) + ", but another panel divides it into " +
                               std::to_string(nodes.size() - 1));
    }
    return edgeNodes(edges, p.corners[u], p.corners[v]);
  };
  const auto bottom = edge(0, 1, p.nx), right = edge(1, 2, p.ny), top = edge(3, 2, p.nx), left = edge(0, 3, p.ny);
  const std::size_t nx = static_cast<std::size_t>(p.nx), ny = static_cast<std::size_t>(p.ny);
  std::vector<NodeId> grid((nx + 1) * (ny + 1));
  for (std::size_t j = 0; j <= ny; ++j)
    for (std::size_t i = 0; i <= nx; ++i) {
      NodeId& g = grid[j * (nx + 1) + i];
      if (j == 0) g = bottom[i];
      else if (j == ny) g = top[i];
      else if (i == 0) g = left[j];
      else if (i == nx) g = right[j];
      else
        g = addNode(lerp(lerp(c[0], c[1], double(i) / p.nx), lerp(c[3], c[2], double(i) / p.nx), double(j) / p.ny),
                    p.label + "." + std::to_string(i) + "." + std::to_string(j));
    }
  p.first = static_cast<ShellId>(m.shells.size());
  for (std::size_t j = 0; j < ny; ++j)
    for (std::size_t i = 0; i < nx; ++i) {
      const std::size_t o = j * (nx + 1) + i;
      Shell s = sheet;
      s.id = static_cast<ShellId>(m.shells.size());
      s.nodes = {grid[o], grid[o + 1], grid[o + nx + 2], grid[o + nx + 1]};
      m.shells.push_back(s);
    }
}

}  // namespace loadpath

#endif  // LOADPATH_PANEL_MESH_HPP
