#ifndef LOADPATH_COMBINATIONS_HPP
#define LOADPATH_COMBINATIONS_HPP

// combinations.hpp — load combinations: solve a model under a factored set of
// its primary load cases (model.hpp LoadCombination) in one solve.
//
// THE METHOD. Every NodalLoad, MemberLoad and MemberStrain carries a loadCase
// name. applyCombination() returns a copy of the model holding only the loads
// in the cases the combination names, each multiplied by its case's factor,
// and solve() runs on that copy. The problem is linear, so this is exactly the
// factored sum of the separate case solutions; test_load_combinations.cpp
// checks the identity on displacements, reactions and member end forces.
//
// What this deliberately does NOT do:
//   - Envelopes. One combination, one solve; the max/min over several
//     combinations is the caller's to take.
//   - Factor support settlements. A prescribed displacement is part of the
//     support, not a load case, so it is applied once, unscaled, in every
//     combination.
//   - Guess. A load with no loadCase cannot be factored and is refused, as is a
//     combination naming a case no load belongs to (almost always a typo), a
//     case named twice, and a non-finite factor.
//   - Anything nonlinear. A combination of a nonlinear analysis is not the sum
//     of its cases; this solver is linear, so here it is.
//
// @design 2026-10-18 — loads tagged by case and factored at solve time, rather
// than one model file per combination, so a deck states its loads once.

#include <cmath>
#include <set>
#include <stdexcept>
#include <string>

#include "loadpath/model.hpp"
#include "loadpath/solver.hpp"

namespace loadpath {

// The factored model for one combination. Throws std::runtime_error on an
// unlabelled load, an unknown or repeated case name, or a non-finite factor.
inline Model applyCombination(const Model& m, const LoadCombination& combo) {
  const std::string who = "combination '" + combo.id + "'";
  std::set<std::string> present;
  auto note = [&](const std::string& c, const char* kind) {
    if (c.empty())
      throw std::runtime_error(who + ": a " + kind +
                               " has no load case, so it cannot be factored");
    present.insert(c);
  };
  for (const NodalLoad& l : m.loads) note(l.loadCase, "load");
  for (const MemberLoad& l : m.memberLoads) note(l.loadCase, "member_load");
  for (const MemberStrain& s : m.memberStrains) note(s.loadCase, "member_strain");

  for (const ShellLoad& l : m.shellLoads) note(l.loadCase, "shell_load");

  std::set<std::string> seen;
  for (const auto& f : combo.factors) {
    if (!seen.insert(f.first).second)
      throw std::runtime_error(who + " names case '" + f.first + "' twice");
    if (!std::isfinite(f.second))
      throw std::runtime_error(who + ": factor on '" + f.first + "' is not finite");
    if (present.count(f.first) == 0)
      throw std::runtime_error(who + " names case '" + f.first +
                               "', which no load belongs to");
  }
  auto factorOf = [&](const std::string& c, double& out) {
    for (const auto& f : combo.factors)
      if (f.first == c) { out = f.second; return true; }
    return false;
  };

  Model r = m;
  r.loads.clear();
  r.memberLoads.clear();
  r.memberStrains.clear();
  r.shellLoads.clear();
  double k = 0.0;
  for (NodalLoad l : m.loads) {
    if (!factorOf(l.loadCase, k)) continue;
    l.Fx *= k; l.Fy *= k; l.Fz *= k;
    l.Mx *= k; l.My *= k; l.Mz *= k;
    r.loads.push_back(l);
  }
  for (MemberLoad l : m.memberLoads) {
    if (!factorOf(l.loadCase, k)) continue;
    l.wx *= k; l.wy *= k; l.wz *= k;
    if (l.w2.has_value())
      for (double& w : *l.w2) w *= k;
    r.memberLoads.push_back(l);
  }
  for (MemberStrain s : m.memberStrains) {
    if (!factorOf(s.loadCase, k)) continue;
    s.eps *= k; s.dT *= k; s.kappaY *= k; s.kappaZ *= k;
    r.memberStrains.push_back(s);
  }
  for (ShellLoad l : m.shellLoads) {
    if (!factorOf(l.loadCase, k)) continue;
    l.pressure *= k; l.wx *= k; l.wy *= k; l.wz *= k;
    r.shellLoads.push_back(l);
  }
  return r;
}

// Look a combination up by id. Throws if the model has none of that name.
inline const LoadCombination& findCombination(const Model& m, const std::string& id) {
  for (const LoadCombination& c : m.combinations)
    if (c.id == id) return c;
  throw std::runtime_error("no combination '" + id + "' in the model");
}

// Solve one combination.
inline Result solveCombination(const Model& m, const LoadCombination& combo) {
  return solve(applyCombination(m, combo));
}

}  // namespace loadpath

#endif  // LOADPATH_COMBINATIONS_HPP
