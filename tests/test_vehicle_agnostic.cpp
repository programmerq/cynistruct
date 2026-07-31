// test_vehicle_agnostic — proves the Part A vehicle-agnostic framing changes are
// PACKAGING-ONLY: the solver-ignored schema hooks (`archetype:`, per-node/member
// `role:` / `tags:`) parse into ModelDoc side-tables but never perturb the
// numeric solve. The prime invariant (spec Part A / D.5): a deck carrying the
// hooks solves BYTE-IDENTICALLY to the same deck without them.
//
// @design 2026-07-21 — drives the real parseModel() + solve() + serializeModel().

#include <cmath>
#include <string>

#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

// The SAME structural deck, with and without the solver-ignored semantic hooks.
const char* kBare =
    "units: {force: N, length: mm, stress: MPa}\n"
    "materials:\n  - {id: al, E_MPa: 68000, poisson: 0.33}\n"
    "sections:\n  - {id: rail, A_mm2: 684, Iy_mm4: 2.0e5, Iz_mm4: 3.2e5, J_mm4: 3.8e5}\n"
    "nodes:\n"
    "  - {id: A, x: 0, y: 0, z: 0}\n"
    "  - {id: B, x: 1500, y: 0, z: 0}\n"
    "  - {id: C, x: 3000, y: 0, z: 0}\n"
    "members:\n"
    "  - {id: m0, from: A, to: B, section: rail, material: al}\n"
    "  - {id: m1, from: B, to: C, section: rail, material: al}\n"
    "supports:\n  - {node: A, fix: [true, true, true, true, true, true]}\n"
    "loads:\n  - {node: C, Fx: 0, Fy: 0, Fz: -900, Mx: 0, My: 0, Mz: 0}\n";

const char* kTagged =
    "units: {force: N, length: mm, stress: MPa}\n"
    "archetype: 2door\n"
    "materials:\n  - {id: al, E_MPa: 68000, poisson: 0.33}\n"
    "sections:\n  - {id: rail, A_mm2: 684, Iy_mm4: 2.0e5, Iz_mm4: 3.2e5, J_mm4: 3.8e5}\n"
    "nodes:\n"
    "  - {id: A, x: 0, y: 0, z: 0, role: front_ring, tags: [corner, front]}\n"
    "  - {id: B, x: 1500, y: 0, z: 0, role: rocker_mid}\n"
    "  - {id: C, x: 3000, y: 0, z: 0}\n"
    "members:\n"
    "  - {id: m0, from: A, to: B, section: rail, material: al, role: rocker, tags: [primary, sill]}\n"
    "  - {id: m1, from: B, to: C, section: rail, material: al}\n"
    "supports:\n  - {node: A, fix: [true, true, true, true, true, true]}\n"
    "loads:\n  - {node: C, Fx: 0, Fy: 0, Fz: -900, Mx: 0, My: 0, Mz: 0}\n";

}  // namespace

int main() {
  ModelDoc bare = parseModel(kBare);
  ModelDoc tagged = parseModel(kTagged);

  Result rb = solve(bare.model);
  Result rt = solve(tagged.model);

  // ---- BYTE-IDENTICAL numeric output (exact equality, last digit) ----------
  check_true(rb.displacements.size() == rt.displacements.size(), "same DOF count");
  bool identical = true;
  for (std::size_t i = 0; i < rb.displacements.size(); ++i)
    if (rb.displacements[i] != rt.displacements[i]) identical = false;
  check_true(identical, "displacements are BYTE-IDENTICAL with vs without the hooks");
  bool reactId = true;
  for (std::size_t i = 0; i < rb.reactions.size(); ++i)
    if (rb.reactions[i] != rt.reactions[i]) reactId = false;
  check_true(reactId, "reactions are BYTE-IDENTICAL with vs without the hooks");
  bool memId = (rb.memberForces.size() == rt.memberForces.size());
  for (std::size_t i = 0; i < rb.memberForces.size() && memId; ++i)
    for (int k = 0; k < 12; ++k)
      if (rb.memberForces[i].fLocal[k] != rt.memberForces[i].fLocal[k]) memId = false;
  check_true(memId, "member end forces are BYTE-IDENTICAL with vs without the hooks");

  // ---- The hooks actually parsed into the side-tables ----------------------
  check_true(tagged.archetype == "2door", "top-level archetype parsed");
  check_true(bare.archetype.empty(), "untagged deck has empty archetype");
  check_true(tagged.nodeRole.size() == 3 && tagged.nodeRole[0] == "front_ring" &&
                 tagged.nodeRole[1] == "rocker_mid" && tagged.nodeRole[2] == "",
             "per-node role side-table parsed (untagged node = \"\")");
  check_true(tagged.memberRole.size() == 2 && tagged.memberRole[0] == "rocker" &&
                 tagged.memberRole[1] == "",
             "per-member role side-table parsed");
  check_true(tagged.nodeTags.size() == 3 && tagged.nodeTags[0].size() == 2 &&
                 tagged.nodeTags[0][0] == "corner" && tagged.nodeTags[0][1] == "front" &&
                 tagged.nodeTags[2].empty(),
             "per-node tags parsed");
  check_true(tagged.memberTags.size() == 2 && tagged.memberTags[0].size() == 2 &&
                 tagged.memberTags[0][1] == "sill" && tagged.memberTags[1].empty(),
             "per-member tags parsed");

  // ---- Serialize round-trip preserves the hooks ----------------------------
  ModelDoc round = parseModel(serializeModel(tagged));
  check_true(round.archetype == "2door", "archetype survives serialize round-trip");
  check_true(round.nodeRole.size() == 3 && round.nodeRole[0] == "front_ring",
             "node role survives serialize round-trip");
  check_true(round.memberRole.size() == 2 && round.memberRole[0] == "rocker",
             "member role survives serialize round-trip");
  check_true(round.nodeTags[0].size() == 2 && round.nodeTags[0][0] == "corner",
             "node tags survive serialize round-trip");
  check_true(round.memberTags[0].size() == 2 && round.memberTags[0][0] == "primary",
             "member tags survive serialize round-trip");

  // ---- And the serialized-then-reparsed model still solves byte-identically -
  Result rr = solve(round.model);
  bool roundId = true;
  for (std::size_t i = 0; i < rb.displacements.size(); ++i)
    if (rb.displacements[i] != rr.displacements[i]) roundId = false;
  check_true(roundId, "serialize->parse round-trip solves byte-identically to the bare deck");

  return finish("test_vehicle_agnostic");
}
