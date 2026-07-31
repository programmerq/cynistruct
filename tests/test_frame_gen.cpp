// test_frame_gen — the generic 2-door spaceframe generator.
//
// @design 2026-07-20 — generate the frame, apply a bending case, solve through
// the REAL solver, and assert (a) the solve succeeds (the frame is not a
// mechanism — the LDL^T guard throws on a singular/mechanism system, so a clean
// return IS the not-a-mechanism assertion), and (b) global static equilibrium
// holds in ALL SIX wrench components: globalWrench(reactions) +
// globalWrench(applied) == 0 about the origin (forces AND lever-arm moments).
// Also round-trips the frame through serializeModel -> parseModel -> solve.

#include <array>
#include <cmath>

#include "loadpath/assembly.hpp"
#include "loadpath/frame_gen.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  ModelDoc doc = generate2door();
  check_true(doc.model.nodes.size() == 10, "frame has 10 nodes");
  check_true(doc.model.members.size() == 21, "frame has 21 members");

  // Apply a global bending case and solve (throws if it were a mechanism).
  const double load = 6000.0;  // N total, downward at mid-wheelbase
  CaseResult cr = runCase(doc, LoadCase::Bending, load);

  // ---- global equilibrium, all 6 wrench components -----------------------
  DofMap dm(cr.model);
  Vector applied = assembleLoads(cr.model, dm);
  auto wR = globalWrench(cr.model, cr.result.reactions);
  auto wA = globalWrench(cr.model, applied);
  const char* comp[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
  // scale tolerance to the load and its lever arms (mm)
  const double lever = 4000.0;
  for (int k = 0; k < 6; ++k) {
    const double tol = 1e-6 * (load * (k < 3 ? 1.0 : lever)) + 1e-6;
    check_near(wR[k] + wA[k], 0.0, tol,
               std::string("equilibrium ") + comp[k]);
  }

  // ---- sign-sensible: downward load -> downward (negative uz) deflection --
  check_true(cr.deflection < 0.0, "bending deflection is downward (uz<0)");
  check_true(std::isfinite(cr.stiffness) && cr.stiffness > 0.0, "bending stiffness finite +");

  // ---- serialize -> parse -> solve round-trip ---------------------------
  const std::string yaml = serializeModel(doc);
  ModelDoc doc2 = parseModel(yaml);
  check_true(doc2.model.members.size() == doc.model.members.size(),
             "round-trip preserves member count");
  CaseResult cr2 = runCase(doc2, LoadCase::Bending, load);
  check_rel(cr2.stiffness, cr.stiffness, 1e-9, "round-trip stiffness stable");

  return finish("test_frame_gen");
}
