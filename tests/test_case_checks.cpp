// test_case_checks — named case points, and the refusals that keep a load case
// from returning a number that is not an answer (case_checks.hpp).
//
// The named-point checks use a property with an exact answer: a member that
// hangs off the structure unloaded and unsupported adds no stiffness between
// any other two points. So a frame with stubs ahead of its axles or outboard of
// its axle nodes must give, with its axles named, the stiffness of the frame
// without them. Guessing from the extents gets both wrong.
//
// Demonstrated failing 2026-12-24, one mutation at a time: casePoint() made to
// always guess; the torsion arm put back to the model's full width; and each of
// requireDistinct, requireTrustworthy's pivot and balance tests, requireMoved
// and requireBareDeck made to return early. Every one turned this test red.

#include <cmath>
#include <string>

#include "loadpath/frame_gen.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/scenario_cases.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

NodeId nodeId(const ModelDoc& d, const std::string& label) {
  for (std::size_t i = 0; i < d.nodeLabel.size(); ++i)
    if (d.nodeLabel[i] == label) return static_cast<NodeId>(i);
  throw std::runtime_error("no node " + label);
}

// Add a free-ended stub from `at`, displaced by (dx, dy, 0).
void addStub(ModelDoc& d, const std::string& at, double dx, double dy, const std::string& id) {
  const Node base = d.model.nodes[nodeId(d, at)];
  Node n = base;
  n.id = static_cast<NodeId>(d.model.nodes.size());
  n.x += dx;
  n.y += dy;
  d.model.nodes.push_back(n);
  d.nodeLabel.push_back(id);
  Member m = d.model.members[0];
  m.id = static_cast<MemberId>(d.model.members.size());
  m.fromNode = base.id;
  m.toNode = n.id;
  d.model.members.push_back(m);
  d.memberLabel.push_back("m_" + id);
}

void nameAll(ModelDoc& d) {
  d.casePoints = {{"front_left", nodeId(d, "FL")}, {"front_right", nodeId(d, "FR")},
                  {"rear_left", nodeId(d, "RL")},  {"rear_right", nodeId(d, "RR")},
                  {"mid_left", nodeId(d, "ML")},   {"mid_right", nodeId(d, "MR")},
                  {"jack", nodeId(d, "ML")},       {"roof_left", nodeId(d, "FUL")},
                  {"roof_right", nodeId(d, "FUR")}};
}

// The message of the exception `f` throws; empty if it does not throw.
template <class F>
std::string refusal(F f) {
  try {
    f();
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

bool has(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

}  // namespace

int main() {
  const ModelDoc plain = generate2door();
  const double kBend = runCase(plain, LoadCase::Bending, 6000.0).stiffness;
  const double kTors = runCase(plain, LoadCase::Torsion, 3000.0).stiffness;
  const double kPoint = runCase(plain, LoadCase::Point, 4000.0).stiffness;

  // ---- naming the nodes the guess would have picked changes nothing -------
  {
    ModelDoc d = plain;
    nameAll(d);
    check_rel(runCase(d, LoadCase::Bending, 6000.0).stiffness, kBend, 1e-12, "named = guessed, bending");
    check_rel(runCase(d, LoadCase::Torsion, 3000.0).stiffness, kTors, 1e-12, "named = guessed, torsion");
    check_rel(runScenario(d, LoadCase::RoofCrush).stiffness,
              runScenario(plain, LoadCase::RoofCrush).stiffness, 1e-12, "named = guessed, roofcrush");
  }

  // ---- stubs ahead of the front axle: only named points get it right ------
  {
    ModelDoc d = plain;
    addStub(d, "FL", -600.0, 0.0, "stubL");
    addStub(d, "FR", -600.0, 0.0, "stubR");
    const double guessed = runCase(d, LoadCase::Bending, 6000.0).stiffness;
    check_true(std::fabs(guessed / kBend - 1.0) > 0.05, "guessing takes the overhang for the axle");
    nameAll(d);
    check_rel(runCase(d, LoadCase::Bending, 6000.0).stiffness, kBend, 1e-9, "overhang, bending");
    check_rel(runCase(d, LoadCase::Torsion, 3000.0).stiffness, kTors, 1e-9, "overhang, torsion");
    check_rel(runCase(d, LoadCase::Point, 4000.0).stiffness, kPoint, 1e-9, "overhang, point");
  }

  // ---- stubs outboard of the axle nodes: the couple's arm is unchanged ----
  {
    ModelDoc d = plain;
    addStub(d, "ML", 0.0, -300.0, "wideL");
    addStub(d, "MR", 0.0, 300.0, "wideR");
    nameAll(d);
    check_rel(runCase(d, LoadCase::Torsion, 3000.0).stiffness, kTors, 1e-9,
              "torsion arm is the loaded nodes' spacing, not the model's width");
  }

  // ---- point refusals -----------------------------------------------------
  {
    ModelDoc d = plain;
    nameAll(d);
    d.casePoints.erase("mid_left");
    check_true(has(refusal([&] { runCase(d, LoadCase::Bending, 6000.0); }), "'mid_left'"),
               "a needed point left unnamed is refused by name");
    check_true(refusal([&] { runCase(d, LoadCase::Torsion, 3000.0); }).empty(),
               "a case that does not need it still runs");
    nameAll(d);
    d.casePoints["mid_left"] = d.casePoints["front_left"];
    check_true(has(refusal([&] { runCase(d, LoadCase::Bending, 6000.0); }), "same node"),
               "two points on one node are refused");

    // Mid-floor nodes 10 mm above the rest: the guess used to land the load on
    // the front supports and report infinite stiffness.
    ModelDoc raised = plain;
    raised.model.nodes[nodeId(raised, "ML")].z += 10.0;
    raised.model.nodes[nodeId(raised, "MR")].z += 10.0;
    check_true(has(refusal([&] { runCase(raised, LoadCase::Bending, 6000.0); }), "case_points"),
               "a guess that collapses is refused and points at case_points");
    nameAll(raised);
    const double k = runCase(raised, LoadCase::Bending, 6000.0).stiffness;
    check_true(std::fabs(k / kBend - 1.0) < 0.05, "and named, it gives a stiffness close to the flat floor's");
  }

  // ---- parsing ------------------------------------------------------------
  {
    ModelDoc d = plain;
    nameAll(d);
    const ModelDoc back = parseModel(serializeModel(d));
    check_true(back.casePoints == d.casePoints, "case_points round-trips");
    const std::string text = serializeModel(plain);
    check_true(has(refusal([&] { parseModel(text + "\ncase_points: {front_lefft: FL}\n"); }), "front_lefft"),
               "an unknown point name is refused");
    check_true(has(refusal([&] { parseModel(text + "\ncase_points: {front_left: nope}\n"); }), "nope"),
               "an unknown node is refused");
  }

  // ---- a deck with its own supports is not a case deck --------------------
  {
    ModelDoc d = plain;
    detail_lc::fixDofs(d.model, nodeId(d, "ML"), {{true, true, true, false, false, false}});
    check_true(has(refusal([&] { runCase(d, LoadCase::Bending, 6000.0); }), "--solve"), "own supports, stiffness case");
    check_true(has(refusal([&] { runScenario(d, LoadCase::Bump); }), "--solve"), "own supports, scenario");
  }

  // ---- a mass-driven case needs mass --------------------------------------
  {
    ModelDoc d = plain;
    d.model.masses.clear();
    for (Material& m : d.model.materials) m.density.reset();
    check_true(has(refusal([&] { runScenario(d, LoadCase::Bump); }), "mass"), "no mass, no inertial case");
  }

  // ---- result refusals ----------------------------------------------------
  {
    // A cantilever whose outer half hangs on an almost-free hinge. It factors,
    // so solve() returns a deflection; the pivot ratio says it is a mechanism.
    ModelDoc d;
    d.nodeLabel = {"A", "B", "C"};
    d.model.nodes = {{0, 0, 0, 0}, {1, 1000, 0, 0}, {2, 2000, 0, 0}};
    Section s; s.id = 0; s.A = 500; s.Iy = 1e5; s.Iz = 1e5; s.J = 2e5;
    Material mat; mat.id = 0; mat.E = 200000; mat.nu = 0.3;
    d.model.sections = {s};
    d.model.materials = {mat};
    Member ab; ab.id = 0; ab.fromNode = 0; ab.toNode = 1;
    Member bc = ab; bc.id = 1; bc.fromNode = 1; bc.toNode = 2;
    d.model.members = {ab, bc};
    detail_lc::fixDofs(d.model, 0, {{true, true, true, true, true, true}});
    NodalLoad p; p.node = 2; p.Fz = -10.0;
    d.model.loads = {p};
    const Result good = solve(d.model);
    check_true(refusal([&] { requireTrustworthy(d, d.model, good); }).empty(), "a sound solve is accepted");

    MemberJoint hinge;
    hinge.end1.kry = 0.1;  // N.mm/rad against a member EI/L of 2e7
    ModelDoc loose = d;
    loose.model.members[1].joint = hinge;
    const Result bad = solve(loose.model);
    check_true(std::isfinite(bad.displacements[14]), "solve() itself lets the near-mechanism through");
    check_true(has(refusal([&] { requireTrustworthy(loose, loose.model, bad); }), "mechanism"),
               "the pivot ratio refuses it");

    Result off = good;
    off.reactions[2] *= 1.001;
    check_true(has(refusal([&] { requireTrustworthy(d, d.model, off); }), "balance"),
               "reactions 0.1 % out of balance are refused");
    check_true(has(refusal([] { requireMoved(0.0, "twist"); }), "twist"), "zero movement is refused");
  }

  return finish("test_case_checks");
}
