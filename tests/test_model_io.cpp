// test_model_io — proves the YAML model loader feeds the REAL solver correctly.
//
// @design 2026-07-20 — a cantilever (fixed at node A, tip load at node B) is
// built two ways: (1) programmatically as a Model, (2) from a YAML document via
// parseModel(). Both are handed to the real solve(). We assert the parsed model
// reproduces (a) the closed-form tip deflection P L^3 / (3 E Iy), and (b) the
// programmatic model's full displacement vector, node-for-node. We also round-
// trip through serializeModel() -> parseModel() to prove the writer is faithful.

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const double L = 1000.0, E = 70000.0, nu = 0.33;
  const double A = 500.0, I = 4.0e5, J = 8.0e5, P = 250.0;

  // ---- programmatic reference model -------------------------------------
  Model prog;
  prog.nodes = {{0, 0, 0, 0}, {1, L, 0, 0}};
  prog.sections = {Section{0, A, I, I, J, std::nullopt, std::nullopt}};
  Material pm; pm.id = 0; pm.E = E; pm.nu = nu;
  prog.materials = {pm};
  Member mem; mem.id = 0; mem.fromNode = 0; mem.toNode = 1; mem.section = 0; mem.material = 0;
  prog.members = {mem};
  BoundaryCondition fix; fix.node = 0; fix.fixed = {1, 1, 1, 1, 1, 1};
  prog.bcs = {fix};
  NodalLoad ld; ld.node = 1; ld.Fz = P;  // tip load along +Z
  prog.loads = {ld};
  Result rprog = solve(prog);

  // ---- equivalent YAML document -----------------------------------------
  const std::string yaml =
      "units: {force: N, length: mm, stress: MPa}\n"
      "materials:\n"
      "  - id: al\n"
      "    E_MPa: 70000\n"
      "    poisson: 0.33\n"
      "    yield_MPa: 205\n"
      "sections:\n"
      "  - {id: beam, A_mm2: 500, Iy_mm4: 4.0e5, Iz_mm4: 4.0e5, J_mm4: 8.0e5}\n"
      "nodes:\n"
      "  - {id: A, x: 0, y: 0, z: 0}\n"
      "  - {id: B, x: 1000, y: 0, z: 0}\n"
      "members:\n"
      "  - {id: m1, from: A, to: B, section: beam, material: al}\n"
      "supports:\n"
      "  - {node: A, fix: [true, true, true, true, true, true]}\n"
      "loads:\n"
      "  - {node: B, Fz: 250}\n";
  ModelDoc doc = parseModel(yaml);
  Result ryaml = solve(doc.model);

  // Closed form: tip deflection along z uses Iy (deflection in z bends about y).
  const double deltaZ = P * L * L * L / (3.0 * E * I);
  check_rel(ryaml.displacements[8], deltaZ, 1e-9, "parsed tip w = PL^3/3EIy");

  // Parsed model reproduces the programmatic solution DOF-for-DOF.
  check_true(ryaml.displacements.size() == rprog.displacements.size(),
             "same DOF count");
  double maxdiff = 0.0;
  for (std::size_t i = 0; i < ryaml.displacements.size(); ++i)
    maxdiff = std::max(maxdiff, std::fabs(ryaml.displacements[i] - rprog.displacements[i]));
  check_near(maxdiff, 0.0, 1e-9, "parsed == programmatic displacements");

  // Loader side data.
  check_true(doc.materialYield.size() == 1 && std::fabs(doc.materialYield[0] - 205.0) < 1e-9,
             "material yield carried through");
  check_true(doc.nodeLabel.size() == 2 && doc.nodeLabel[0] == "A", "node labels");

  // ---- serialize -> parse -> solve round-trip ---------------------------
  const std::string out = serializeModel(doc);
  ModelDoc doc2 = parseModel(out);
  Result rround = solve(doc2.model);
  double rdiff = 0.0;
  for (std::size_t i = 0; i < rround.displacements.size(); ++i)
    rdiff = std::max(rdiff, std::fabs(rround.displacements[i] - ryaml.displacements[i]));
  check_near(rdiff, 0.0, 1e-9, "serialize->parse round-trip solution stable");

  // ---- datum references: inline table, datums_file, mirror and offsets ----
  {
    const std::string tail =
        "nodes:\n"
        "  - {id: A, ref: hole-1}\n"
        "  - {id: B, ref: hole-1, mirror_y: true}\n"
        "  - {id: C, ref: hole-2, dx: 5, dy: -2, dz: 1.5}\n";
    ModelDoc d = parseModel(
        "datums:\n"
        "  - {id: hole-1, x: 2000, y: 400, z: 350}\n"
        "  - {id: hole-2, x: 1700, y: 400, z: 500}\n" + tail);
    const Node& a = d.model.nodes[0];
    const Node& b = d.model.nodes[1];
    const Node& c = d.model.nodes[2];
    check_true(a.x == 2000 && a.y == 400 && a.z == 350, "ref takes the datum's point");
    check_true(b.x == 2000 && b.y == -400 && b.z == 350, "mirror_y negates y");
    check_true(c.x == 1705 && c.y == 398 && c.z == 501.5, "dx/dy/dz offset the datum");
    ModelDoc back = parseModel(serializeModel(d));
    check_true(back.model.nodes[1].y == -400, "a resolved ref serializes as x/y/z");

    const std::string dir = ".";
    const std::string dfile = dir + "/loadpath_test_datums.yaml";
    {
      std::ofstream f(dfile);
      f << "datums:\n  - {id: hole-1, x: 2000, y: 400, z: 350}\n"
           "  - {id: hole-2, x: 1700, y: 400, z: 500}\n";
    }
    ModelDoc viaFile = parseModel("datums_file: loadpath_test_datums.yaml\n" + tail, nullptr, dir);
    check_true(viaFile.model.nodes[2].z == 501.5, "datums_file resolves relative to baseDir");
    std::remove(dfile.c_str());

    auto refused = [](const std::string& text) {
      try {
        parseModel(text);
      } catch (const std::exception&) {
        return true;
      }
      return false;
    };
    check_true(refused("nodes:\n  - {id: A, ref: hole-1}\n"),
               "a ref to an undefined datum raises a clear error");
    check_true(refused("datums: [ {id: d, x: 0, y: 0, z: 0}, {id: d, x: 1, y: 0, z: 0} ]\n"),
               "a datum defined twice is refused");
    check_true(refused("datums: [ {id: d, x: 0, y: 0, z: 0} ]\n"
                       "nodes:\n  - {id: A, ref: d, x: 1, y: 2, z: 3}\n"),
               "a node with both ref and x/y/z is refused");
  }

  // ---- error surface: wrong units asserted ------------------------------
  {
    bool threw = false;
    try {
      parseModel("units: {force: lbf}\n");
    } catch (const std::exception&) { threw = true; }
    check_true(threw, "mismatched units rejected");
  }

  // ---- member_loads: a uniform span load through the deck ----------------
  // Same cantilever, but the tip load replaced by a distributed one, so the
  // answer is a closed form the deck has to reproduce: wL^4/8EI.
  {
    const double w = -0.35;  // N/mm along global +Z
    const std::string y2 =
        "units: {force: N, length: mm, stress: MPa}\n"
        "materials:\n"
        "  - {id: al, E_MPa: 70000, poisson: 0.33}\n"
        "sections:\n"
        "  - {id: beam, A_mm2: 500, Iy_mm4: 4.0e5, Iz_mm4: 4.0e5, J_mm4: 8.0e5}\n"
        "nodes:\n"
        "  - {id: A, x: 0, y: 0, z: 0}\n"
        "  - {id: B, x: 1000, y: 0, z: 0}\n"
        "members:\n"
        "  - {id: m1, from: A, to: B, section: beam, material: al}\n"
        "supports:\n"
        "  - {node: A, fix: [true, true, true, true, true, true]}\n"
        "member_loads:\n"
        "  - {member: m1, wz: -0.35}\n";
    ModelDoc d2 = parseModel(y2);
    check_true(d2.model.memberLoads.size() == 1, "member_loads parsed");
    Result r2 = solve(d2.model);
    check_rel(r2.displacements[8], w * std::pow(L, 4) / (8.0 * E * I), 1e-11,
              "deck span load: tip = wL^4/8EI");

    // Round-trip: serialize -> parse -> same answer.
    ModelDoc d3 = parseModel(serializeModel(d2));
    Result r3 = solve(d3.model);
    check_rel(r3.displacements[8], r2.displacements[8], 1e-14,
              "member_loads survives serialize -> parse");

    // frame: local on this +X member with default orientation means local y is
    // global +Z, so wy in the local frame must reproduce wz in the global one.
    const std::string y3 =
        std::string(y2).substr(0, y2.find("member_loads:")) +
        "member_loads:\n  - {member: m1, wy: -0.35, frame: local}\n";
    Result r4 = solve(parseModel(y3).model);
    check_rel(r4.displacements[8], r2.displacements[8], 1e-12,
              "deck frame: local matches the equivalent global load");

    bool threw = false;
    try {
      parseModel(std::string(y2).substr(0, y2.find("member_loads:")) +
                 "member_loads:\n  - {member: nope, wz: -1}\n");
    } catch (const std::exception&) {
      threw = true;
    }
    check_true(threw, "member_loads on an unknown member is an error");
  }

  return finish("test_model_io");
}
