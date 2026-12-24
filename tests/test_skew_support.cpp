// test_skew_support — inclined (skew) supports, BoundaryCondition::frame
// (support_frame.hpp).
//
// The independent witness is rotation invariance. A structure on a roller
// inclined at angle beta, loaded in some direction, is the same physical
// problem as the whole structure, its loads and its supports rotated by
// -beta, where the roller becomes an ordinary global-axis roller that the
// solver has handled since the beginning. Every member force must agree, and
// every displacement must agree once rotated back. Nothing about skew frames
// is used on the reference side.
//
//   (A) inclined roller == the rotated structure on a plain roller;
//   (B) a prescribed displacement along the inclined normal is honoured, and
//       the reaction is purely along that normal;
//   (C) an identity frame changes nothing, to the bit;
//   (D) a stiff link bar (the penalty alternative) approaches (A) only to its
//       conditioning limit — recorded, so the reason for the exact method
//       stays checkable;
//   (E) refusals: non-orthonormal frame, left-handed frame, a second
//       BoundaryCondition on a framed node; and the YAML frame round-trips;
//   (F) diagnostics B4 checks loads in the support frame: a global load on a
//       45-degree pinned bar whose inclined roller leaves the transverse
//       direction free is reported as load_on_floppy_dof, and a load along
//       the bar's axis is not.
//
// DEMONSTRATED FAILING (2026-10-15): with T built from the frame's rows
// instead of its columns (R instead of R^T, i.e. the roller turned the wrong
// way), 69 failures across A, B and D, 40 of them A's in-plane shear and
// moment rows. With support_frame.hpp's T forced to the identity, the same 69
// plus the three E refusals and F (74). C passes under both, as it must. With
// B4 checking global nodal components against the support-frame masks (the
// code before 2026-10-15), all three F rows fail: the transverse load is
// missed and the load along the restrained axis is falsely flagged.
//
// @design 2026-10-13 — skew supports, for Code_Aster SSLL12.

#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "loadpath/diagnostics.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

using Frame = std::array<std::array<double, 3>, 3>;

Frame rotZ(double b) {
  const double c = std::cos(b), s = std::sin(b);
  return Frame{{{c, s, 0.0}, {-s, c, 0.0}, {0.0, 0.0, 1.0}}};
}
Vec3 rot(double b, const Vec3& v) {  // rotate a vector by +b about Z
  const double c = std::cos(b), s = std::sin(b);
  return {c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]};
}

// A small plane frame of beams in X-Y: a triangle pinned at nodes 1 and 4,
// on a roller at node 3, loaded at node 2. Everything is rotated
// by `phi` about Z; `skew` puts the roller's normal at +beta from the
// structure's own Y (so phi = 0, skew = true is the inclined case, and
// phi = -beta, skew = false is the same problem with a plain roller).
Model triangle(double phi, bool skew, double beta, double settle) {
  Model m;
  const Vec3 p[4] = {{0, 0, 0}, {2000, 1500, 0}, {4000, 0, 0}, {2000, 0, 0}};
  for (int i = 0; i < 4; ++i) {
    const Vec3 q = rot(phi, p[i]);
    m.nodes.push_back(Node{i + 1, q[0], q[1], q[2]});
  }
  Section s;
  s.id = 1;
  s.A = 900.0;
  s.Iy = s.Iz = 2.0e6;
  s.J = 1.0e6;
  Material mat;
  mat.id = 1;
  mat.E = 70000.0;
  mat.nu = 0.33;
  m.sections = {s};
  m.materials = {mat};
  const int con[5][2] = {{1, 2}, {2, 3}, {1, 4}, {4, 3}, {2, 4}};
  for (int k = 0; k < 5; ++k) {
    Member mem;
    mem.id = k + 1;
    mem.fromNode = con[k][0];
    mem.toNode = con[k][1];
    mem.section = 1;
    mem.material = 1;
    mem.refVector = std::array<double, 3>{0.0, 0.0, 1.0};
    m.members.push_back(mem);
  }
  // Plane problem: u_z, theta_x, theta_y restrained everywhere.
  for (int n = 1; n <= 4; ++n) {
    if (n == 3) continue;
    BoundaryCondition bc;
    bc.node = n;
    bc.fixed = {false, false, true, true, true, false};
    // Nodes 1 and 4 pinned (rotation invariant), so the structure is
    // externally indeterminate and the roller's stiffness matters to (D).
    if (n == 1 || n == 4) bc.fixed[0] = bc.fixed[1] = true;
    m.bcs.push_back(bc);
  }
  BoundaryCondition r;
  r.node = 3;
  r.fixed = {false, true, true, true, true, false};
  r.prescribed[1] = settle;
  if (skew) {
    r.frame = rotZ(phi + beta);
  } else {
    // Only meaningful when phi + beta == 0: the roller is a global one.
  }
  m.bcs.push_back(r);
  const Vec3 F = rot(phi, {700.0, -2500.0, 0.0});
  m.loads.push_back(NodalLoad{2, F[0], F[1], 0.0, 0.0, 0.0, 0.0});
  return m;
}

double d(const Model& m, const Result& r, NodeId n, int k) {
  DofMap dm(m);
  return r.displacements[dm.dof(n, k)];
}
double re(const Model& m, const Result& r, NodeId n, int k) {
  DofMap dm(m);
  return r.reactions[dm.dof(n, k)];
}

}  // namespace

int main() {
  const double beta = 0.5235987755982988;  // 30 degrees
  const double settle = -1.5;

  // (A) and (B): inclined roller vs the same problem rotated onto a plain one.
  for (double sv : {0.0, settle}) {
    const std::string tag = sv == 0.0 ? " [loaded]" : " [loaded + settled]";
    Model a = triangle(0.0, true, beta, sv);
    Model b = triangle(-beta, false, beta, sv);
    Result ra = solve(a), rb = solve(b);
    double scale = 0.0;
    for (const MemberForce& f : rb.memberForces) scale = std::max(scale, std::fabs(f.axialTension));
    for (std::size_t k = 0; k < ra.memberForces.size(); ++k) {
      check_near(ra.memberForces[k].axialTension, rb.memberForces[k].axialTension,
                 1e-9 * scale, "(A) member axial force matches the rotated problem" + tag);
      for (int c : {2, 4, 8, 10})
        check_near(ra.memberForces[k].fLocal[static_cast<std::size_t>(c)],
                   rb.memberForces[k].fLocal[static_cast<std::size_t>(c)],
                   1e-9 * scale * (c % 6 == 4 ? 4000.0 : 1.0),
                   "(A) member shear and moment match the rotated problem" + tag);
    }
    for (NodeId n = 1; n <= 4; ++n) {
      const Vec3 ub = {d(b, rb, n, 0), d(b, rb, n, 1), 0.0};
      const Vec3 back = rot(beta, ub);
      double um = std::fabs(d(a, ra, 2, 1)) + std::fabs(sv);
      check_near(d(a, ra, n, 0), back[0], 1e-9 * um, "(A) u_x matches, rotated back" + tag);
      check_near(d(a, ra, n, 1), back[1], 1e-9 * um, "(A) u_y matches, rotated back" + tag);
      check_near(d(a, ra, n, 5), d(b, rb, n, 5), 1e-9 * um / 1000.0,
                 "(A) rotation about Z matches" + tag);
    }
    // (B) the roller's own constraint and reaction direction.
    const double nx = -std::sin(beta), ny = std::cos(beta);
    check_near(nx * d(a, ra, 3, 0) + ny * d(a, ra, 3, 1), sv, 1e-12,
               "(B) node 3 displacement along the inclined normal = prescribed" + tag);
    const double rx = re(a, ra, 3, 0), ry = re(a, ra, 3, 1);
    check_near(rx * ny - ry * nx, 0.0, 1e-9 * std::hypot(rx, ry),
               "(B) the roller reaction is along its normal only" + tag);
    check_true(std::hypot(rx, ry) > 100.0, "(B) and is not zero" + tag);
  }

  // (C) identity frame == no frame, to the bit.
  {
    Model a = triangle(0.3, false, 0.0, settle);
    Model b = a;
    for (BoundaryCondition& bc : b.bcs)
      if (bc.node == 3) bc.frame = rotZ(0.0);
    Result ra = solve(a), rb = solve(b);
    bool same = true;
    for (std::size_t i = 0; i < ra.displacements.size(); ++i)
      same = same && ra.displacements[i] == rb.displacements[i];
    check_true(same, "(C) identity frame: displacements bit-identical");
  }

  // (D) The penalty alternative: a stiff link bar from node 3 along the normal
  //     to a fully fixed node. Its error falls as 1/k only until conditioning
  //     takes over; the exact method has neither problem.
  {
    Model exact = triangle(0.0, true, beta, 0.0);
    Result re0 = solve(exact);
    const double ref = re0.memberForces[1].axialTension;
    double best = 1.0;
    for (double kf : {1e2, 1e4, 1e6, 1e8, 1e10}) {
      Model m = triangle(0.0, false, 0.0, 0.0);
      for (auto it = m.bcs.begin(); it != m.bcs.end(); ++it)
        if (it->node == 3) {
          it->fixed = {false, false, true, true, true, false};
        }
      const Vec3 n = {-std::sin(beta), std::cos(beta), 0.0};
      m.nodes.push_back(Node{5, 4000.0 - 1000.0 * n[0], -1000.0 * n[1], 0.0});
      Section ls = m.sections[0];
      ls.id = 2;
      ls.A *= kf;
      ls.Iy = ls.Iz = ls.J = 1e-6;  // a link, not a beam
      m.sections.push_back(ls);
      Member link;
      link.id = 6;
      link.fromNode = 5;
      link.toNode = 3;
      link.section = 2;
      link.material = 1;
      link.refVector = std::array<double, 3>{0.0, 0.0, 1.0};
      m.members.push_back(link);
      BoundaryCondition bc;
      bc.node = 5;
      bc.fixed = {true, true, true, true, true, true};
      m.bcs.push_back(bc);
      Result r = solve(m);
      const double err = std::fabs(r.memberForces[1].axialTension / ref - 1.0);
      std::printf("  penalty link, stiffness x%.0e: member-2 force error %.2e\n", kf, err);
      best = std::min(best, err);
    }
    check_true(best > 1e-13, "(D) the penalty link never reaches round-off agreement");
    check_true(best < 1e-5, "(D) but it does approach the exact answer");
  }

  // (E) Refusals and YAML.
  {
    auto throws = [](Model m) {
      try {
        solve(m);
      } catch (const std::exception&) {
        return true;
      }
      return false;
    };
    Model bad = triangle(0.0, true, beta, 0.0);
    for (BoundaryCondition& bc : bad.bcs)
      if (bc.node == 3) (*bc.frame)[0][0] *= 1.01;
    check_true(throws(bad), "(E) a non-orthonormal frame is refused");
    Model left = triangle(0.0, true, beta, 0.0);
    for (BoundaryCondition& bc : left.bcs)
      if (bc.node == 3) (*bc.frame)[2] = {0.0, 0.0, -1.0};
    check_true(throws(left), "(E) a left-handed frame is refused");
    Model twice = triangle(0.0, true, beta, 0.0);
    BoundaryCondition extra;
    extra.node = 3;
    extra.fixed[5] = true;
    twice.bcs.push_back(extra);
    check_true(throws(twice), "(E) a second BoundaryCondition on a framed node is refused");

    const std::string deck =
        "units: {length: mm, force: N}\n"
        "materials: [ {id: al, E_MPa: 70000, poisson: 0.33} ]\n"
        "sections: [ {id: s, A_mm2: 900, Iy_mm4: 2.0e6, Iz_mm4: 2.0e6, J_mm4: 1.0e6} ]\n"
        "nodes: [ {id: a, x: 0, y: 0, z: 0}, {id: b, x: 3000, y: 0, z: 0} ]\n"
        "members: [ {id: m, from: a, to: b, section: s, material: al} ]\n"
        "supports:\n"
        "  - {node: a, fix: [true,true,true,true,true,true]}\n"
        "  - {node: b, fix: [false,true,true,true,true,false], prescribed: {uy: -0.5}, "
        "frame: [[0.8660254037844386, 0.5, 0], [-0.5, 0.8660254037844386, 0], [0, 0, 1]]}\n"
        "loads: [ {node: b, Fx: 100} ]\n";
    ModelDoc doc = parseModel(deck);
    check_true(doc.model.bcs[1].frame.has_value(), "(E) YAML frame parsed");
    Result r1 = solve(doc.model);
    ModelDoc back = parseModel(serializeModel(doc));
    check_true(back.model.bcs[1].frame.has_value(), "(E) frame survives serialize -> parse");
    check_near(back.model.bcs[1].prescribed[1], -0.5, 0.0,
               "(E) prescribed value survives serialize -> parse");
    Result r2 = solve(back.model);
    for (std::size_t i = 0; i < r1.displacements.size(); ++i)
      check_near(r2.displacements[i], r1.displacements[i], 1e-12,
                 "(E) round trip solves the same");
  }

  // (F) Diagnostics B4 in support-frame coordinates.
  {
    const std::string c = "0.7071067811865476";
    auto deck = [&](const std::string& load) {
      return "units: {length: mm, force: N}\n"
             "materials: [ {id: al, E_MPa: 70000, poisson: 0.33} ]\n"
             "sections: [ {id: s, A_mm2: 900, Iy_mm4: 2.0e6, Iz_mm4: 2.0e6, J_mm4: 1.0e6} ]\n"
             "nodes: [ {id: a, x: 0, y: 0, z: 0}, {id: b, x: 1000, y: 1000, z: 0} ]\n"
             "members: [ {id: m, from: a, to: b, section: s, material: al, "
             "joint: {end1: {kry: 0, krz: 0}, end2: {kry: 0, krz: 0}}} ]\n"
             "supports:\n"
             "  - {node: a, fix: [true,true,true,true,true,true]}\n"
             "  - {node: b, fix: [true,false,true,true,true,true], frame: [[" + c + ", " + c +
             ", 0], [-" + c + ", " + c + ", 0], [0, 0, 1]]}\n"
             "loads: [ " + load + " ]\n";
    };
    auto floppyCount = [](const lp::diag::DiagnosticsReport& r, bool& labelled) {
      int n = 0;
      for (const auto& v : r.validation)
        if (v.kind == "load_on_floppy_dof") {
          ++n;
          if (v.detail.find("support-frame axis") != std::string::npos) labelled = true;
        }
      return n;
    };
    bool labelled = false;
    ModelDoc across = parseModel(deck("{node: b, Fx: 100}"));
    check_true(floppyCount(lp::diag::diagnose(across.model, &across), labelled) == 1,
               "(F) a global Fx on the free transverse frame axis is load_on_floppy_dof");
    check_true(labelled, "(F) the finding names the support-frame axis");
    bool unused = false;
    ModelDoc along = parseModel(deck("{node: b, Fx: 70.71067811865476, Fy: 70.71067811865476}"));
    check_true(floppyCount(lp::diag::diagnose(along.model, &along), unused) == 0,
               "(F) a load along the restrained frame axis is not flagged");
  }

  return finish("test_skew_support");
}
