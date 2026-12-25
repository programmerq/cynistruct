// test_member_strain — thermal and initial-strain loads (model.hpp
// MemberStrain, member_strain.hpp), against closed forms that need no element
// at all: a free member takes up its imposed strain unresisted, a restrained
// one carries -EA*eps or EI*kappa, and anything in between is settled by
// compatibility.
//
//   (A) the vector entries;
//   (B) a free bar and a free cantilever: displacement = imposed strain field,
//       zero member force — both bending planes, EB and Timoshenko;
//   (C) a restrained bar: zero displacement, axial force -EA*eps; posed both
//       as eps and as alpha*dT;
//   (D) clamped-clamped under curvature: uniform moment EI*kappa, no shear;
//   (E) propped cantilever under curvature, Timoshenko: the shear flexibility
//       enters through the redundant, R = -(kappa L^2/2) / (L^3/3EI + L/GAs);
//   (F) a restrained bar with an axial joint spring at one end: the restrained
//       elongation is shared, N = -eps L / (L/EA + 1/ka) (condensed vector);
//   (G) a portal frame heated in its beam: reactions self-equilibrated;
//   (H) the YAML fields parse and round-trip.
//
// DEMONSTRATED FAILING (2026-10-13), each mutation to member_strain.hpp
// rebuilt and watched go red:
//   * f[4] / f[10] signs swapped: 12 failures, every X-Z row of A, B and E
//     (D compares |M| and is blind to it by design; B and E are not).
//   * alpha dropped from memberStrainLocal: 6 failures, the alpha*dT rows of
//     C, G and H; every eps row still passes.
//   * f[0] / f[6] signs swapped: 20 failures across A, B, C, F, G and H (the
//     bar shortens when heated).
// @design 2026-10-13 — thermal and initial-strain loads (docs/TODO.md §2).

#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "loadpath/member_strain.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

Model chain(int n, double L, const Section& sec, const Material& mat) {
  Model m;
  for (int i = 0; i <= n; ++i)
    m.nodes.push_back(Node{i + 1, L * i / n, 0.0, 0.0});
  m.sections = {sec};
  m.materials = {mat};
  for (int i = 0; i < n; ++i) {
    Member mem;
    mem.id = i + 1;
    mem.fromNode = i + 1;
    mem.toNode = i + 2;
    mem.section = sec.id;
    mem.material = mat.id;
    mem.refVector = std::array<double, 3>{0.0, 1.0, 0.0};
    m.members.push_back(mem);
  }
  return m;
}

void fixDofs(Model& m, NodeId node, std::initializer_list<int> dofs) {
  BoundaryCondition* bc = nullptr;
  for (BoundaryCondition& b : m.bcs)
    if (b.node == node) bc = &b;
  if (bc == nullptr) {
    BoundaryCondition nb;
    nb.node = node;
    m.bcs.push_back(nb);
    bc = &m.bcs.back();
  }
  for (int d : dofs) bc->fixed[static_cast<std::size_t>(d)] = true;
}

void restrainToPlane(Model& m, int plane) {
  for (const Node& n : m.nodes) {
    if (plane == 1)
      fixDofs(m, n.id, {2, 3, 4});
    else
      fixDofs(m, n.id, {1, 3, 5});
  }
}

void strainAll(Model& m, double eps, double dT, double ky, double kz) {
  for (const Member& mem : m.members)
    m.memberStrains.push_back(MemberStrain{mem.id, eps, dT, ky, kz});
}

double dofValue(const Model& m, const Vector& v, NodeId n, int d) {
  DofMap dm(m);
  return v[dm.dof(n, d)];
}

const MemberForce& memberOf(const Result& r, MemberId id) {
  for (const MemberForce& f : r.memberForces)
    if (f.id == id) return f;
  throw std::runtime_error("member not found");
}

}  // namespace

int main() {
  const double E = 70000.0, nu = 0.33;
  const double G = E / (2.0 * (1.0 + nu));
  const double A = 1200.0, I = 4.0e6, J = 2.0e6;
  const double L = 600.0;
  const double alpha = 23.1e-6, dT = 85.0;  // aluminium-like, a hot day
  const double eps = 4.0e-4;
  const double kappa = 2.5e-6;  // 1/mm

  Section eb;
  eb.id = 1;
  eb.A = A;
  eb.Iy = I;
  eb.Iz = I;
  eb.J = J;
  Section ts = eb;
  ts.Asy = 0.45 * A;
  ts.Asz = 0.45 * A;
  Material mat;
  mat.id = 1;
  mat.E = E;
  mat.nu = nu;
  mat.alpha = alpha;

  struct Plane {
    int tag, uDof, rDof;
    double sgnW;  // transverse deflection sign for a positive rotation-rate
    bool y;       // curvature about local y (x-z plane) or local z (x-y plane)
    const char* name;
  };
  // theta_z = +dv/dx; theta_y = -dw/dx, so kappa_y > 0 bends w negative.
  const Plane planes[2] = {{1, 1, 5, 1.0, false, "X-Y"},
                           {2, 2, 4, -1.0, true, "X-Z"}};
  const Section* secs[2] = {&eb, &ts};
  const char* secName[2] = {"EB", "Timoshenko"};

  // (A) The vector.
  {
    ElementProps p = makeProps(eb, mat, L);
    const Vector f = initialStrainLocal(p, eps, 3.0 * kappa, kappa);
    check_rel(f[0], -E * A * eps, 1e-15, "(A) f[0] = -EA eps");
    check_rel(f[6], E * A * eps, 1e-15, "(A) f[6] = +EA eps");
    check_rel(f[4], -E * I * 3.0 * kappa, 1e-15, "(A) f[4] = -EIy kappa_y");
    check_rel(f[10], E * I * 3.0 * kappa, 1e-15, "(A) f[10] = +EIy kappa_y");
    check_rel(f[5], -E * I * kappa, 1e-15, "(A) f[5] = -EIz kappa_z");
    check_rel(f[11], E * I * kappa, 1e-15, "(A) f[11] = +EIz kappa_z");
    for (int d : {1, 2, 3, 7, 8, 9})
      check_near(f[d], 0.0, 0.0, "(A) no transverse force or torque");
  }

  // (B) Free members take up the imposed strain with no force.
  for (int s = 0; s < 2; ++s) {
    for (const Plane& pl : planes) {
      for (int n : {1, 4}) {
        Model m = chain(n, L, *secs[s], mat);
        restrainToPlane(m, pl.tag);
        fixDofs(m, 1, {0, pl.uDof, pl.rDof});
        strainAll(m, eps, 0.0, pl.y ? kappa : 0.0, pl.y ? 0.0 : kappa);
        Result r = solve(m);
        char buf[64];
        std::snprintf(buf, sizeof buf, " [%s %s, %d elem]", secName[s], pl.name, n);
        check_rel(dofValue(m, r.displacements, n + 1, 0), eps * L, 1e-12,
                  std::string("(B) free tip u_x = eps L") + buf);
        check_rel(dofValue(m, r.displacements, n + 1, pl.rDof), kappa * L, 1e-12,
                  std::string("(B) free tip rotation = kappa L") + buf);
        check_rel(dofValue(m, r.displacements, n + 1, pl.uDof),
                  pl.sgnW * kappa * L * L / 2.0, 1e-12,
                  std::string("(B) free tip deflection = kappa L^2/2") + buf);
        const double fscale = E * A * eps;
        for (int d = 0; d < 12; ++d)
          check_near(memberOf(r, 1).fLocal[static_cast<std::size_t>(d)], 0.0,
                     1e-9 * fscale * (d % 6 >= 3 ? L : 1.0),
                     std::string("(B) free member carries no force") + buf);
      }
    }
  }

  // (C) Restrained bar, two elements so a node is free: zero displacement,
  //     N = -EA eps, posed as eps and as alpha*dT.
  for (int mode = 0; mode < 2; ++mode) {
    Model m = chain(2, L, eb, mat);
    restrainToPlane(m, 1);
    for (const Node& nd : m.nodes) fixDofs(m, nd.id, {1, 5});
    fixDofs(m, 1, {0});
    fixDofs(m, 3, {0});
    if (mode == 0)
      strainAll(m, eps, 0.0, 0.0, 0.0);
    else
      strainAll(m, 0.0, dT, 0.0, 0.0);
    const double e0 = mode == 0 ? eps : alpha * dT;
    Result r = solve(m);
    const std::string tag = mode == 0 ? " [eps]" : " [alpha dT]";
    check_near(dofValue(m, r.displacements, 2, 0), 0.0, 1e-12 * e0 * L,
               "(C) restrained bar: mid node does not move" + tag);
    check_rel(memberOf(r, 1).axialTension, -E * A * e0, 1e-12,
              "(C) restrained bar: N = -EA eps" + tag);
    check_rel(memberOf(r, 2).axialTension, -E * A * e0, 1e-12,
              "(C) restrained bar: N = -EA eps, second element" + tag);
    check_rel(dofValue(m, r.reactions, 3, 0), -E * A * e0, 1e-12,
              "(C) restrained bar: far support pushes back (-x) with EA eps" + tag);
  }

  // (D) Clamped-clamped under curvature: uniform moment, no shear, no motion.
  for (int s = 0; s < 2; ++s) {
    for (const Plane& pl : planes) {
      Model m = chain(2, L, *secs[s], mat);
      restrainToPlane(m, pl.tag);
      fixDofs(m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(m, 3, {0, pl.uDof, pl.rDof});
      strainAll(m, 0.0, 0.0, pl.y ? kappa : 0.0, pl.y ? 0.0 : kappa);
      Result r = solve(m);
      const std::string p = std::string(" [") + secName[s] + " " + pl.name + "]";
      check_near(dofValue(m, r.displacements, 2, pl.uDof), 0.0, 1e-12 * kappa * L * L,
                 "(D) clamped: mid node does not move" + p);
      check_rel(std::fabs(dofValue(m, r.reactions, 1, pl.rDof)), E * I * kappa, 1e-12,
                "(D) clamped: |M| = EI kappa" + p);
      check_near(dofValue(m, r.reactions, 1, pl.uDof), 0.0, 1e-9 * E * I * kappa / L,
                 "(D) clamped: no shear" + p);
    }
  }

  // (E) Propped cantilever under curvature. Free tip would deflect kappa L^2/2;
  //     the roller takes R = -(kappa L^2/2) / (L^3/3EI + L/GAs).
  for (int s = 0; s < 2; ++s) {
    for (const Plane& pl : planes) {
      const double GAs = secs[s]->Asy.has_value() ? G * *secs[s]->Asy : 0.0;
      const double flex = L * L * L / (3.0 * E * I) + (GAs > 0.0 ? L / GAs : 0.0);
      const double R = -pl.sgnW * (kappa * L * L / 2.0) / flex;
      Model m = chain(1, L, *secs[s], mat);
      restrainToPlane(m, pl.tag);
      fixDofs(m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(m, 2, {pl.uDof});
      strainAll(m, 0.0, 0.0, pl.y ? kappa : 0.0, pl.y ? 0.0 : kappa);
      Result r = solve(m);
      const std::string p = std::string(" [") + secName[s] + " " + pl.name + "]";
      check_rel(dofValue(m, r.reactions, 2, pl.uDof), R, 1e-12,
                "(E) propped: roller reaction" + p);
    }
  }

  // (F) Restrained bar (total length L, two elements) with an axial joint
  //     spring at end 1 of the first: N = -eps L / (L/EA + 1/ka).
  {
    const double ka = 0.7 * E * A / L;
    Model m = chain(2, L, eb, mat);
    restrainToPlane(m, 1);
    for (const Node& nd : m.nodes) fixDofs(m, nd.id, {1, 5});
    fixDofs(m, 1, {0});
    fixDofs(m, 3, {0});
    EndSprings sp;
    sp.ka = ka;
    MemberJoint js;
    js.end1 = sp;
    m.members[0].joint = js;
    strainAll(m, eps, 0.0, 0.0, 0.0);
    Result r = solve(m);
    const double N = -eps * L / (L / (E * A) + 1.0 / ka);
    check_rel(memberOf(r, 1).axialTension, N, 1e-12,
              "(F) sprung restrained bar: N = -eps L / (L/EA + 1/ka)");
    check_rel(memberOf(r, 2).axialTension, N, 1e-12,
              "(F) sprung restrained bar: same N in the unsprung element");
  }

  // (G) Portal frame, beam heated: reactions self-equilibrated, beam elongates.
  {
    Model m;
    m.nodes = {{1, 0, 0, 0}, {2, 0, 0, 3000}, {3, 4000, 0, 3000}, {4, 4000, 0, 0}};
    m.sections = {eb};
    m.materials = {mat};
    for (int i = 0; i < 3; ++i) {
      Member mem;
      mem.id = i + 1;
      mem.fromNode = i + 1;
      mem.toNode = i + 2;
      mem.section = 1;
      mem.material = 1;
      m.members.push_back(mem);
    }
    for (const Node& n : m.nodes) fixDofs(m, n.id, {1, 3, 5});
    fixDofs(m, 1, {0, 2, 4});
    fixDofs(m, 4, {0, 2, 4});
    m.memberStrains.push_back(MemberStrain{2, 0.0, dT, 0.0, 0.0});
    Result r = solve(m);
    const double sx = dofValue(m, r.reactions, 1, 0) + dofValue(m, r.reactions, 4, 0);
    const double sz = dofValue(m, r.reactions, 1, 2) + dofValue(m, r.reactions, 4, 2);
    const double scale = std::fabs(dofValue(m, r.reactions, 1, 0));
    check_true(scale > 0.0, "(G) heating a restrained beam produces reactions");
    check_near(sx, 0.0, 1e-9 * scale, "(G) portal: sum R_x = 0");
    check_near(sz, 0.0, 1e-9 * scale, "(G) portal: sum R_z = 0");
    check_true(dofValue(m, r.displacements, 3, 0) - dofValue(m, r.displacements, 2, 0) > 0.0,
               "(G) portal: the heated beam got longer");
  }

  // (H) YAML: alpha_per_K and member_strains parse, and dT == eps.
  {
    const std::string head =
        "units: {length: mm, force: N}\n"
        "materials: [ {id: al, E_MPa: 70000, poisson: 0.33, alpha_per_K: 2.31e-5} ]\n"
        "sections: [ {id: s, A_mm2: 1200, Iy_mm4: 4.0e6, Iz_mm4: 4.0e6, J_mm4: 2.0e6} ]\n"
        "nodes: [ {id: n1, x: 0, y: 0, z: 0}, {id: n2, x: 600, y: 0, z: 0} ]\n"
        "members: [ {id: m1, from: n1, to: n2, section: s, material: al} ]\n"
        "supports: [ {node: n1, fix: [true,true,true,true,true,true]} ]\n";
    ModelDoc a = parseModel(head + "member_strains: [ {member: m1, dT: 85} ]\n");
    ModelDoc b = parseModel(head + "member_strains: [ {member: m1, eps: 1.9635e-3, kappa_z: 2.5e-6} ]\n");
    check_rel(a.model.materials[0].alpha, 2.31e-5, 0.0, "(H) alpha_per_K parsed");
    Result ra = solve(a.model);
    check_rel(ra.displacements[6], alpha * dT * L, 1e-12, "(H) dT reaches the solve as alpha dT L");
    Result rb = solve(b.model);
    // Default triad on an X member: local y = global Z, local z = -global Y,
    // so kappa_z rotates node 2 about global -Y: theta_y(global) = -kappa L.
    check_rel(rb.displacements[10], -kappa * L, 1e-12, "(H) kappa_z reaches the solve");
    ModelDoc back = parseModel(serializeModel(b));
    Result rc = solve(back.model);
    check_rel(rc.displacements[6], rb.displacements[6], 1e-12, "(H) round trip keeps eps");
    check_rel(rc.displacements[10], rb.displacements[10], 1e-12, "(H) round trip keeps kappa");
    ModelDoc backA = parseModel(serializeModel(a));
    check_rel(solve(backA.model).displacements[6], ra.displacements[6], 1e-12,
              "(H) round trip keeps alpha and dT");
  }

  return finish("test_member_strain");
}
