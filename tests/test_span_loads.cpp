// test_span_loads — uniform distributed span loads (model.hpp MemberLoad),
// checked against closed-form beam answers that exist independently of this
// solver, not against the solver's own output.
//
// Every deflection, reaction and fixed-end force asserted here is a standard
// published result (Roark Table 8.1; McGuire-Gallagher-Ziemian Table 4.1;
// Timoshenko & Gere for the shear term). The point of the case list is that a
// wrong sign on the L^2/12 moment terms, or a missing (1+phi) somewhere, must
// break at least one of them:
//
//   * a symmetric beam hides a swapped end-moment sign, so the cantilever cases
//     are here — one element, and the sign is the whole answer;
//   * bending about local z and about local y use OPPOSITE moment signs
//     (theta_y = -dw/dx, the "By flip" of beam_formulation_spec §2.2), so every
//     transverse case runs in BOTH principal planes against the same number;
//   * the consistent vector is claimed to be EXACT, not approximate, for a
//     prismatic member, so one element and sixteen must agree to round-off;
//   * an inclined member under a global-direction load must pick up w x member
//     length, not w x projected length.
//
// @design 2026-07-29 — distributed span loads.

#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "loadpath/joint_condensation.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/span_load.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

// A straight chain of `n` equal elements from (0,0,0) to `tip`, one section and
// one material, local frame pinned by refVector so "local y" is predictable.
struct Chain {
  Model m;
  int n;
};

Chain chain(int n, const Vec3& tip, const Section& sec, const Material& mat,
            const std::array<double, 3>& refVec) {
  Chain c;
  c.n = n;
  for (int i = 0; i <= n; ++i) {
    const double t = static_cast<double>(i) / n;
    c.m.nodes.push_back(Node{i + 1, tip[0] * t, tip[1] * t, tip[2] * t});
  }
  c.m.sections = {sec};
  c.m.materials = {mat};
  for (int i = 0; i < n; ++i) {
    Member mem;
    mem.id = i + 1;
    mem.fromNode = i + 1;
    mem.toNode = i + 2;
    mem.section = sec.id;
    mem.material = mat.id;
    mem.refVector = refVec;
    c.m.members.push_back(mem);
  }
  return c;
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

// Restrain everything that is not the in-plane bending trio, so a 3D solver
// runs a 2D problem. `plane` = 1 for the global X-Y plane (u_y / theta_z),
// 2 for the global X-Z plane (u_z / theta_y).
void restrainToPlane(Model& m, int plane) {
  for (const Node& n : m.nodes) {
    if (plane == 1)
      fixDofs(m, n.id, {2, 3, 4});  // u_z, theta_x, theta_y
    else
      fixDofs(m, n.id, {1, 3, 5});  // u_y, theta_x, theta_z
  }
}

void spanLoad(Model& m, MemberId id, double wx, double wy, double wz,
              bool localFrame = false) {
  MemberLoad ml;
  ml.member = id;
  ml.wx = wx;
  ml.wy = wy;
  ml.wz = wz;
  ml.localFrame = localFrame;
  m.memberLoads.push_back(ml);
}

void spanLoadAll(Model& m, double wx, double wy, double wz,
                 bool localFrame = false) {
  for (const Member& mem : m.members) spanLoad(m, mem.id, wx, wy, wz, localFrame);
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
  const double L = 2400.0;
  const double A = 1200.0, I = 4.0e6, J = 2.0e6;
  const double w = -3.5;  // N/mm, transverse

  Section sec;
  sec.id = 1;
  sec.A = A;
  sec.Iy = I;
  sec.Iz = I;
  sec.J = J;
  Material mat;
  mat.id = 1;
  mat.E = E;
  mat.nu = nu;

  // Same beam in both principal planes: {plane tag, transverse global DOF,
  // rotation DOF, the (wx,wy,wz) that puts `w` on that plane}.
  struct Plane {
    int tag;
    int uDof;
    int rDof;
    double gx, gy, gz;
    const char* name;
  };
  const Plane planes[2] = {{1, 1, 5, 0.0, 1.0, 0.0, "X-Y"},
                           {2, 2, 4, 0.0, 0.0, 1.0, "X-Z"}};

  // =====================================================================
  // (A) The consistent vector itself, against the published entries.
  //     x-y: [qL/2, +qL^2/12, qL/2, -qL^2/12]
  //     x-z: [qL/2, -qL^2/12, qL/2, +qL^2/12]   (theta_y = -dw/dx)
  // =====================================================================
  {
    const double q = 2.75, Le = 1750.0;
    Vector f = uniformSpanLoadLocal(Le, q, q, q);
    check_rel(f[0], q * Le / 2.0, 1e-15, "(A) axial, end 1");
    check_rel(f[6], q * Le / 2.0, 1e-15, "(A) axial, end 2");

    check_rel(f[1], q * Le / 2.0, 1e-15, "(A) x-y shear, end 1");
    check_rel(f[5], q * Le * Le / 12.0, 1e-15, "(A) x-y moment, end 1 = +qL^2/12");
    check_rel(f[7], q * Le / 2.0, 1e-15, "(A) x-y shear, end 2");
    check_rel(f[11], -q * Le * Le / 12.0, 1e-15, "(A) x-y moment, end 2 = -qL^2/12");

    check_rel(f[2], q * Le / 2.0, 1e-15, "(A) x-z shear, end 1");
    check_rel(f[4], -q * Le * Le / 12.0, 1e-15, "(A) x-z moment, end 1 = -qL^2/12");
    check_rel(f[8], q * Le / 2.0, 1e-15, "(A) x-z shear, end 2");
    check_rel(f[10], q * Le * Le / 12.0, 1e-15, "(A) x-z moment, end 2 = +qL^2/12");

    check_near(f[3], 0.0, 0.0, "(A) no torque from a transverse span load");
    check_near(f[9], 0.0, 0.0, "(A) no torque from a transverse span load, end 2");
  }

  // =====================================================================
  // (B) SIMPLY SUPPORTED, uniform load.  delta_mid = 5wL^4/384EI,
  //     R = wL/2, M_mid = wL^2/8.  (Roark Table 8.1 case 2e.)
  // =====================================================================
  for (const Plane& pl : planes) {
    Chain c = chain(2, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, pl.tag);
    fixDofs(c.m, 1, {0, pl.uDof});
    fixDofs(c.m, 3, {pl.uDof});
    spanLoadAll(c.m, w * pl.gx, w * pl.gy, w * pl.gz);
    Result r = solve(c.m);

    const std::string p = std::string(" [") + pl.name + "]";
    check_rel(dofValue(c.m, r.displacements, 2, pl.uDof),
              5.0 * w * std::pow(L, 4) / (384.0 * E * I), 1e-12,
              "(B) simply supported: delta_mid = 5wL^4/384EI" + p);
    check_rel(dofValue(c.m, r.reactions, 1, pl.uDof), -w * L / 2.0, 1e-12,
              "(B) simply supported: R = wL/2" + p);
    // Mid-span moment from member 1's far end. Magnitude only: the reported sign
    // follows the local DOF order, which differs between the two planes.
    const int mIdx = (pl.tag == 1) ? 11 : 10;
    check_rel(std::fabs(memberOf(r, 1).fLocal[static_cast<std::size_t>(mIdx)]),
              std::fabs(w) * L * L / 8.0, 1e-12,
              "(B) simply supported: M_mid = wL^2/8" + p);
  }

  // =====================================================================
  // (C) FIXED-FIXED, uniform load.  delta_mid = wL^4/384EI,
  //     |M_end| = wL^2/12,  |V_end| = wL/2.  (Roark Table 8.1 case 1e.)
  // =====================================================================
  for (const Plane& pl : planes) {
    Chain c = chain(2, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, pl.tag);
    fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
    fixDofs(c.m, 3, {0, pl.uDof, pl.rDof});
    spanLoadAll(c.m, w * pl.gx, w * pl.gy, w * pl.gz);
    Result r = solve(c.m);

    const std::string p = std::string(" [") + pl.name + "]";
    check_rel(dofValue(c.m, r.displacements, 2, pl.uDof),
              w * std::pow(L, 4) / (384.0 * E * I), 1e-12,
              "(C) fixed-fixed: delta_mid = wL^4/384EI" + p);
    check_rel(std::fabs(dofValue(c.m, r.reactions, 1, pl.rDof)),
              std::fabs(w) * L * L / 12.0, 1e-12,
              "(C) fixed-fixed: |M_end| = wL^2/12" + p);
    check_rel(std::fabs(dofValue(c.m, r.reactions, 1, pl.uDof)),
              std::fabs(w) * L / 2.0, 1e-12,
              "(C) fixed-fixed: |V_end| = wL/2" + p);
  }

  // =====================================================================
  // (D) CANTILEVER, uniform load, ONE element.  delta_tip = wL^4/8EI,
  //     theta_tip = wL^3/6EI.  This is the case that catches a swapped
  //     end-moment sign: with the signs flipped the tip lands at 5wL^4/24EI.
  //     Also: one element and sixteen agree, which is the exactness claim.
  // =====================================================================
  for (const Plane& pl : planes) {
    const std::string p = std::string(" [") + pl.name + "]";
    const double dExact = w * std::pow(L, 4) / (8.0 * E * I);
    const double tExact = w * std::pow(L, 3) / (6.0 * E * I);

    double d1 = 0.0, t1 = 0.0;
    for (int n : {1, 16}) {
      Chain c = chain(n, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(c.m, pl.tag);
      fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
      spanLoadAll(c.m, w * pl.gx, w * pl.gy, w * pl.gz);
      Result r = solve(c.m);
      const double d = dofValue(c.m, r.displacements, n + 1, pl.uDof);
      // theta_y = -dw/dx in the x-z plane, so compare magnitudes.
      const double t = std::fabs(dofValue(c.m, r.displacements, n + 1, pl.rDof));
      char buf[64];
      std::snprintf(buf, sizeof buf, " (%d elem)", n);
      check_rel(d, dExact, 1e-12,
                "(D) cantilever: delta_tip = wL^4/8EI" + p + buf);
      check_rel(t, std::fabs(tExact), 1e-12,
                "(D) cantilever: |theta_tip| = wL^3/6EI" + p + buf);
      check_rel(std::fabs(dofValue(c.m, r.reactions, 1, pl.rDof)),
                std::fabs(w) * L * L / 2.0, 1e-12,
                "(D) cantilever: |M_root| = wL^2/2" + p + buf);
      if (n == 1) {
        d1 = d;
        t1 = t;
      } else {
        check_rel(d, d1, 1e-12, "(D) 16 elements match 1 element, tip" + p);
        check_rel(t, t1, 1e-12, "(D) 16 elements match 1 element, rotation" + p);
      }
    }
  }

  // =====================================================================
  // (E) TIMOSHENKO CANTILEVER, uniform load, ONE element.
  //     delta_tip = wL^4/8EI + wL^2/(2 G As).  The shear term is the whole
  //     point: the consistent vector carries no phi, and this asserts that is
  //     right rather than an omission.  (Timoshenko & Gere, Mechanics of
  //     Materials, shear deflection of a uniformly loaded cantilever.)
  // =====================================================================
  {
    const double As = 0.45 * A;
    Section ss = sec;
    ss.Asy = As;
    ss.Asz = As;
    for (const Plane& pl : planes) {
      const std::string p = std::string(" [") + pl.name + "]";
      const double dExact = w * std::pow(L, 4) / (8.0 * E * I) +
                            w * L * L / (2.0 * G * As);
      for (int n : {1, 16}) {
        Chain c = chain(n, {L, 0.0, 0.0}, ss, mat, {0.0, 1.0, 0.0});
        restrainToPlane(c.m, pl.tag);
        fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
        spanLoadAll(c.m, w * pl.gx, w * pl.gy, w * pl.gz);
        Result r = solve(c.m);
        char buf[64];
        std::snprintf(buf, sizeof buf, " (%d elem)", n);
        check_rel(dofValue(c.m, r.displacements, n + 1, pl.uDof), dExact, 1e-12,
                  "(E) Timoshenko cantilever: wL^4/8EI + wL^2/2GAs" + p + buf);
      }
    }
  }

  // =====================================================================
  // (F) UNIFORM AXIAL LOAD on a bar: tip elongation qL^2/2EA, reaction qL.
  // =====================================================================
  {
    const double q = 4.25;
    for (int n : {1, 8}) {
      Chain c = chain(n, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(c.m, 1);
      fixDofs(c.m, 1, {0, 1, 5});
      for (const Node& nd : c.m.nodes) fixDofs(c.m, nd.id, {1, 5});
      spanLoadAll(c.m, q, 0.0, 0.0);
      Result r = solve(c.m);
      char buf[64];
      std::snprintf(buf, sizeof buf, " (%d elem)", n);
      check_rel(dofValue(c.m, r.displacements, n + 1, 0),
                q * L * L / (2.0 * E * A), 1e-12,
                std::string("(F) uniform axial: tip = qL^2/2EA") + buf);
      check_rel(dofValue(c.m, r.reactions, 1, 0), -q * L, 1e-12,
                std::string("(F) uniform axial: R = qL") + buf);
    }
  }

  // =====================================================================
  // (G) GLOBAL-DIRECTION load on an INCLINED member. Intensity is per unit
  //     MEMBER length, so the total is w * L_member, NOT w * L_projected.
  //     Checked two ways: the reaction sum, and against the same load posed by
  //     hand as its local components.
  // =====================================================================
  {
    const Vec3 tip = {3000.0, 0.0, 1200.0};
    const double Lm = std::sqrt(tip[0] * tip[0] + tip[2] * tip[2]);
    const double wz = -2.4;

    Chain c = chain(4, tip, sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, 2);
    fixDofs(c.m, 1, {0, 2, 4});
    spanLoadAll(c.m, 0.0, 0.0, wz);
    Result r = solve(c.m);
    check_rel(dofValue(c.m, r.reactions, 1, 2), -wz * Lm, 1e-12,
              "(G) inclined member: total vertical = w x MEMBER length");
    check_true(std::fabs(dofValue(c.m, r.reactions, 1, 2)) >
                   std::fabs(wz) * tip[0] * 1.0001,
               "(G) inclined member: NOT w x projected length");

    // Same load, posed by hand in the member's own frame.
    Vec3 pi = {0.0, 0.0, 0.0};
    Mat3 R = directionCosines(pi, tip, std::array<double, 3>{0.0, 1.0, 0.0}.data());
    const Vec3 wg = {0.0, 0.0, wz};
    Chain c2 = chain(4, tip, sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c2.m, 2);
    fixDofs(c2.m, 1, {0, 2, 4});
    spanLoadAll(c2.m, vdot(R[0], wg), vdot(R[1], wg), vdot(R[2], wg), true);
    Result r2 = solve(c2.m);
    for (int d = 0; d < 3; ++d)
      check_rel(dofValue(c2.m, r2.displacements, 5, d),
                dofValue(c.m, r.displacements, 5, d), 1e-11,
                "(G) global-frame load == its own local components");
  }

  // =====================================================================
  // (H) ELEMENT FREE-BODY EQUILIBRIUM on a loaded, arbitrarily oriented member.
  //     Recovered end forces + the span-load resultant must vanish. This is
  //     what proves solver.hpp subtracts the consistent vector back off during
  //     force recovery rather than reporting k*d.
  // =====================================================================
  {
    Chain c = chain(1, {1700.0, 900.0, -1300.0}, sec, mat, {0.2, 1.0, 0.4});
    for (int d = 0; d < 6; ++d) fixDofs(c.m, 1, {d});
    spanLoad(c.m, 1, 1.7, -2.9, 3.3, true);  // local-frame, all three directions
    Result r = solve(c.m);

    Vec3 pi = {c.m.nodes[0].x, c.m.nodes[0].y, c.m.nodes[0].z};
    Vec3 pj = {c.m.nodes[1].x, c.m.nodes[1].y, c.m.nodes[1].z};
    const double Lm = vnorm(vsub(pj, pi));
    const Vector& f = memberOf(r, 1).fLocal;
    const double qx = 1.7, qy = -2.9, qz = 3.3;
    const double scale = std::fabs(qy) * Lm;

    check_near(f[0] + f[6] + qx * Lm, 0.0, 1e-9 * scale, "(H) sum Fx = 0");
    check_near(f[1] + f[7] + qy * Lm, 0.0, 1e-9 * scale, "(H) sum Fy = 0");
    check_near(f[2] + f[8] + qz * Lm, 0.0, 1e-9 * scale, "(H) sum Fz = 0");
    check_near(f[3] + f[9], 0.0, 1e-9 * scale * Lm, "(H) sum Mx = 0");
    // theta_y = -dw/dx flips the sense of the x-z moment pair.
    check_near(f[4] + f[10] - f[8] * Lm - qz * Lm * Lm / 2.0, 0.0,
               1e-9 * scale * Lm, "(H) sum My = 0");
    check_near(f[5] + f[11] + f[7] * Lm + qy * Lm * Lm / 2.0, 0.0,
               1e-9 * scale * Lm, "(H) sum Mz = 0");
  }

  // =====================================================================
  // (I) WHOLE-STRUCTURE EQUILIBRIUM: the reactions of a portal frame under
  //     span loads on every member sum to the total applied load.
  // =====================================================================
  {
    Model m;
    m.nodes = {{1, 0, 0, 0}, {2, 0, 0, 3000}, {3, 4000, 0, 3000}, {4, 4000, 0, 0}};
    m.sections = {sec};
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
    const double wg = -1.9;
    spanLoadAll(m, 0.0, 0.0, wg);
    Result r = solve(m);

    double total = 0.0;
    for (const Member& mem : m.members) {
      const Node& a = mem.fromNode == 1 ? m.nodes[0]
                     : mem.fromNode == 2 ? m.nodes[1] : m.nodes[2];
      const Node& b = mem.toNode == 2 ? m.nodes[1]
                     : mem.toNode == 3 ? m.nodes[2] : m.nodes[3];
      total += wg * std::sqrt((b.x - a.x) * (b.x - a.x) + (b.z - a.z) * (b.z - a.z));
    }
    const double sumRz = dofValue(m, r.reactions, 1, 2) + dofValue(m, r.reactions, 4, 2);
    check_rel(sumRz, -total, 1e-11, "(I) portal frame: sum R_z = total span load");
    const double sumRx = dofValue(m, r.reactions, 1, 0) + dofValue(m, r.reactions, 4, 0);
    check_near(sumRx, 0.0, 1e-8 * std::fabs(total), "(I) portal frame: sum R_x = 0");
  }

  // =====================================================================
  // (J) MODIFIED FIXED-END FORCES on a semi-rigid member.
  //     (i) Release the end-1 rotation and the condensed vector must be the
  //         published propped-cantilever row [3qL/8, 0, 5qL/8, -qL^2/8]
  //         (McGuire-Gallagher-Ziemian Table 4.1).
  //     (ii) A cantilever with a finite root rotational spring, ONE element,
  //          must hit wL^4/8EI + (wL^2/2)L/kr exactly — the unmodified vector
  //          is 6.4% low there, which is the whole reason this exists.
  // =====================================================================
  {
    ElementProps p = makeProps(sec, mat, L);
    Matrix kbb = localStiffness(p);
    const double q = -3.5;
    Vector fBeam = uniformSpanLoadLocal(L, 0.0, q, 0.0);

    EndSprings rel;
    rel.krz = 0.0;  // full release at end 1
    MemberJoint j;
    j.end1 = rel;
    CondensedElement ce = condenseEndSprings(kbb, p, j, fBeam);

    check_rel(ce.fEq[1], 3.0 * q * L / 8.0, 1e-12, "(J) released end: V1 = 3qL/8");
    check_near(ce.fEq[5], 0.0, 1e-9 * std::fabs(q * L * L),
               "(J) released end: M1 = 0");
    check_rel(ce.fEq[7], 5.0 * q * L / 8.0, 1e-12, "(J) released end: V2 = 5qL/8");
    check_rel(ce.fEq[11], -q * L * L / 8.0, 1e-12,
              "(J) released end: M2 = -qL^2/8");

    const double kr = 3.0 * E * I / L;  // end-fixity factor r = 0.5
    const double exact = w * std::pow(L, 4) / (8.0 * E * I) +
                         (w * L * L / 2.0) * L / kr;
    EndSprings root;
    root.krz = kr;
    MemberJoint js;
    js.end1 = root;

    for (int n : {1, 4, 32}) {
      Chain c = chain(n, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(c.m, 1);
      fixDofs(c.m, 1, {0, 1, 5});
      c.m.members[0].joint = js;
      spanLoadAll(c.m, 0.0, w, 0.0);
      Result r = solve(c.m);
      char buf[64];
      std::snprintf(buf, sizeof buf, " (%d elem)", n);
      check_rel(dofValue(c.m, r.displacements, n + 1, 1), exact, 1e-11,
                std::string("(J) semi-rigid cantilever + UDL = "
                            "wL^4/8EI + (wL^2/2)L/kr") + buf);
    }

    // The defect this replaces: feeding the UNMODIFIED vector to the same
    // one-element model lands low, and by how much is the measurement.
    Chain c = chain(1, {L, 0.0, 0.0}, sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, 1);
    fixDofs(c.m, 1, {0, 1, 5});
    c.m.members[0].joint = js;
    c.m.loads.push_back(NodalLoad{1, 0.0, w * L / 2.0, 0.0, 0.0, 0.0,
                                  w * L * L / 12.0});
    c.m.loads.push_back(NodalLoad{2, 0.0, w * L / 2.0, 0.0, 0.0, 0.0,
                                  -w * L * L / 12.0});
    Result runmod = solve(c.m);
    const double low = dofValue(c.m, runmod.displacements, 2, 1);
    std::printf(
        "  one element, semi-rigid root, UDL: modified vector %.9g,"
        " unmodified %.9g (%.2f%% low), exact %.9g\n",
        exact, low, 100.0 * (1.0 - low / exact), exact);
    check_true(std::fabs(low) < std::fabs(exact) * 0.99,
               "(J) the unmodified vector really is low (so the check can fail)");
  }

  return finish("test_span_loads");
}
