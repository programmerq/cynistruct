// test_partial_span_loads — partial-span and linearly varying (trapezoidal)
// span loads (model.hpp MemberLoad a / b / w2), checked against closed forms
// that are derived here WITHOUT any element shape function, so they are
// independent of span_load.hpp.
//
// The closed forms all come from one statically determinate fact. For a
// cantilever clamped at x = 0 carrying an intensity q(s) along its span, the
// free-end slope and deflection follow from the bending-moment and shear-force
// diagrams by the unit-load (Mohr) integrals:
//
//   theta_tip = (1/EI) INT q(s) s^2/2 ds
//   delta_tip = (1/EI) INT q(s) (L s^2/2 - s^3/6) ds  +  (1/GAs) INT q(s) s ds
//
// (the last term is the Timoshenko shear deflection, INT V/GAs dx, with
// INT_0^L V dx = INT q(s) s ds). For a linear q on [a, b] every one of those is
// a polynomial moment of q, evaluated exactly in closed form by loadMoment().
// Indeterminate cases (propped cantilever, clamped-clamped) are then the
// cantilever plus the redundant end force and moment, solved by compatibility:
// the force method, again with no shape function anywhere.
//
// What each case is for:
//   (A) the general path reproduces the uniform closed form, Timoshenko
//       included, so phi really does drop out for a symmetric load;
//   (B) the full-span triangular vector against the published fixed-end forces
//       (McGuire-Gallagher-Ziemian Table 4.1: 3qL/20, qL^2/30, 7qL/20, qL^2/20);
//   (C) cantilever, partial trapezoid, ONE element, EB and Timoshenko, both
//       planes: the tip entries of the vector;
//   (D) propped cantilever, ONE element: the root entries, through the reaction;
//   (E) clamped-clamped, load stretch crossing an interior node as two
//       MemberLoads: superposition and continuity;
//   (F) a partial uniform load on one element equals the member split at the
//       load's ends with uniform loads on the middle piece — the workaround this
//       feature replaces, now a cross-check;
//   (G) element free-body equilibrium on a skew member under a global-frame
//       partial trapezoid;
//   (H) a semi-rigid root spring, one element: the condensed vector;
//   (I) the YAML fields parse, round-trip (on a diagonal member too, where
//       the bounds are irrational), and reject a bad stretch;
//   (J) the shear-free Hermite vector on a Timoshenko member is measurably
//       wrong, so case D can fail.
//
// DEMONSTRATED FAILING (2026-10-13). Each mutation below was made to
// span_load.hpp, rebuilt, and watched go red:
//   * phi dropped from the transverse shape functions (Hermite set always):
//     27 failures, every one a Timoshenko row of C, D, E, F or H; A, B and
//     every Euler-Bernoulli row still pass, as they should.
//   * sign of the f[4] / f[10] rotation entries flipped: 39 failures, every
//     X-Z row of A to F plus G's sum My; every X-Y row passes.
//   * Gauss reduced to two points (exact only to cubic): B, C, D, E fail in
//     both planes and both element kinds.
//   * the intensity evaluated at x/L instead of from a: C and D fail in every
//     row.
//   * (2026-10-15) span bounds serialised at ten figures with `b` always
//     written: both diagonal-member round-trip rows of I fail, the end-bound
//     one by refusing to solve.
// @design 2026-10-13 — partial-span and trapezoidal loads (docs/TODO.md §2).

#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "loadpath/joint_condensation.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/span_load.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

namespace {

struct Chain {
  Model m;
  int n;
};

// A straight chain from (0,0,0) to `tip` with interior nodes at the given
// parameter values t in (0,1) (strictly increasing), one section/material.
Chain chainAt(const std::vector<double>& ts, const Vec3& tip, const Section& sec,
              const Material& mat, const std::array<double, 3>& refVec) {
  Chain c;
  std::vector<double> t = {0.0};
  for (double v : ts) t.push_back(v);
  t.push_back(1.0);
  c.n = static_cast<int>(t.size()) - 1;
  for (std::size_t i = 0; i < t.size(); ++i)
    c.m.nodes.push_back(Node{static_cast<int>(i) + 1, tip[0] * t[i],
                             tip[1] * t[i], tip[2] * t[i]});
  c.m.sections = {sec};
  c.m.materials = {mat};
  for (int i = 0; i < c.n; ++i) {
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

Chain chainN(int n, const Vec3& tip, const Section& sec, const Material& mat,
             const std::array<double, 3>& refVec) {
  std::vector<double> ts;
  for (int i = 1; i < n; ++i) ts.push_back(static_cast<double>(i) / n);
  return chainAt(ts, tip, sec, mat, refVec);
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

// A linear load from `w1` at x = a to `w2` at x = b along member `id`, all in
// the global direction `dir` (unit), per unit member length.
void trapLoad(Model& m, MemberId id, double a, double b, double w1, double w2,
              const Vec3& dir, bool localFrame = false) {
  MemberLoad ml;
  ml.member = id;
  ml.wx = w1 * dir[0];
  ml.wy = w1 * dir[1];
  ml.wz = w1 * dir[2];
  ml.localFrame = localFrame;
  ml.a = a;
  ml.b = b;
  ml.w2 = std::array<double, 3>{w2 * dir[0], w2 * dir[1], w2 * dir[2]};
  m.memberLoads.push_back(ml);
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

// ---------------------------------------------------------------------------
// The closed forms. Everything below is in the "v sense": deflection v and
// slope theta = +dv/dx, load q in +v. The x-z plane maps onto it with
// theta_y = -theta and M_y = -M (the By flip), applied at the call site.
// ---------------------------------------------------------------------------
struct Load {
  double a, b, q1, q2;
};

// INT_a^b q(s) s^n ds, exact, for q linear from q1 at a to q2 at b.
double loadMoment(const Load& ld, int n) {
  const double beta = (ld.q2 - ld.q1) / (ld.b - ld.a);
  const double alpha = ld.q1 - beta * ld.a;
  const double k1 = n + 1.0, k2 = n + 2.0;
  return alpha * (std::pow(ld.b, k1) - std::pow(ld.a, k1)) / k1 +
         beta * (std::pow(ld.b, k2) - std::pow(ld.a, k2)) / k2;
}

struct Beam {
  double L, EI, GAs;  // GAs <= 0 means no shear deformation
  double shearFlex() const { return GAs > 0.0 ? 1.0 / GAs : 0.0; }
};

// Cantilever clamped at 0: free-end deflection and slope under the load.
void cantileverTip(const Beam& bm, const Load& ld, double& delta, double& theta) {
  const double M1 = loadMoment(ld, 1), M2 = loadMoment(ld, 2),
               M3 = loadMoment(ld, 3);
  theta = M2 / (2.0 * bm.EI);
  delta = (bm.L * M2 / 2.0 - M3 / 6.0) / bm.EI + M1 * bm.shearFlex();
}

// Propped cantilever: clamped at 0, roller (v = 0) at L. Returns the roller
// reaction R, the root force and moment reactions, and the slope at the roller.
struct Propped {
  double R, rootF, rootM, thetaTip;
};
Propped proppedCantilever(const Beam& bm, const Load& ld) {
  double dq, tq;
  cantileverTip(bm, ld, dq, tq);
  const double L = bm.L;
  const double fPP = L * L * L / (3.0 * bm.EI) + L * bm.shearFlex();
  Propped p;
  p.R = -dq / fPP;
  p.rootF = -(loadMoment(ld, 0) + p.R);
  p.rootM = -(loadMoment(ld, 1) + p.R * L);
  p.thetaTip = tq + p.R * L * L / (2.0 * bm.EI);
  return p;
}

// Clamped at both ends. Returns the far-end force and moment reactions and the
// root force and moment reactions.
struct Clamped {
  double tipF, tipM, rootF, rootM;
};
Clamped clampedClamped(const Beam& bm, const Load& ld) {
  double dq, tq;
  cantileverTip(bm, ld, dq, tq);
  const double L = bm.L;
  const double a11 = L * L * L / (3.0 * bm.EI) + L * bm.shearFlex();
  const double a12 = L * L / (2.0 * bm.EI);
  const double a22 = L / bm.EI;
  const double det = a11 * a22 - a12 * a12;
  Clamped c;
  c.tipF = (-dq * a22 + tq * a12) / det;
  c.tipM = (-tq * a11 + dq * a12) / det;
  c.rootF = -(loadMoment(ld, 0) + c.tipF);
  c.rootM = -(loadMoment(ld, 1) + c.tipF * L + c.tipM);
  return c;
}

}  // namespace

int main() {
  const double E = 70000.0, nu = 0.33;
  const double G = E / (2.0 * (1.0 + nu));
  const double A = 1200.0, I = 4.0e6, J = 2.0e6;

  Section eb;
  eb.id = 1;
  eb.A = A;
  eb.Iy = I;
  eb.Iz = I;
  eb.J = J;
  Section ts = eb;  // Timoshenko: deep enough on a short span that phi matters
  ts.Asy = 0.45 * A;
  ts.Asz = 0.45 * A;
  Material mat;
  mat.id = 1;
  mat.E = E;
  mat.nu = nu;

  struct Plane {
    int tag, uDof, rDof;
    Vec3 dir;
    double sgn;  // theta and M in this plane = sgn * (v-sense value)
    const char* name;
  };
  const Plane planes[2] = {{1, 1, 5, {0.0, 1.0, 0.0}, 1.0, "X-Y"},
                           {2, 2, 4, {0.0, 0.0, 1.0}, -1.0, "X-Z"}};
  struct Kind {
    const Section* sec;
    double L;
    const char* name;
  };
  const Kind kinds[2] = {{&eb, 2400.0, "EB"}, {&ts, 600.0, "Timoshenko"}};

  // =====================================================================
  // (A) General path, full span, uniform: equals the closed form, phi included.
  // =====================================================================
  {
    const double L = 600.0;
    ElementProps p = makeProps(ts, mat, L);
    const Vector fu = uniformSpanLoadLocal(L, 1.3, -2.1, 0.7);
    const Vector fg = linearSpanLoadLocal(p, 0.0, L, {1.3, -2.1, 0.7},
                                          {1.3, -2.1, 0.7});
    for (std::size_t d = 0; d < 12; ++d)
      check_near(fg[d], fu[d], 1e-13 * 2.1 * L * L,
                 "(A) Timoshenko general path == uniform closed form, entry " +
                     std::to_string(d));
    check_true(shearPhiY(p) > 0.3, "(A) the Timoshenko section really has phi > 0.3");
  }

  // =====================================================================
  // (B) Full-span triangular (0 at node i, q at node j), Euler-Bernoulli.
  //     McGuire-Gallagher-Ziemian Table 4.1: V_i = 3qL/20, M_i = qL^2/30,
  //     V_j = 7qL/20, M_j = -qL^2/20 (x-y sense; x-z moments flip).
  // =====================================================================
  {
    const double L = 1750.0, q = 2.75;
    ElementProps p = makeProps(eb, mat, L);
    const Vector f = linearSpanLoadLocal(p, 0.0, L, {q, q, q}, {0.0, 0.0, 0.0});
    // That was q at i falling to 0 at j; the table row is the mirror image.
    const Vector g = linearSpanLoadLocal(p, 0.0, L, {0.0, 0.0, 0.0}, {q, q, q});
    check_rel(g[1], 3.0 * q * L / 20.0, 1e-14, "(B) x-y V_i = 3qL/20");
    check_rel(g[5], q * L * L / 30.0, 1e-14, "(B) x-y M_i = qL^2/30");
    check_rel(g[7], 7.0 * q * L / 20.0, 1e-14, "(B) x-y V_j = 7qL/20");
    check_rel(g[11], -q * L * L / 20.0, 1e-14, "(B) x-y M_j = -qL^2/20");
    check_rel(g[2], 3.0 * q * L / 20.0, 1e-14, "(B) x-z V_i = 3qL/20");
    check_rel(g[4], -q * L * L / 30.0, 1e-14, "(B) x-z M_i = -qL^2/30");
    check_rel(g[8], 7.0 * q * L / 20.0, 1e-14, "(B) x-z V_j = 7qL/20");
    check_rel(g[10], q * L * L / 20.0, 1e-14, "(B) x-z M_j = +qL^2/20");
    check_rel(g[0], q * L / 6.0, 1e-14, "(B) axial, end i = qL/6");
    check_rel(g[6], q * L / 3.0, 1e-14, "(B) axial, end j = qL/3");
    check_rel(f[1], 7.0 * q * L / 20.0, 1e-14, "(B) mirror: V_i = 7qL/20");
    check_rel(f[11], -q * L * L / 30.0, 1e-14, "(B) mirror: M_j = -qL^2/30");
  }

  // The load used in C-E: a trapezoid over an interior stretch, rising.
  auto stretch = [](double L) { return Load{0.15 * L, 0.8 * L, -1.4, -3.9}; };

  // =====================================================================
  // (C) Cantilever, ONE element, partial trapezoid: tip deflection and slope.
  // =====================================================================
  for (const Kind& k : kinds) {
    const double L = k.L;
    const Load ld = stretch(L);
    Beam bm{L, E * I, k.sec->Asy.has_value() ? G * *k.sec->Asy : 0.0};
    double dEx, tEx;
    cantileverTip(bm, ld, dEx, tEx);
    for (const Plane& pl : planes) {
      for (int n : {1, 5}) {
        // With n > 1 the load sits on the first element only when it fits; pose
        // it on one element by making the chain's first element the whole span
        // for n = 1, and by splitting the load across elements for n = 5.
        Chain c = chainN(n, {L, 0.0, 0.0}, *k.sec, mat, {0.0, 1.0, 0.0});
        restrainToPlane(c.m, pl.tag);
        fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
        const double Le = L / n;
        for (int e = 0; e < n; ++e) {
          const double x0 = e * Le, x1 = (e + 1) * Le;
          const double lo = std::max(x0, ld.a), hi = std::min(x1, ld.b);
          if (hi <= lo) continue;
          auto q = [&](double x) {
            return ld.q1 + (ld.q2 - ld.q1) * (x - ld.a) / (ld.b - ld.a);
          };
          trapLoad(c.m, e + 1, lo - x0, hi - x0, q(lo), q(hi), pl.dir);
        }
        Result r = solve(c.m);
        char buf[96];
        std::snprintf(buf, sizeof buf, " [%s %s, %d elem]", k.name, pl.name, n);
        check_rel(dofValue(c.m, r.displacements, n + 1, pl.uDof), dEx, 1e-11,
                  std::string("(C) cantilever tip deflection") + buf);
        check_rel(dofValue(c.m, r.displacements, n + 1, pl.rDof), pl.sgn * tEx,
                  1e-11, std::string("(C) cantilever tip slope") + buf);
        check_rel(dofValue(c.m, r.reactions, 1, pl.rDof),
                  -pl.sgn * loadMoment(ld, 1), 1e-11,
                  std::string("(C) cantilever root moment = -INT q s ds") + buf);
      }
    }
  }

  // =====================================================================
  // (D) Propped cantilever, ONE element: roller reaction, root reactions,
  //     slope at the roller. The root entries of the vector reach the answer
  //     only through the reactions, so this is the case that checks them.
  // =====================================================================
  for (const Kind& k : kinds) {
    const double L = k.L;
    const Load ld = stretch(L);
    Beam bm{L, E * I, k.sec->Asy.has_value() ? G * *k.sec->Asy : 0.0};
    const Propped ex = proppedCantilever(bm, ld);
    for (const Plane& pl : planes) {
      Chain c = chainN(1, {L, 0.0, 0.0}, *k.sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(c.m, pl.tag);
      fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(c.m, 2, {pl.uDof});
      trapLoad(c.m, 1, ld.a, ld.b, ld.q1, ld.q2, pl.dir);
      Result r = solve(c.m);
      const std::string p = std::string(" [") + k.name + " " + pl.name + "]";
      check_rel(dofValue(c.m, r.reactions, 2, pl.uDof), ex.R, 1e-11,
                "(D) propped: roller reaction" + p);
      check_rel(dofValue(c.m, r.reactions, 1, pl.uDof), ex.rootF, 1e-11,
                "(D) propped: root force" + p);
      check_rel(dofValue(c.m, r.reactions, 1, pl.rDof), pl.sgn * ex.rootM, 1e-11,
                "(D) propped: root moment" + p);
      check_rel(dofValue(c.m, r.displacements, 2, pl.rDof), pl.sgn * ex.thetaTip,
                1e-11, "(D) propped: slope at the roller" + p);
    }
  }

  // =====================================================================
  // (E) Clamped-clamped, two elements of unequal length, load stretch crossing
  //     the interior node: posed as two MemberLoads that meet there.
  // =====================================================================
  for (const Kind& k : kinds) {
    const double L = k.L;
    const Load ld = stretch(L);
    Beam bm{L, E * I, k.sec->Asy.has_value() ? G * *k.sec->Asy : 0.0};
    const Clamped ex = clampedClamped(bm, ld);
    const double t = 0.37;  // interior node, inside [a, b]
    const double xn = t * L;
    const double qn = ld.q1 + (ld.q2 - ld.q1) * (xn - ld.a) / (ld.b - ld.a);
    for (const Plane& pl : planes) {
      Chain c = chainAt({t}, {L, 0.0, 0.0}, *k.sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(c.m, pl.tag);
      fixDofs(c.m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(c.m, 3, {0, pl.uDof, pl.rDof});
      trapLoad(c.m, 1, ld.a, xn, ld.q1, qn, pl.dir);
      trapLoad(c.m, 2, 0.0, ld.b - xn, qn, ld.q2, pl.dir);
      Result r = solve(c.m);
      const std::string p = std::string(" [") + k.name + " " + pl.name + "]";
      check_rel(dofValue(c.m, r.reactions, 3, pl.uDof), ex.tipF, 1e-11,
                "(E) clamped-clamped: far-end force" + p);
      check_rel(dofValue(c.m, r.reactions, 3, pl.rDof), pl.sgn * ex.tipM, 1e-11,
                "(E) clamped-clamped: far-end moment" + p);
      check_rel(dofValue(c.m, r.reactions, 1, pl.uDof), ex.rootF, 1e-11,
                "(E) clamped-clamped: root force" + p);
      check_rel(dofValue(c.m, r.reactions, 1, pl.rDof), pl.sgn * ex.rootM, 1e-11,
                "(E) clamped-clamped: root moment" + p);
    }
  }

  // =====================================================================
  // (F) Partial uniform load on ONE element == the member split at the load's
  //     ends, uniform load on the middle piece (the old workaround).
  // =====================================================================
  for (const Kind& k : kinds) {
    const double L = k.L, a = 0.22 * L, b = 0.71 * L, w = -2.6;
    for (const Plane& pl : planes) {
      Chain one = chainN(1, {L, 0.0, 0.0}, *k.sec, mat, {0.0, 1.0, 0.0});
      restrainToPlane(one.m, pl.tag);
      fixDofs(one.m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(one.m, 2, {pl.uDof});
      MemberLoad ml;
      ml.member = 1;
      ml.wx = w * pl.dir[0];
      ml.wy = w * pl.dir[1];
      ml.wz = w * pl.dir[2];
      ml.a = a;
      ml.b = b;
      one.m.memberLoads.push_back(ml);
      Result r1 = solve(one.m);

      Chain split = chainAt({a / L, b / L}, {L, 0.0, 0.0}, *k.sec, mat,
                            {0.0, 1.0, 0.0});
      restrainToPlane(split.m, pl.tag);
      fixDofs(split.m, 1, {0, pl.uDof, pl.rDof});
      fixDofs(split.m, 4, {pl.uDof});
      split.m.memberLoads.push_back(
          MemberLoad{2, w * pl.dir[0], w * pl.dir[1], w * pl.dir[2], false});
      Result r3 = solve(split.m);

      const std::string p = std::string(" [") + k.name + " " + pl.name + "]";
      check_rel(dofValue(one.m, r1.displacements, 2, pl.rDof),
                dofValue(split.m, r3.displacements, 4, pl.rDof), 1e-11,
                "(F) partial load == split member: slope at the roller" + p);
      check_rel(dofValue(one.m, r1.reactions, 1, pl.rDof),
                dofValue(split.m, r3.reactions, 1, pl.rDof), 1e-11,
                "(F) partial load == split member: root moment" + p);
      check_rel(dofValue(one.m, r1.reactions, 2, pl.uDof),
                dofValue(split.m, r3.reactions, 4, pl.uDof), 1e-11,
                "(F) partial load == split member: roller reaction" + p);
    }
  }

  // =====================================================================
  // (G) Element free-body equilibrium: skew member, GLOBAL-frame partial
  //     trapezoid in all three directions. Recovered end forces + the load
  //     resultant vanish, force and moment about node i.
  // =====================================================================
  {
    const Vec3 tip = {1700.0, 900.0, -1300.0};
    Chain c = chainN(1, tip, ts, mat, {0.2, 1.0, 0.4});
    for (int d = 0; d < 6; ++d) fixDofs(c.m, 1, {d});
    MemberLoad ml;
    ml.member = 1;
    ml.wx = 0.9;
    ml.wy = -1.7;
    ml.wz = 2.3;
    ml.a = 310.0;
    ml.b = 1850.0;
    ml.w2 = std::array<double, 3>{-0.4, 2.2, 1.1};
    c.m.memberLoads.push_back(ml);
    Result r = solve(c.m);

    const Vec3 pi = {0.0, 0.0, 0.0};
    const Mat3 R = directionCosines(pi, tip, std::array<double, 3>{0.2, 1.0, 0.4}.data());
    const double Lm = vnorm(tip);
    const Vec3 q1g = {ml.wx, ml.wy, ml.wz}, q2g = *ml.w2;
    double q1[3], q2[3];
    for (int i = 0; i < 3; ++i) {
      q1[i] = vdot(R[i], q1g);
      q2[i] = vdot(R[i], q2g);
    }
    // Resultant and first moment of a linear load on [a, b], per component.
    const double a = ml.a, b = *ml.b, len = b - a;
    double F[3], Fx[3];  // INT q ds and INT q s ds
    for (int i = 0; i < 3; ++i) {
      const Load ldi{a, b, q1[i], q2[i]};
      F[i] = loadMoment(ldi, 0);
      Fx[i] = loadMoment(ldi, 1);
    }
    const Vector& f = memberOf(r, 1).fLocal;
    const double scale = 2.3 * len;
    check_near(f[0] + f[6] + F[0], 0.0, 1e-9 * scale, "(G) sum Fx = 0");
    check_near(f[1] + f[7] + F[1], 0.0, 1e-9 * scale, "(G) sum Fy = 0");
    check_near(f[2] + f[8] + F[2], 0.0, 1e-9 * scale, "(G) sum Fz = 0");
    check_near(f[3] + f[9], 0.0, 1e-9 * scale * Lm, "(G) sum Mx = 0");
    check_near(f[4] + f[10] - f[8] * Lm - Fx[2], 0.0, 1e-9 * scale * Lm,
               "(G) sum My = 0");
    check_near(f[5] + f[11] + f[7] * Lm + Fx[1], 0.0, 1e-9 * scale * Lm,
               "(G) sum Mz = 0");
  }

  // =====================================================================
  // (H) Semi-rigid root, ONE element, partial trapezoid: the condensed vector.
  //     Tip deflection = rigid-root cantilever + (root moment / kr) * L.
  // =====================================================================
  for (const Kind& k : kinds) {
    const double L = k.L;
    const Load ld = stretch(L);
    Beam bm{L, E * I, k.sec->Asy.has_value() ? G * *k.sec->Asy : 0.0};
    double dEx, tEx;
    cantileverTip(bm, ld, dEx, tEx);
    const double kr = 3.0 * E * I / L;
    const double exact = dEx + loadMoment(ld, 1) / kr * L;
    Chain c = chainN(1, {L, 0.0, 0.0}, *k.sec, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, 1);
    fixDofs(c.m, 1, {0, 1, 5});
    EndSprings root;
    root.krz = kr;
    MemberJoint js;
    js.end1 = root;
    c.m.members[0].joint = js;
    trapLoad(c.m, 1, ld.a, ld.b, ld.q1, ld.q2, {0.0, 1.0, 0.0});
    Result r = solve(c.m);
    check_rel(dofValue(c.m, r.displacements, 2, 1), exact, 1e-11,
              std::string("(H) semi-rigid root + partial trapezoid [") + k.name + "]");
  }

  // =====================================================================
  // (I) YAML: the a / b / w2 fields parse into the same load, survive a
  //     serialize -> parse round trip, and a bad stretch is refused.
  // =====================================================================
  {
    const std::string deck =
        "units: {length: mm, force: N}\n"
        "materials: [ {id: al, E_MPa: 70000, poisson: 0.33} ]\n"
        "sections: [ {id: s, A_mm2: 1200, Iy_mm4: 4.0e6, Iz_mm4: 4.0e6, J_mm4: 2.0e6} ]\n"
        "nodes: [ {id: n1, x: 0, y: 0, z: 0}, {id: n2, x: 2400, y: 0, z: 0} ]\n"
        "members: [ {id: m1, from: n1, to: n2, section: s, material: al} ]\n"
        "supports: [ {node: n1, fix: [true,true,true,true,true,true]}, {node: n2, fix: [false,true,true,true,true,true]} ]\n"
        "member_loads:\n"
        "  - {member: m1, wx: 0, wy: 0, wz: -1.4, a: 360, b: 1920, wz2: -3.9}\n";
    ModelDoc doc = parseModel(deck);
    check_true(doc.model.memberLoads.size() == 1, "(I) one member load parsed");
    const MemberLoad& ml = doc.model.memberLoads[0];
    check_near(ml.a, 360.0, 0.0, "(I) a parsed");
    check_true(ml.b.has_value() && *ml.b == 1920.0, "(I) b parsed");
    check_true(ml.w2.has_value() && (*ml.w2)[2] == -3.9 && (*ml.w2)[0] == 0.0,
               "(I) w2 parsed, unset components default to 0");
    Result r1 = solve(doc.model);
    ModelDoc back = parseModel(serializeModel(doc));
    Result r2 = solve(back.model);
    check_rel(r2.reactions[2], r1.reactions[2], 1e-12,
              "(I) serialize -> parse round trip keeps the load");
    check_true(std::fabs(r1.reactions[2]) > 0.0, "(I) the parsed load reaches the solve");

    bool threw = false;
    try {
      ModelDoc bad = parseModel(deck.substr(0, deck.find("  - {member")) +
                                "  - {member: m1, wz: -1.0, a: 2000, b: 1000}\n");
      solve(bad.model);
    } catch (const std::exception&) {
      threw = true;
    }
    check_true(threw, "(I) a >= b is refused");
    threw = false;
    try {
      ModelDoc bad = parseModel(deck.substr(0, deck.find("  - {member")) +
                                "  - {member: m1, wz: -1.0, a: 0, b: 2500}\n");
      solve(bad.model);
    } catch (const std::exception&) {
      threw = true;
    }
    check_true(threw, "(I) b past the member end is refused");

    // A diagonal member: L = 1000*sqrt(3), so a bound at the member end and an
    // interior one are both irrational and must survive the text round trip.
    const std::string diag =
        "units: {length: mm, force: N}\n"
        "materials: [ {id: al, E_MPa: 70000, poisson: 0.33} ]\n"
        "sections: [ {id: s, A_mm2: 1200, Iy_mm4: 4.0e6, Iz_mm4: 3.0e6, J_mm4: 2.0e6} ]\n"
        "nodes: [ {id: n1, x: 0, y: 0, z: 0}, {id: n2, x: 1000, y: 1000, z: 1000} ]\n"
        "members: [ {id: m1, from: n1, to: n2, section: s, material: al} ]\n"
        "supports: [ {node: n1, fix: [true,true,true,true,true,true]}, {node: n2, fix: [true,true,true,false,false,false]} ]\n"
        "member_loads:\n"
        "  - {member: m1, wx: 0, wy: 0, wz: -1.0}\n";
    const double Ld = 1000.0 * std::sqrt(3.0);
    for (int k = 0; k < 2; ++k) {
      ModelDoc dd = parseModel(diag);
      MemberLoad& dl = dd.model.memberLoads[0];
      dl.a = Ld / 7.0;
      dl.b = k == 0 ? Ld : 0.7 * Ld;
      dl.w2 = std::array<double, 3>{0.0, 0.0, -2.5};
      const std::string tag = k == 0 ? " (b at the member end)" : " (interior b)";
      Result d1 = solve(dd.model);
      Result d2;
      bool ok = true;
      try {
        d2 = solve(parseModel(serializeModel(dd)).model);
      } catch (const std::exception&) {
        ok = false;
      }
      check_true(ok, "(I) diagonal member round trip still solves" + tag);
      if (ok)
        for (int c : {0, 1, 2, 3, 4, 5})
          check_near(d2.reactions[static_cast<std::size_t>(c)],
                     d1.reactions[static_cast<std::size_t>(c)],
                     1e-12 * Ld * Ld,
                     "(I) diagonal member round trip keeps the reactions" + tag);
    }
  }

  // =====================================================================
  // (J) The Hermite (phi = 0) vector on a Timoshenko member is wrong for an
  //     unsymmetric load, by a measurable amount. This is what (D) would see
  //     if span_load.hpp ignored the shear parameter.
  // =====================================================================
  {
    const double L = 600.0;
    const Load ld = stretch(L);
    Beam bm{L, E * I, G * *ts.Asy};
    const Propped ex = proppedCantilever(bm, ld);
    ElementProps pEB = makeProps(eb, mat, L);
    const Vector fH = linearSpanLoadLocal(pEB, ld.a, ld.b, {0.0, ld.q1, 0.0},
                                          {0.0, ld.q2, 0.0});
    Chain c = chainN(1, {L, 0.0, 0.0}, ts, mat, {0.0, 1.0, 0.0});
    restrainToPlane(c.m, 1);
    fixDofs(c.m, 1, {0, 1, 5});
    fixDofs(c.m, 2, {1});
    c.m.loads.push_back(NodalLoad{1, 0.0, fH[1], 0.0, 0.0, 0.0, fH[5]});
    c.m.loads.push_back(NodalLoad{2, 0.0, fH[7], 0.0, 0.0, 0.0, fH[11]});
    Result r = solve(c.m);
    const double got = dofValue(c.m, r.reactions, 2, 1);
    std::printf("  propped Timoshenko, partial trapezoid: exact roller reaction %.9g,"
                " Hermite vector gives %.9g (%.3f%% off)\n",
                ex.R, got, 100.0 * std::fabs(got / ex.R - 1.0));
    check_true(std::fabs(got / ex.R - 1.0) > 1e-3,
               "(J) the shear-free vector really is wrong here (so D can fail)");
  }

  return finish("test_partial_span_loads");
}
