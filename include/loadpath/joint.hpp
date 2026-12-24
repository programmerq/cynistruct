#ifndef LOADPATH_JOINT_HPP
#define LOADPATH_JOINT_HPP

// joint.hpp — per-member-end 6-DOF linear JOINT SPRINGS: the data model (rates
// per local DOF at each member end) and the worked weld-bond joint-class rate
// sourcing.
//
// The rate formulas and every correction applied to them are written out in
// docs/joint_springs.md; the section anchors below (§1-§4) refer to that
// document. The base beam formulation is docs/formulation.md. The element-side
// static condensation lives in joint_condensation.hpp; this header is pure data
// plus the weld-bond rate formulas.
//
// SCOPE: all six DOFs are sprung — axial ka, torsion krx, the two bending
// rotations kry/krz, and the two shear translations ksy/ksz. Each is rigid-limit
// EXACT (§1.3): "rigid" is the ABSENCE of a spring (std::nullopt), never 1e12.
// A finite spring may sit on a Timoshenko (shear-flexible) member.
//   §1.7 originally held ksy/ksz rigid and forbade a rotational spring on a
//   shear-flexible member, because the Monforton-Wu end-fixity form it used
//   could express neither. joint_condensation.hpp now condenses the duplicated
//   beam DOFs directly, which carries both (@design 2026-07-29). The reason it
//   had to change: a bonded aluminium spaceframe has short deep sections AND
//   compliant bonded flanges, so it needs both at once — and CSI verification
//   example 1-008, the one published case with finite joint stiffness, needs a
//   shear spring, a moment spring and shear deformation in the same model.
//
// Units (§3): translational rates ka/ksy/ksz in N/mm; rotational rates
// krx/kry/krz in N.mm/rad. Rotations in radians everywhere.
//
// @design 2026-07-21 — joint springs, per the adversarially-locked joint spec.

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

namespace loadpath {

// The six per-end springs, one per LOCAL DOF (§1.1). The sentinel for a
// RIGID spring is std::nullopt (no auxiliary DOF, no duplication — §1.3 byte-
// identical rule); a present value is a finite rate; a present value of exactly
// 0 is a FULL RELEASE of that DOF (a hinge — §3 sign contract).
//
// The six rates are diagonal in the ELEMENT LOCAL frame (§1.4). A joint whose
// compliance couples one local DOF to another — the dense 6x6 block a condensed
// detailed joint model produces — is written as `block` instead: a symmetric
// positive semi-definite stiffness over this end's six local DOFs, in the order
// [ux uy uz rx ry rz] and the units above (N/mm, N, N.mm/rad). A block springs
// all six DOFs, so it cannot sit beside the scalar rates, and none of its DOFs
// is rigid; joint_condensation.hpp refuses a block that is not symmetric and
// positive semi-definite.
struct EndSprings {
  std::optional<double> ka;   // axial            [N/mm]
  std::optional<double> ksy;  // shear-y          [N/mm]
  std::optional<double> ksz;  // shear-z          [N/mm]
  std::optional<double> krx;  // torsion          [N.mm/rad]
  std::optional<double> kry;  // bending about y  [N.mm/rad]
  std::optional<double> krz;  // bending about z  [N.mm/rad]
  std::optional<std::array<std::array<double, 6>, 6>> block;  // coupled, see above

  bool allRigid() const {
    return !ka && !ksy && !ksz && !krx && !kry && !krz && !block;
  }
};

// A member's joint: independent springs at end 1 (fromNode) and end 2 (toNode).
// The default (both ends allRigid) is the base 12x12 element, byte-identical.
struct MemberJoint {
  EndSprings end1;  // at the member's fromNode
  EndSprings end2;  // at the member's toNode

  bool allRigid() const { return end1.allRigid() && end2.allRigid(); }
};

// The named joint classes a model may request (§2). `Rigid` is the base element;
// `WeldBond` resolves to the worked weld-bonded-flange rates below.
enum class JointClass { Rigid, WeldBond };

inline const char* jointClassName(JointClass c) {
  switch (c) {
    case JointClass::Rigid:    return "rigid";
    case JointClass::WeldBond: return "weld_bond";
  }
  return "rigid";
}

// ---------------------------------------------------------------------------
// weld_bond joint class — one WORKED EXAMPLE of populating the six rates (§2).
//
// Weld-bonding is a standard sheet-metal joining process: a structural epoxy
// bondline IN PARALLEL WITH resistance spot welds across the same flange.
// Springs in parallel add (§2.3):  k_joint,DOF = k_adhesive,DOF + k_fastener,DOF.
//
// This class exists so the machinery has a non-trivial default to exercise, and
// so the parallel decomposition is visible. It is NOT calibrated against any
// physical joint. Every value is TAGGED [source-derived] or
// [COUPON-TEST-REQUIRED] (§2.4): a [COUPON-TEST-REQUIRED] rate is a sane default
// of the right order and DOF, and nothing more. A real flange needs a coupon
// test. Do not report any [COUPON-TEST-REQUIRED] value as a measured rate.
// ---------------------------------------------------------------------------
struct WeldBondParams {
  // §2.4 representative weld-bonded flange: 2 mm 5754-O aluminium sheet, a
  // structural-epoxy bondline, and resistance spot welds at 35 mm pitch.
  double E = 70000.0;   // adherend (Al) modulus            [MPa]  §2.4
  double t = 2.0;       // adherend sheet thickness         [mm]
  double Ga = 900.0;    // adhesive shear modulus           [MPa]  (high side)
  double Ea = 2500.0;   // adhesive peel/tensile modulus    [MPa]
  double ta = 0.25;     // bondline thickness               [mm]
  double b = 25.0;      // flange / bond width (transverse) [mm]
  double Lo = 25.0;     // bond overlap length (along load) [mm]
  double d = 5.5;       // spot-weld nugget diameter        [mm]  (d ~ 4*sqrt(t))
  double Ef = 70000.0;  // nugget modulus (parent Al)       [MPa]
  double Nweld = 1.0;   // welds per pitch cell             §2.4 (1 per 35 mm cell)
  // Huth fastener constants (§2.2 table) — RIVETED, metallic-metallic. A
  // fused nugget transfers shear by bearing like a driven rivet; but see the
  // [COUPON-TEST-REQUIRED] MODEL-FORM caveat below (§2.2 correction, item 4).
  double huth_a = 0.4;   // a = 2/5  (riveted)
  double huth_bH = 2.2;  // b_H = 2.2 (riveted)
  double huth_n = 1.0;   // shear planes n (1 = single shear)
};

namespace detail_joint {

// Adhesive in-plane-shear SECANT stiffness (§2.1a; §2.4 row "Adhesive shear,
// secant"). ω = sqrt(2 Ga/(ta E t)) is the Volkersen shear-lag parameter
// [source-derived]; the tanh form is an engineering SECANT that reproduces the
// uniform-shear bound (ωLo→0) and the saturation limit (ωLo→∞), NOT a derived
// Volkersen closed form [COUPON-TEST-REQUIRED] (§2.1 CORRECTION, item 2).
inline double adhesiveShearSecant(const WeldBondParams& p) {
  const double omega = std::sqrt(2.0 * p.Ga / (p.ta * p.E * p.t));  // 1/mm  §2.1
  return (p.Ga * p.b / p.ta) * (2.0 / omega) * std::tanh(omega * p.Lo / 2.0);
}

// Per-weld shear stiffness k_f = 1/C from the Huth fastener compliance C (spec
// §2.2, §2.4 row "Per-weld shear" ≈ 3.2e4 N/mm). [COUPON-TEST-REQUIRED] — and the
// uncertainty is MODEL-FORM, not just constant: Huth models a discrete pin
// bearing against a clearance hole, whereas a resistance spot weld is a fused
// nugget (no pin, no hole). The coupon must confirm whether the Huth form applies
// to a fused nugget at all (§2.2, the fused-nugget model-form caveat).
inline double huthPerWeldShear(const WeldBondParams& p) {
  const double t1 = p.t, t2 = p.t, E1 = p.E, E2 = p.E, n = p.huth_n;
  const double geom = std::pow((t1 + t2) / (2.0 * p.d), p.huth_a);  // (4/11)^0.4
  const double bracket = 1.0 / (t1 * E1) + 1.0 / (n * t2 * E2) +
                         1.0 / (2.0 * t1 * p.Ef) + 1.0 / (2.0 * n * t2 * p.Ef);
  const double C = geom * (p.huth_bH / n) * bracket;  // mm/N
  return 1.0 / C;                                     // N/mm
}

// Adhesive peel/rotational stiffness about a bond in-plane axis, rigid-flange
// bound: Winkler modulus (Ea/ta) x bond second moment I_bond about that axis
// (§2.1b, §2.4 row "Adhesive rotational (peel)" ≈ 3.3e8 N.mm/rad).
// [COUPON-TEST-REQUIRED] — at βLo≈11 the joint is edge-dominated (Goland-Reissner)
// so the L^3/12 rigid-flange bound OVERSTATES the true rate (§2.1b). `secondMoment` = b*Lo^3/12 for bending about the axis perpendicular to
// the load direction (governs krz); Lo*b^3/12 for the other bending axis (kry).
// For the square representative flange (b == Lo) the two coincide.
inline double adhesivePeelRot(const WeldBondParams& p, double secondMoment) {
  return (p.Ea / p.ta) * secondMoment;  // N.mm/rad
}

}  // namespace detail_joint

// Resolve the weld-bond default springs for ONE member end (§2.3-§2.4).
// The same rates are placed at BOTH ends by weldBondJoint() below — a bonded
// flange gives at each connected end.
inline EndSprings weldBondEndSprings(const WeldBondParams& p = WeldBondParams{}) {
  using namespace detail_joint;
  EndSprings s;

  // --- Axial ka (§2.3): adhesive shear secant + fastener shear, in parallel. ---
  //   [COUPON-TEST-REQUIRED] (secant + Huth model-form). Representative ~8.2e5 N/mm.
  s.ka = adhesiveShearSecant(p) + p.Nweld * huthPerWeldShear(p);

  // --- Shear-translation ksy/ksz: left RIGID for the weld-bond class. ---
  //   An adhesive shear rate of this magnitude sits ~600x the demo frame's own
  //   member 12EI/L^3 (i.e. effectively rigid), so leaving them nullopt is
  //   faithful rather than a shortcut. The solver accepts a finite ksy/ksz (joint_condensation.hpp);
  //   this joint class has no sourced rate for one, so it does not invent one.
  //   (s.ksy, s.ksz stay std::nullopt.)

  // --- Torsion krx (§2.3): distributed bond shear over the bond area, polar. ---
  //   The bond patch resists twist about the member axis as a distributed shear
  //   field: k = (Ga/ta) * J_bond, J_bond = b*Lo*(b^2+Lo^2)/12 (polar 2nd moment
  //   of the rectangular patch); the 1-weld cell adds Σ k_i x_i^2 = 0 (§2.2
  //   correction). §2.3 leaves torsion PARAMETERIZED — [COUPON-TEST-REQUIRED]
  //   (needs a coupon): the distributed-bond-shear + weld-polar split needs a coupon.
  const double Jbond = p.b * p.Lo * (p.b * p.b + p.Lo * p.Lo) / 12.0;  // mm^4
  s.krx = (p.Ga / p.ta) * Jbond;  // N.mm/rad  [COUPON-TEST-REQUIRED]

  // --- Bending rotations kry, krz (§2.3): adhesive peel dominates; at the
  //   1-weld representative cell the fastener rotational term is 0 (§2.2
  //   correction). [COUPON-TEST-REQUIRED] peel bound (βLo≈11 ⇒ overestimate).
  //   krz uses I_bond = b*Lo^3/12 (x-y plane, rotation about local z);
  //   kry uses I_bond = Lo*b^3/12 (x-z plane, rotation about local y).
  const double Ibond_z = p.b * p.Lo * p.Lo * p.Lo / 12.0;  // for krz
  const double Ibond_y = p.Lo * p.b * p.b * p.b / 12.0;    // for kry
  s.krz = adhesivePeelRot(p, Ibond_z);  // + 0 fastener (1-weld cell)
  s.kry = adhesivePeelRot(p, Ibond_y);  // + 0 fastener (1-weld cell)

  return s;
}

// The weld-bond joint: the §2.4 default rates at BOTH member ends.
inline MemberJoint weldBondJoint(const WeldBondParams& p = WeldBondParams{}) {
  MemberJoint j;
  j.end1 = weldBondEndSprings(p);
  j.end2 = weldBondEndSprings(p);
  return j;
}

// A fully-rigid joint (all six springs rigid at both ends). Equivalent to no
// joint at all — the base element (§1.3). Present mainly so a model / CLI can
// name "rigid" explicitly and a rigid-limit test can assert byte-identity.
inline MemberJoint rigidJoint() { return MemberJoint{}; }

// Resolve a named joint class to a MemberJoint. Rigid -> the base element.
inline MemberJoint jointFromClass(JointClass c) {
  switch (c) {
    case JointClass::WeldBond: return weldBondJoint();
    case JointClass::Rigid:    break;
  }
  return rigidJoint();
}

// Parse a joint-class token ("rigid" / "weld_bond"). Throws on an unknown token.
inline JointClass jointClassFromString(const std::string& s) {
  if (s == "rigid") return JointClass::Rigid;
  if (s == "weld_bond" || s == "weldbond") return JointClass::WeldBond;
  throw std::runtime_error("joint: unknown joint class '" + s +
                           "' (use 'rigid' or 'weld_bond')");
}

}  // namespace loadpath

#endif  // LOADPATH_JOINT_HPP
