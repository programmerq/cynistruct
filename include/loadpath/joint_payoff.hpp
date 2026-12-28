#ifndef LOADPATH_JOINT_PAYOFF_HPP
#define LOADPATH_JOINT_PAYOFF_HPP

// joint_payoff.hpp — the HEADLINE joint-model payoff quantification: for each of
// five load cases, solve the SAME model with `rigid` and with `weld_bond` joints
// and report the stiffness/peak metric for each, the delta, and the % softening
// (rigid -> weld_bond). Plus a joint-rate SENSITIVITY SWEEP that scales the
// weld_bond rates by a multiplier lambda and records global bending + torsion
// stiffness vs lambda — the honest bridge showing rigid is the lambda->infinity
// limit and that softer (coupon-realistic) rates grow the reduction toward the
// literature's 60-70% band.
//
// Decision logic lives here in a unit-tested header; main() is thin wiring
// (AGENTS.md host-main rule). @design 2026-07-20.
//
// What the numbers show and DO NOT show — read docs/joint_stiffness_payoff.md.
// DIRECTION + MECHANISM (rigid overstates stiffness; weld_bond softens) is real;
// the MAGNITUDE is not — it is only as good as the joint rates, and the shipped
// weld_bond rates are uncalibrated defaults (docs/joint_springs.md §2.5).

#include <cmath>
#include <optional>
#include <stdexcept>
#include <sstream>
#include <string>
#include <vector>

#include "loadpath/joint.hpp"
#include "loadpath/joint_library.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/scenario_cases.hpp"

namespace loadpath {

// The five default payoff load cases: two stiffness cases, an inertial g-field
// case, and two crash analogs. `--payoff --cases a,b,...` replaces them.
inline std::vector<LoadCase> payoffCases() {
  return {LoadCase::Bending, LoadCase::Torsion, LoadCase::Accel,
          LoadCase::Frontal, LoadCase::RoofCrush};
}

// A comma-separated case list ("bending,torsion,bump") as LoadCases, in the
// order given. Throws on an empty list, an unknown name or a repeated case.
inline std::vector<LoadCase> parsePayoffCases(const std::string& csv) {
  std::vector<LoadCase> out;
  std::size_t start = 0;
  while (start <= csv.size()) {
    std::size_t comma = csv.find(',', start);
    if (comma == std::string::npos) comma = csv.size();
    const std::string tok = csv.substr(start, comma - start);
    LoadCase c;
    if (!parseLoadCaseName(tok, c))
      throw std::runtime_error("payoff: unknown load case '" + tok + "'");
    for (LoadCase seen : out)
      if (seen == c) throw std::runtime_error("payoff: load case '" + tok + "' listed twice");
    out.push_back(c);
    start = comma + 1;
  }
  return out;
}

namespace detail_payoff {

inline bool isScenario(LoadCase c) {
  switch (c) {
    case LoadCase::Accel: case LoadCase::Brake: case LoadCase::Corner:
    case LoadCase::Bump: case LoadCase::Frontal: case LoadCase::RoofCrush:
      return true;
    default: return false;
  }
}

// The stiffness-case default load [N] (mirrors the CLI's defaultLoad).
inline double defaultLoad(LoadCase c) {
  switch (c) {
    case LoadCase::Bending: return 6000.0;
    case LoadCase::Torsion: return 3000.0;
    case LoadCase::Point:   return 4000.0;
    default:                return 1000.0;
  }
}

// Solve one case with the doc's joints as-is, routing to the right builder.
inline CaseResult solveCase(const ModelDoc& doc, LoadCase which) {
  if (isScenario(which)) return runScenario(doc, which, ScenarioParams{});
  return runCase(doc, which, defaultLoad(which));
}

// Overwrite every member's joint with `j` (nullopt = rigid) and its label.
inline void setAllJoints(ModelDoc& doc, const std::optional<MemberJoint>& j,
                         const std::string& label) {
  for (std::size_t i = 0; i < doc.model.members.size(); ++i) {
    doc.model.members[i].joint = j;
    if (i < doc.memberJointLabel.size()) doc.memberJointLabel[i] = label;
    else doc.memberJointLabel.push_back(label);
  }
}

// Scale every FINITE spring of a MemberJoint by lambda (rigid DOFs stay rigid).
// lambda -> infinity approaches rigid; lambda -> 0 approaches full release.
inline std::optional<double> scaleRate(const std::optional<double>& r, double lambda) {
  if (!r.has_value()) return std::nullopt;   // rigid stays rigid
  return *r * lambda;
}
inline MemberJoint scaleJoint(const MemberJoint& base, double lambda) {
  MemberJoint j = base;
  for (EndSprings* e : {&j.end1, &j.end2}) {
    e->ka = scaleRate(e->ka, lambda);   e->ksy = scaleRate(e->ksy, lambda);
    e->ksz = scaleRate(e->ksz, lambda); e->krx = scaleRate(e->krx, lambda);
    e->kry = scaleRate(e->kry, lambda); e->krz = scaleRate(e->krz, lambda);
    if (e->block.has_value())
      for (auto& row : *e->block)
        for (double& v : row) v *= lambda;
  }
  return j;
}

}  // namespace detail_payoff

// Resolve the weld_bond joint: from the library when supplied (data-driven), else
// joint.hpp's built-in weldBondEndSprings() (the fallback — they agree).
inline MemberJoint resolveWeldBond(const JointLibrary* lib) {
  if (lib && lib->has("weld_bond")) return lib->resolve("weld_bond");
  return weldBondJoint();
}

// One row of the payoff table.
struct PayoffRow {
  LoadCase kind;
  std::string caseName;      // "bending" ...
  std::string metric;        // e.g. "torsional stiffness" / "effective stiffness"
  std::string unit;          // "N/mm" / "N.m/deg"
  double rigid = 0.0;        // metric with rigid joints
  double weldBond = 0.0;     // metric with weld_bond joints
  double delta = 0.0;        // rigid - weldBond (absolute softening)
  double pctSoftening = 0.0; // 100*(rigid - weldBond)/rigid
};

struct PayoffReport {
  std::vector<PayoffRow> rows;
};

// Metric label per case (what the stiffness number MEANS, for the report).
inline std::string payoffMetric(LoadCase c) {
  switch (c) {
    case LoadCase::Bending:   return "bending stiffness";
    case LoadCase::Torsion:   return "torsional stiffness";
    case LoadCase::RoofCrush: return "roof-crush elastic stiffness";
    case LoadCase::Frontal:   return "frontal load-path stiffness";
    default:                  return "effective stiffness";
  }
}

// Run the rigid-vs-weld_bond payoff over `cases` (default: payoffCases()).
inline PayoffReport runPayoff(const ModelDoc& baseDoc, const JointLibrary* lib = nullptr,
                              const std::vector<LoadCase>& cases = payoffCases()) {
  using namespace detail_payoff;
  const MemberJoint wb = resolveWeldBond(lib);
  PayoffReport rep;
  for (LoadCase which : cases) {
    ModelDoc rd = baseDoc, wd = baseDoc;
    setAllJoints(rd, std::nullopt, "rigid");
    setAllJoints(wd, wb, "weld_bond");
    CaseResult crRigid = solveCase(rd, which);
    CaseResult crWeld = solveCase(wd, which);
    PayoffRow row;
    row.kind = which;
    row.caseName = loadCaseName(which);
    row.metric = payoffMetric(which);
    row.unit = crRigid.stiffnessUnit;
    row.rigid = crRigid.stiffness;
    row.weldBond = crWeld.stiffness;
    row.delta = row.rigid - row.weldBond;
    row.pctSoftening = (row.rigid != 0.0) ? 100.0 * row.delta / row.rigid : 0.0;
    rep.rows.push_back(row);
  }
  return rep;
}

// ---- sensitivity sweep ----------------------------------------------------

struct SweepPoint {
  double lambda;             // multiplier on the weld_bond rates
  double bendingStiffness;   // N/mm   (global bending)
  double torsionStiffness;   // N.m/deg (global torsion)
  // % softening vs the rigid asymptote, per metric (100*(rigid - k)/rigid).
  double bendingPctSoft;
  double torsionPctSoft;
};

struct SweepReport {
  std::vector<SweepPoint> points;
  double rigidBending = 0.0;   // lambda -> infinity asymptote (rigid joints)
  double rigidTorsion = 0.0;
  double nominalLambda = 1.0;  // lambda == 1 is the nominal (placeholder) rate
  std::string bendingUnit = "N/mm";
  std::string torsionUnit = "N.m/deg";
};

// Default log-spaced lambda grid: very soft (joint-dominated) -> nominal -> very
// stiff (approaching the rigid asymptote). 1e-3 .. 1e3, incl. lambda == 1.
inline std::vector<double> defaultSweepLambdas() {
  return {1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0,
          3.0, 1e1, 3e1, 1e2, 3e2, 1e3};
}

// Global bending + torsion stiffness vs a scalar multiplier lambda on the
// weld_bond rates. The rigid case is the lambda -> infinity asymptote.
inline SweepReport runSweep(const ModelDoc& baseDoc, const JointLibrary* lib = nullptr,
                            std::vector<double> lambdas = defaultSweepLambdas()) {
  using namespace detail_payoff;
  const MemberJoint wb = resolveWeldBond(lib);
  SweepReport rep;

  // Rigid asymptote (lambda -> infinity).
  {
    ModelDoc rd = baseDoc;
    setAllJoints(rd, std::nullopt, "rigid");
    rep.rigidBending = runCase(rd, LoadCase::Bending, defaultLoad(LoadCase::Bending)).stiffness;
    rep.rigidTorsion = runCase(rd, LoadCase::Torsion, defaultLoad(LoadCase::Torsion)).stiffness;
  }

  for (double lambda : lambdas) {
    ModelDoc d = baseDoc;
    setAllJoints(d, scaleJoint(wb, lambda), "weld_bond");
    SweepPoint pt;
    pt.lambda = lambda;
    pt.bendingStiffness = runCase(d, LoadCase::Bending, defaultLoad(LoadCase::Bending)).stiffness;
    pt.torsionStiffness = runCase(d, LoadCase::Torsion, defaultLoad(LoadCase::Torsion)).stiffness;
    pt.bendingPctSoft = (rep.rigidBending != 0.0)
                            ? 100.0 * (rep.rigidBending - pt.bendingStiffness) / rep.rigidBending
                            : 0.0;
    pt.torsionPctSoft = (rep.rigidTorsion != 0.0)
                            ? 100.0 * (rep.rigidTorsion - pt.torsionStiffness) / rep.rigidTorsion
                            : 0.0;
    rep.points.push_back(pt);
  }
  return rep;
}

// ---- serialization (machine-readable JSON) --------------------------------

namespace detail_payoff {
inline std::string jn(double v) {
  std::ostringstream o; o.precision(10); o << v; return o.str();
}
}  // namespace detail_payoff

// Compact, valid JSON for the payoff table.
inline std::string payoffJson(const PayoffReport& rep) {
  using detail_payoff::jn;
  std::ostringstream o;
  o << "{\"schema\":\"loadpath-joint-payoff/1\",";
  o << "\"note\":\"rigid vs weld_bond stiffness per load case; pct_softening = 100*(rigid-weld_bond)/rigid. "
       "DIRECTION+MECHANISM only; the magnitude is only as good as the joint rates, which are uncalibrated defaults - see docs/joint_springs.md\",";
  o << "\"cases\":[";
  for (std::size_t i = 0; i < rep.rows.size(); ++i) {
    const PayoffRow& r = rep.rows[i];
    if (i) o << ",";
    o << "{\"case\":\"" << r.caseName << "\",\"metric\":\"" << r.metric
      << "\",\"unit\":\"" << r.unit << "\",\"rigid\":" << jn(r.rigid)
      << ",\"weld_bond\":" << jn(r.weldBond) << ",\"delta\":" << jn(r.delta)
      << ",\"pct_softening\":" << jn(r.pctSoftening) << "}";
  }
  o << "]}";
  return o.str();
}

// Compact, valid JSON for the sensitivity sweep.
inline std::string sweepJson(const SweepReport& rep) {
  using detail_payoff::jn;
  std::ostringstream o;
  o << "{\"schema\":\"loadpath-joint-sensitivity/1\",";
  o << "\"note\":\"global bending + torsion stiffness vs a scalar multiplier lambda on the weld_bond rates. "
       "lambda->infinity is the rigid asymptote; lambda->0 is joint-dominated. As rates soften (lambda<1) the reduction grows "
       "toward the literature 60-70% band (Chang 1974) - the solver reproduces the MECHANISM; the percentage for any real joint awaits coupon rates\",";
  o << "\"nominal_lambda\":" << jn(rep.nominalLambda) << ",";
  o << "\"rigid_asymptote\":{\"bending\":" << jn(rep.rigidBending)
    << ",\"torsion\":" << jn(rep.rigidTorsion) << ",\"bending_unit\":\"" << rep.bendingUnit
    << "\",\"torsion_unit\":\"" << rep.torsionUnit << "\"},";
  o << "\"literature_band_pct\":[60,70],";
  o << "\"points\":[";
  for (std::size_t i = 0; i < rep.points.size(); ++i) {
    const SweepPoint& p = rep.points[i];
    if (i) o << ",";
    o << "{\"lambda\":" << jn(p.lambda) << ",\"bending\":" << jn(p.bendingStiffness)
      << ",\"torsion\":" << jn(p.torsionStiffness) << ",\"bending_pct_soft\":"
      << jn(p.bendingPctSoft) << ",\"torsion_pct_soft\":" << jn(p.torsionPctSoft) << "}";
  }
  o << "]}";
  return o.str();
}

// A readable fixed-width table of the payoff (for the CLI + the doc).
inline std::string payoffTable(const PayoffReport& rep) {
  std::ostringstream o;
  o << "case       metric                        unit       "
       "rigid          weld_bond      delta          %soft\n";
  for (const PayoffRow& r : rep.rows) {
    char line[256];
    std::snprintf(line, sizeof(line),
                  "%-10s %-29s %-10s %-14.6g %-14.6g %-14.6g %6.2f%%\n",
                  r.caseName.c_str(), r.metric.c_str(), r.unit.c_str(),
                  r.rigid, r.weldBond, r.delta, r.pctSoftening);
    o << line;
  }
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_JOINT_PAYOFF_HPP
