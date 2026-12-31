#ifndef LOADPATH_REPORT_HPP
#define LOADPATH_REPORT_HPP

// report.hpp — human-readable and machine-readable reporting of a solved model.
//
// @design 2026-07-20 — two writers over the same solved data:
//   textReport()  — a plain-text dump: node displacements, support reactions,
//                   and the LOAD-PATH payload (per-member end axial / shear /
//                   torsion / bending, peak |axial|, and a utilization estimate
//                   vs the alloy yield from the axial stress N/A).
//   jsonReport()  — the same content as COMPACT single-line JSON (valid JSON;
//                   also re-readable by yaml_lite's flow parser, which the
//                   round-trip test exercises).
//
// Two utilizations, and they are not the same thing. `utilization` is axial
// stress alone, N/A over yield, and is always there. `stress` is the peak of
// axial, bending and torsion together over yield (member_stress.hpp), and needs
// the section's shape; a member without one reports null, not a guess. Both
// screen for yielding only. Neither checks buckling, welds or holes.

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "loadpath/assembly.hpp"
#include "loadpath/layer_failure.hpp"
#include "loadpath/laminate.hpp"
#include "loadpath/member_stress.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/solver.hpp"
#include "loadpath/panel_buckling.hpp"

namespace loadpath {

// Per-member load-path summary extracted from the recovered local end forces.
struct MemberLoadPath {
  MemberId id;
  std::string label;
  double length;
  double axialTension;   // N, tension positive
  double shearY, shearZ; // N, at node i
  double torsion;        // N.mm about local x
  double MyI, MyJ;       // N.mm bending about local y, ends i/j
  double MzI, MzJ;       // N.mm bending about local z, ends i/j
  double area;           // mm^2
  double axialStress;    // MPa (N/mm^2), = axialTension / area
  double yield;          // MPa, <=0 if unknown
  double utilization;    // |axialStress|/yield, <0 if yield unknown
  PeakStress stress;     // axial + bending + torsion; .known false without a shape
  // von Mises / yield, <0 if either is unknown.
  double combinedUtilization() const {
    return stress.known && yield > 0.0 ? stress.vonMises / yield : -1.0;
  }
};

// Assemble the per-member load-path summary from a solved Result + ModelDoc.
inline std::vector<MemberLoadPath> memberLoadPaths(const ModelDoc& doc,
                                                   const Result& res) {
  const Model& m = doc.model;
  std::vector<MemberLoadPath> out;
  out.reserve(res.memberForces.size());
  for (const MemberForce& mf : res.memberForces) {
    const Member& mem = m.members[mf.id];
    const Section& sec = findSection(m, mem.section);
    const Node& ni = findNode(m, mem.fromNode);
    const Node& nj = findNode(m, mem.toNode);
    const double L = std::sqrt((nj.x - ni.x) * (nj.x - ni.x) +
                               (nj.y - ni.y) * (nj.y - ni.y) +
                               (nj.z - ni.z) * (nj.z - ni.z));
    MemberLoadPath lp;
    lp.id = mf.id;
    lp.label = (mf.id < static_cast<int>(doc.memberLabel.size()))
                   ? doc.memberLabel[mf.id]
                   : std::to_string(mf.id);
    lp.length = L;
    lp.axialTension = mf.axialTension;   // -fLocal[0]
    lp.shearY = mf.fLocal[1];
    lp.shearZ = mf.fLocal[2];
    lp.torsion = mf.fLocal[9];           // T = fLocal[9] = -fLocal[3]
    lp.MyI = mf.fLocal[4];
    lp.MyJ = mf.fLocal[10];
    lp.MzI = mf.fLocal[5];
    lp.MzJ = mf.fLocal[11];
    // A tapered member reports its smaller end area, where the axial stress
    // from its end force peaks.
    lp.area = mem.sectionEnd.has_value() ? std::min(sec.A, findSection(m, *mem.sectionEnd).A)
                                         : sec.A;
    lp.axialStress = (lp.area > 0.0) ? lp.axialTension / lp.area : 0.0;
    lp.yield = (mem.material < static_cast<int>(doc.materialYield.size()))
                   ? doc.materialYield[mem.material]
                   : -1.0;
    lp.utilization = (lp.yield > 0.0) ? std::fabs(lp.axialStress) / lp.yield : -1.0;
    if (const SectionShape* shape = shapeOf(doc, sec))
      lp.stress = peakStress(m, mem, mf.fLocal, *shape);
    out.push_back(lp);
  }
  return out;
}

// One shell's solved state for a report. Local x, y as shell_element.hpp.
struct ShellLoadPath {
  std::string label;
  ShellResultants mean;     // average over the element
  bool layered = false;     // a laminate: see layerPeaks, vonMises is unset
  double vonMises = 0.0;    // MPa, largest on either face
  double yield = -1.0;      // MPa, <=0 if unknown
  double utilization() const { return yield > 0.0 ? vonMises / yield : -1.0; }
};

inline std::vector<ShellLoadPath> shellLoadPaths(const ModelDoc& doc, const Result& res) {
  std::vector<ShellLoadPath> out;
  out.reserve(res.shellForces.size());
  for (std::size_t i = 0; i < res.shellForces.size(); ++i) {
    const Shell& sh = doc.model.shells[i];
    ShellLoadPath p;
    p.label = i < doc.shellLabel.size() ? doc.shellLabel[i] : std::to_string(sh.id);
    p.mean = res.shellForces[i].mean();
    p.layered = sh.laminate.has_value();
    if (p.layered) {
      out.push_back(p);
      continue;
    }
    p.vonMises = res.shellForces[i].peakVonMises(sh.t);
    const std::size_t mat = static_cast<std::size_t>(sh.material);
    if (mat < doc.materialYield.size()) p.yield = doc.materialYield[mat];
    out.push_back(p);
  }
  return out;
}

// The largest stresses anywhere in one layer of a laminate, in the layer's own
// axes: along its fibres, across them, in-plane shear. Signed, MPa.
struct LayerPeak {
  LaminateId laminate = 0;
  std::size_t ply = 0;
  std::array<double, 3> stress{};
  std::array<std::string, 3> where{};  // shell labels
  bool judged = false;                 // its material gives strengths
  LayerFailure first{};                // the lowest anywhere in the layer
  std::string failsIn;                 // shell label
};

inline std::vector<LayerPeak> layerPeaks(const ModelDoc& doc, const Result& res) {
  std::vector<LayerPeak> out;
  std::vector<std::size_t> start;
  for (const Laminate& l : doc.model.laminates) {
    start.push_back(out.size());
    for (std::size_t k = 0; k < l.plies.size(); ++k) {
      LayerPeak p;
      p.laminate = l.id, p.ply = k, p.judged = detail_laminate::plyMaterial(doc.model, l.plies[k]).strength.has_value();
      out.push_back(p);
    }
  }
  for (std::size_t i = 0; i < res.shellForces.size(); ++i) {
    const Shell& sh = doc.model.shells[i];
    if (!sh.laminate.has_value()) continue;
    const Laminate& l = findLaminate(doc.model, *sh.laminate);
    const double angle = laminateAngle(res.shellForces[i].axes, sh.direction);
    for (const ShellResultants& r : res.shellForces[i].at)
      for (const PlyStress& p : plyStresses(doc.model, l, angle, r)) {
        LayerPeak& peak = out[start[static_cast<std::size_t>(l.id)] + p.ply];
        for (std::size_t c = 0; c < 3; ++c)
          if (peak.where[c].empty() || std::fabs(p.s[c]) > std::fabs(peak.stress[c])) {
            peak.stress[c] = p.s[c];
            peak.where[c] = i < doc.shellLabel.size() ? doc.shellLabel[i] : std::to_string(sh.id);
          }
        if (!peak.judged) continue;
        const LayerFailure f = layerFailure(*detail_laminate::plyMaterial(doc.model, l.plies[p.ply]).strength, p.s);
        if (f.factor < peak.first.factor) {
          peak.first = f;
          peak.failsIn = i < doc.shellLabel.size() ? doc.shellLabel[i] : std::to_string(sh.id);
        }
      }
  }
  return out;
}

// One line on the first layer to fail, saying how many it covers.
inline std::string firstFailureLine(const ModelDoc& doc, const std::vector<LayerPeak>& peaks) {
  const LayerPeak* w = nullptr;
  std::size_t judged = 0;
  for (const LayerPeak& p : peaks) {
    judged += p.judged;
    if (p.judged && std::isfinite(p.first.factor) && (!w || p.first.factor < w->first.factor)) w = &p;
  }
  if (!judged) return "not judged: no layer's material gives strengths";
  std::ostringstream o;
  o.precision(4);
  if (w)
    o << (w->first.factor < 1 ? "FAILS at " : "first failure at ") << w->first.factor << " times this load, " << w->first.mode << ", in "
      << doc.laminateLabel[static_cast<std::size_t>(w->laminate)] << " layer " << w->ply + 1 << ", " << w->failsIn;
  else
    o << "no stress in the layers judged";
  if (judged < peaks.size()) o << " (only " << judged << " of " << peaks.size() << " layers give strengths)";
  return o.str();
}

// One line on the most highly stressed sheet element.
inline std::string peakSheetLine(const std::vector<ShellLoadPath>& sps) {
  const ShellLoadPath* w = nullptr;
  for (const ShellLoadPath& s : sps)
    if (!s.layered && (!w || s.vonMises > w->vonMises)) w = &s;
  if (!w) return sps.empty() ? "no sheets" : "laminates only: see the layer stresses";
  std::ostringstream o;
  o.precision(4);
  o << w->vonMises << " MPa in " << w->label;
  if (w->yield > 0.0) o << ", " << w->utilization() * 100.0 << "% of yield";
  return o.str();
}

// One line on the most highly stressed member, saying how many it covers.
inline std::string peakStressLine(const std::vector<MemberLoadPath>& lps) {
  const MemberLoadPath* worst = nullptr;
  std::size_t known = 0;
  // Rank by share of yield where every covered member has one, else by stress.
  bool allYield = true;
  for (const MemberLoadPath& lp : lps)
    if (lp.stress.known && !(lp.yield > 0.0)) allYield = false;
  for (const MemberLoadPath& lp : lps) {
    if (!lp.stress.known) continue;
    ++known;
    auto rank = [&](const MemberLoadPath& p) {
      return allYield ? p.combinedUtilization() : p.stress.vonMises;
    };
    if (!worst || rank(lp) > rank(*worst)) worst = &lp;
  }
  if (!worst) return "not computed (no section gives a shape)";
  std::ostringstream o;
  o.precision(4);
  o << worst->stress.vonMises << " MPa in " << worst->label;
  if (worst->yield > 0.0) o << ", " << worst->combinedUtilization() * 100.0 << "% of yield";
  if (known < lps.size()) o << " (only " << known << " of " << lps.size() << " members covered)";
  return o.str();
}

// Sum of a 6-vector [Fx,Fy,Fz,Mx,My,Mz] over all nodes for a full DOF vector.
inline std::array<double, 6> sumPerComponent(const Vector& v, std::size_t nNodes) {
  std::array<double, 6> s{0, 0, 0, 0, 0, 0};
  for (std::size_t n = 0; n < nNodes; ++n)
    for (int k = 0; k < 6; ++k) s[k] += v[6 * n + k];
  return s;
}

// Global equilibrium wrench about the frame origin for a per-DOF force/moment
// vector `v` (size 6*nNodes, DofMap order): returns [Fx,Fy,Fz,Mx,My,Mz] where
// the moment sums each node's applied moment PLUS r x F (lever arm). For a valid
// solve, globalWrench(reactions) + globalWrench(appliedLoads) == 0 in all six
// components — the honest all-6 statement of global static equilibrium.
inline std::array<double, 6> globalWrench(const Model& m, const Vector& v) {
  std::array<double, 6> w{0, 0, 0, 0, 0, 0};
  DofMap dm(m);
  for (const Node& n : m.nodes) {
    const std::size_t b = 6 * dm.nodeIndex(n.id);
    const double fx = v[b + 0], fy = v[b + 1], fz = v[b + 2];
    const double mx = v[b + 3], my = v[b + 4], mz = v[b + 5];
    w[0] += fx; w[1] += fy; w[2] += fz;
    // moment about origin = nodal moment + r x F
    w[3] += mx + (n.y * fz - n.z * fy);
    w[4] += my + (n.z * fx - n.x * fz);
    w[5] += mz + (n.x * fy - n.y * fx);
  }
  return w;
}

// ---------------------------------------------------------------------------
// Text report.
// ---------------------------------------------------------------------------
inline std::string textReport(const ModelDoc& doc, const Result& res) {
  const Model& m = doc.model;
  const std::size_t nNodes = m.nodes.size();
  std::ostringstream o;
  o.setf(std::ios::fixed);

  o << "loadpath solver — result report\n";
  o << "units: N, mm, MPa, rad; model datum frame\n";
  o << "joint class in effect: " << dominantJointClass(doc) << "\n";
  o << "nodes: " << nNodes << "  members: " << m.members.size();
  if (!m.shells.empty()) o << "  shells: " << m.shells.size();
  o << "\n\n";

  o << "== Node displacements (ux uy uz [mm], rx ry rz [rad]) ==\n";
  for (std::size_t n = 0; n < nNodes; ++n) {
    o.precision(6);
    o << "  " << doc.nodeLabel[m.nodes[n].id] << ":";
    for (int k = 0; k < 6; ++k) o << "  " << res.displacements[6 * n + k];
    o << "\n";
  }

  o << "\n== Support reactions (Fx Fy Fz [N], Mx My Mz [N.mm]) ==\n";
  for (std::size_t n = 0; n < nNodes; ++n) {
    bool any = false;
    for (int k = 0; k < 6; ++k)
      if (std::fabs(res.reactions[6 * n + k]) > 1e-9) any = true;
    if (!any) continue;
    o.precision(4);
    o << "  " << doc.nodeLabel[m.nodes[n].id] << ":";
    for (int k = 0; k < 6; ++k) o << "  " << res.reactions[6 * n + k];
    o << "\n";
  }
  auto rsum = sumPerComponent(res.reactions, nNodes);
  o.precision(4);
  o << "  reaction sum (F):  " << rsum[0] << "  " << rsum[1] << "  " << rsum[2] << "\n";

  o << "\n== Load path — per-member internal actions ==\n";
  o << "  (axial: + tension, - compression)\n";
  double maxAxial = 0.0;
  std::string maxAxialMember;
  const std::vector<MemberLoadPath> lps = memberLoadPaths(doc, res);
  for (const MemberLoadPath& lp : lps) {
    o.precision(3);
    o << "  " << lp.label << " (L=" << lp.length << "):"
      << "  axial=" << lp.axialTension
      << "  Vy=" << lp.shearY << "  Vz=" << lp.shearZ
      << "  T=" << lp.torsion
      << "  My(i,j)=" << lp.MyI << "," << lp.MyJ
      << "  Mz(i,j)=" << lp.MzI << "," << lp.MzJ
      << "  sigma_ax=" << lp.axialStress << " MPa";
    if (lp.yield > 0.0) {
      o.precision(1);
      o << "  util_axial=" << (lp.utilization * 100.0) << "%";
    }
    if (lp.stress.known) {
      o.precision(3);
      o << "  sigma_max=" << lp.stress.normal << " tau_T=" << lp.stress.torsion
        << " vM=" << lp.stress.vonMises << " MPa at x=" << lp.stress.x;
      if (lp.yield > 0.0) {
        o.precision(1);
        o << "  util=" << (lp.combinedUtilization() * 100.0) << "%";
      }
    }
    o << "\n";
    if (std::fabs(lp.axialTension) > maxAxial) {
      maxAxial = std::fabs(lp.axialTension);
      maxAxialMember = lp.label;
    }
  }
  o.precision(3);
  o << "\n  peak |axial| = " << maxAxial << " N  (member " << maxAxialMember << ")\n";
  o << "  peak stress (axial + bending + torsion) = " << peakStressLine(lps) << "\n";
  if (!m.shells.empty()) {
    const std::vector<ShellLoadPath> sps = shellLoadPaths(doc, res);
    o << "\n== Sheets — force [N/mm] and moment [N.mm/mm] per length, element average ==\n";
    for (const ShellLoadPath& s : sps) {
      o.precision(3);
      o << "  " << s.label << ":  Nx=" << s.mean.N[0] << " Ny=" << s.mean.N[1] << " Nxy=" << s.mean.N[2]
        << "  Mx=" << s.mean.M[0] << " My=" << s.mean.M[1] << " Mxy=" << s.mean.M[2];
      if (!s.layered) o << "  vM_max=" << s.vonMises << " MPa";
      if (s.yield > 0.0) {
        o.precision(1);
        o << "  util=" << s.utilization() * 100.0 << "%";
      }
      o << "\n";
    }
    o << "  peak sheet stress = " << peakSheetLine(sps) << "\n";
    if (!m.laminates.empty()) {
      o << "\n== Laminates — largest stress in each layer [MPa], first layer on the -normal face ==\n";
      const std::vector<LayerPeak> peaks = layerPeaks(doc, res);
      for (const LayerPeak& p : peaks) {
        const Ply& ply = m.laminates[static_cast<std::size_t>(p.laminate)].plies[p.ply];
        o.precision(1);
        o << "  " << doc.laminateLabel[static_cast<std::size_t>(p.laminate)] << " layer " << p.ply + 1 << ", "
          << doc.materialLabel[static_cast<std::size_t>(ply.material)] << " at " << ply.angleDeg << " deg:";
        const char* name[3] = {"along", "across", "shear"};
        o.precision(3);
        for (std::size_t c = 0; c < 3; ++c)
          o << "  " << name[c] << " " << p.stress[c] << (p.where[c].empty() ? "" : " in " + p.where[c]);
        if (p.judged && std::isfinite(p.first.factor)) o << "  first fails at " << p.first.factor << " x, " << p.first.mode;
        o << "\n";
      }
      o << "  " << firstFailureLine(doc, peaks) << "\n"
        << "  peel, core crushing and face wrinkling are not checked\n";
    }
    std::vector<PanelCheck> checks = checkPanels(doc, res);
    o << "\n== Sheet buckling — estimate, each panel simply supported ==\n";
    for (const std::string& line : bucklingSummary(doc, checks)) o << "  " << line << "\n";
    checks.erase(std::remove_if(checks.begin(), checks.end(), [](const PanelCheck& c) { return !c.estimated; }),
                 checks.end());
    std::stable_sort(checks.begin(), checks.end(),
                     [](const PanelCheck& a, const PanelCheck& b) { return a.factor < b.factor; });
    const std::size_t shown = std::min<std::size_t>(checks.size(), 20);
    if (shown)
      o << "  lowest " << shown << " of " << checks.size()
        << ": factor on this load, size [mm], compression x, y and shear [N/mm]\n";
    for (std::size_t i = 0; i < shown; ++i) {
      const PanelCheck& c = checks[i];
      if (!std::isfinite(c.factor)) break;
      o.precision(3);
      o << "  " << c.label << ":  " << c.factor;
      o.precision(1);
      o << "  " << c.a << " x " << c.b << "  " << c.load.x << " " << c.load.y << " " << c.load.shear;
      if (!c.looseEdge.empty()) o << "  edge " << c.looseEdge << " is not held";
      o << "\n";
    }
    o << "\n";
  }
  o << (m.shells.empty() ? "  yielding only: buckling, welds and holes are not checked\n"
                         : "  yielding only: member buckling, welds and holes are not checked\n");
  return o.str();
}

// ---------------------------------------------------------------------------
// JSON report (compact, single line — valid JSON; also yaml_lite-flow readable).
// ---------------------------------------------------------------------------
namespace detail_report {
inline std::string jesc(const std::string& s) {
  std::string o;
  for (char c : s) {
    if (c == '"' || c == '\\') { o.push_back('\\'); o.push_back(c); }
    else o.push_back(c);
  }
  return o;
}
inline std::string jnum(double v) {
  std::ostringstream os;
  os.precision(12);
  os << v;
  return os.str();
}
}  // namespace detail_report

inline std::string jsonReport(const ModelDoc& doc, const Result& res) {
  using detail_report::jesc;
  using detail_report::jnum;
  const Model& m = doc.model;
  const std::size_t nNodes = m.nodes.size();
  std::ostringstream o;
  o << "{";
  o << "\"schema\":\"loadpath-report/1\",";
  o << "\"joint_class\":\"" << jesc(dominantJointClass(doc)) << "\",";
  o << "\"units\":{\"force\":\"N\",\"length\":\"mm\",\"stress\":\"MPa\"},";
  o << "\"nodes\":[";
  for (std::size_t n = 0; n < nNodes; ++n) {
    if (n) o << ",";
    o << "{\"id\":\"" << jesc(doc.nodeLabel[m.nodes[n].id]) << "\",\"u\":[";
    for (int k = 0; k < 6; ++k) { if (k) o << ","; o << jnum(res.displacements[6 * n + k]); }
    o << "]}";
  }
  o << "],";
  o << "\"reactions\":[";
  bool first = true;
  for (std::size_t n = 0; n < nNodes; ++n) {
    bool any = false;
    for (int k = 0; k < 6; ++k)
      if (std::fabs(res.reactions[6 * n + k]) > 1e-9) any = true;
    if (!any) continue;
    if (!first) o << ",";
    first = false;
    o << "{\"id\":\"" << jesc(doc.nodeLabel[m.nodes[n].id]) << "\",\"r\":[";
    for (int k = 0; k < 6; ++k) { if (k) o << ","; o << jnum(res.reactions[6 * n + k]); }
    o << "]}";
  }
  o << "],";
  auto rsum = sumPerComponent(res.reactions, nNodes);
  // Use the solver's own load assembly rather than a copy of it. This block
  // used to re-scatter m.loads by hand, which silently omitted span loads once
  // they existed and would have reported an applied total that did not balance
  // the reactions. @design 2026-07-29.
  DofMap dm(m);
  const Vector applied = assembleLoads(m, dm);
  auto asum = sumPerComponent(applied, nNodes);
  o << "\"reaction_total\":[";
  for (int k = 0; k < 6; ++k) { if (k) o << ","; o << jnum(rsum[k]); }
  o << "],\"applied_total\":[";
  for (int k = 0; k < 6; ++k) { if (k) o << ","; o << jnum(asum[k]); }
  o << "],";
  o << "\"members\":[";
  auto lps = memberLoadPaths(doc, res);
  double maxAxial = 0.0;
  for (std::size_t i = 0; i < lps.size(); ++i) {
    const MemberLoadPath& lp = lps[i];
    if (i) o << ",";
    o << "{\"id\":\"" << jesc(lp.label) << "\","
      << "\"length\":" << jnum(lp.length) << ","
      << "\"axial\":" << jnum(lp.axialTension) << ","
      << "\"shear_y\":" << jnum(lp.shearY) << ","
      << "\"shear_z\":" << jnum(lp.shearZ) << ","
      << "\"torsion\":" << jnum(lp.torsion) << ","
      << "\"My_i\":" << jnum(lp.MyI) << ",\"My_j\":" << jnum(lp.MyJ) << ","
      << "\"Mz_i\":" << jnum(lp.MzI) << ",\"Mz_j\":" << jnum(lp.MzJ) << ","
      << "\"axial_stress\":" << jnum(lp.axialStress) << ","
      << "\"yield\":" << jnum(lp.yield) << ","
      << "\"utilization\":" << jnum(lp.utilization) << ",";
    auto orNull = [&](double v) { return lp.stress.known ? jnum(v) : std::string("null"); };
    const double cu = lp.combinedUtilization();
    o << "\"peak_normal_stress\":" << orNull(lp.stress.normal) << ","
      << "\"torsion_shear\":" << orNull(lp.stress.torsion) << ","
      << "\"von_mises\":" << orNull(lp.stress.vonMises) << ","
      << "\"peak_x\":" << orNull(lp.stress.x) << ","
      << "\"combined_utilization\":" << (cu >= 0.0 ? jnum(cu) : std::string("null")) << "}";
    maxAxial = std::max(maxAxial, std::fabs(lp.axialTension));
  }
  o << "],";
  if (!m.shells.empty()) {
    o << "\"shells\":[";
    const std::vector<ShellLoadPath> sps = shellLoadPaths(doc, res);
    for (std::size_t i = 0; i < sps.size(); ++i) {
      const ShellLoadPath& s = sps[i];
      auto three = [&](const std::array<double, 3>& v) {
        return "[" + jnum(v[0]) + "," + jnum(v[1]) + "," + jnum(v[2]) + "]";
      };
      o << (i ? "," : "") << "{\"id\":\"" << jesc(s.label) << "\",\"N\":" << three(s.mean.N)
        << ",\"M\":" << three(s.mean.M) << ",\"von_mises\":" << (s.layered ? std::string("null") : jnum(s.vonMises))
        << ",\"utilization\":" << (s.yield > 0.0 ? jnum(s.utilization()) : std::string("null")) << "}";
    }
    if (!m.laminates.empty()) {
      o << "],\"layers\":[";
      const std::vector<LayerPeak> peaks = layerPeaks(doc, res);
      for (std::size_t i = 0; i < peaks.size(); ++i)
        o << (i ? "," : "") << "{\"laminate\":\""
          << jesc(doc.laminateLabel[static_cast<std::size_t>(peaks[i].laminate)]) << "\",\"layer\":" << peaks[i].ply + 1
          << ",\"along\":" << jnum(peaks[i].stress[0]) << ",\"across\":" << jnum(peaks[i].stress[1])
          << ",\"shear\":" << jnum(peaks[i].stress[2]) << ",\"judged\":" << (peaks[i].judged ? "true" : "false")
          << ",\"fails_at\":" << (std::isfinite(peaks[i].first.factor) ? jnum(peaks[i].first.factor) : std::string("null"))
          << ",\"fails_by\":\"" << peaks[i].first.mode << "\"}";
    }
    o << "],\"panels\":[";
    const std::vector<PanelCheck> checks = checkPanels(doc, res);
    for (std::size_t i = 0; i < checks.size(); ++i) {
      const PanelCheck& c = checks[i];
      o << (i ? "," : "") << "{\"id\":\"" << jesc(c.label) << "\",\"buckling_factor\":"
        << (std::isfinite(c.factor) ? jnum(c.factor) : std::string("null"))
        << ",\"estimated\":" << (c.estimated ? "true" : "false") << ",\"buckled\":" << (c.buckled() ? "true" : "false")
        << ",\"edges_held\":" << (c.looseEdge.empty() ? "true" : "false") << "}";
    }
    o << "],";
  }
  o << "\"peak_abs_axial\":" << jnum(maxAxial);
  o << "}";
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_REPORT_HPP
