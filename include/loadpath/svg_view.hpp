#ifndef LOADPATH_SVG_VIEW_HPP
#define LOADPATH_SVG_VIEW_HPP

// svg_view.hpp — emit a self-contained HTML file with inline SVG views of a
// solved frame, members coloured by load path.
//
// @design 2026-07-20 — a reviewable, standalone artifact (no external JS/CSS):
// two orthographic-ish projections of the 3D frame (a side X-Z view and a
// simple isometric), each drawing every member as a line coloured by its
// internal axial force (TENSION red, COMPRESSION blue) with stroke width scaled
// to |axial|, plus a legend, the load-case stiffness result, and a table of the
// peak members. This INFORMS review; it does not certify (README honesty note).

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "loadpath/loadcases.hpp"
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"

namespace loadpath {

namespace detail_svg {

struct P2 { double x, y; };

// Side view: X horizontal, Z up (SVG y is down, so negate z).
inline P2 projSide(const Node& n) { return P2{n.x, -n.z}; }
// Simple isometric: up (z) stays up; x/y tilt into the plane.
inline P2 projIso(const Node& n) {
  return P2{(n.x - n.y) * 0.866, (n.x + n.y) * 0.5 - n.z};
}

inline const Node& nodeById(const Model& m, NodeId id) {
  for (const Node& n : m.nodes) if (n.id == id) return n;
  throw std::runtime_error("svg_view: bad node id");
}

inline std::string fmt(double v, int prec = 3) {
  std::ostringstream o; o.precision(prec); o << v; return o.str();
}

// Build one SVG panel. projFn projects a Node to raw 2D; the panel auto-fits.
template <typename Proj>
std::string panel(const ModelDoc& doc, const std::vector<MemberLoadPath>& lps,
                  Proj projFn, double maxAxial, double W, double H,
                  const std::string& title) {
  const Model& m = doc.model;
  // project all nodes, find bbox
  double minx = 1e300, miny = 1e300, maxx = -1e300, maxy = -1e300;
  for (const Node& n : m.nodes) {
    P2 p = projFn(n);
    minx = std::min(minx, p.x); maxx = std::max(maxx, p.x);
    miny = std::min(miny, p.y); maxy = std::max(maxy, p.y);
  }
  const double pad = 28.0;
  const double spanx = std::max(maxx - minx, 1.0), spany = std::max(maxy - miny, 1.0);
  const double scale = std::min((W - 2 * pad) / spanx, (H - 2 * pad) / spany);
  auto sx = [&](double x) { return pad + (x - minx) * scale; };
  auto sy = [&](double y) { return pad + (y - miny) * scale; };

  std::ostringstream o;
  o << "<svg viewBox=\"0 0 " << fmt(W, 6) << " " << fmt(H, 6)
    << "\" width=\"100%\" preserveAspectRatio=\"xMidYMid meet\" "
       "xmlns=\"http://www.w3.org/2000/svg\">\n";
  o << "<rect x=\"0\" y=\"0\" width=\"" << fmt(W, 6) << "\" height=\"" << fmt(H, 6)
    << "\" fill=\"#fbfbfd\" stroke=\"#d8d8e0\"/>\n";
  o << "<text x=\"10\" y=\"18\" font-family=\"sans-serif\" font-size=\"13\" "
       "font-weight=\"bold\" fill=\"#333\">" << title << "</text>\n";

  // sheets, under the members
  for (const Shell& sh : m.shells) {
    o << "<polygon points=\"";
    for (NodeId n : sh.nodes) {
      const P2 p = projFn(nodeById(m, n));
      o << fmt(sx(p.x), 6) << "," << fmt(sy(p.y), 6) << " ";
    }
    o << "\" fill=\"#8aa4c0\" fill-opacity=\"0.12\" stroke=\"#9fb0c3\" stroke-width=\"0.6\"/>\n";
  }
  // members
  for (const MemberLoadPath& lp : lps) {
    const Member& mem = m.members[lp.id];
    P2 a = projFn(nodeById(m, mem.fromNode));
    P2 b = projFn(nodeById(m, mem.toNode));
    const double frac = (maxAxial > 0.0) ? std::fabs(lp.axialTension) / maxAxial : 0.0;
    const double width = 1.4 + 5.0 * frac;
    std::string color = "#9aa0a6";  // ~zero
    if (lp.axialTension > 1e-6 * (maxAxial + 1e-9)) color = "#d1495b";      // tension red
    else if (lp.axialTension < -1e-6 * (maxAxial + 1e-9)) color = "#2e6f95"; // compression blue
    o << "<line x1=\"" << fmt(sx(a.x), 6) << "\" y1=\"" << fmt(sy(a.y), 6)
      << "\" x2=\"" << fmt(sx(b.x), 6) << "\" y2=\"" << fmt(sy(b.y), 6)
      << "\" stroke=\"" << color << "\" stroke-width=\"" << fmt(width, 4)
      << "\" stroke-linecap=\"round\"/>\n";
  }
  // nodes
  for (const Node& n : m.nodes) {
    if (!m.shells.empty()) break;  // a mesh of dots hides the sheet
    P2 p = projFn(n);
    o << "<circle cx=\"" << fmt(sx(p.x), 6) << "\" cy=\"" << fmt(sy(p.y), 6)
      << "\" r=\"2.6\" fill=\"#2b2b2b\"/>\n";
  }
  o << "</svg>\n";
  return o.str();
}

}  // namespace detail_svg

// Emit a full standalone HTML page for a solved load case.
inline std::string htmlReport(const ModelDoc& docIn, const CaseResult& cr) {
  // Report against the model that was solved, not the base deck (caseDoc).
  const ModelDoc doc = caseDoc(docIn, cr);
  using namespace detail_svg;
  std::vector<MemberLoadPath> lps = memberLoadPaths(doc, cr.result);
  double maxAxial = 0.0;
  for (const auto& lp : lps) maxAxial = std::max(maxAxial, std::fabs(lp.axialTension));

  // peak members, sorted by |axial| desc
  std::vector<MemberLoadPath> peak = lps;
  std::sort(peak.begin(), peak.end(), [](const MemberLoadPath& a, const MemberLoadPath& b) {
    return std::fabs(a.axialTension) > std::fabs(b.axialTension);
  });
  const std::size_t nPeak = std::min<std::size_t>(6, peak.size());

  std::ostringstream o;
  o << "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\n";
  o << "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n";
  o << "<title>Load path — " << cr.description << "</title>\n";
  o << "<style>\n"
       "body{font-family:system-ui,Segoe UI,Helvetica,Arial,sans-serif;margin:0;"
       "padding:24px;background:#eef0f4;color:#1c1c22;}\n"
       ".wrap{max-width:1080px;margin:0 auto;}\n"
       "h1{font-size:20px;margin:0 0 4px;} .sub{color:#555;margin:0 0 16px;font-size:14px;}\n"
       ".card{background:#fff;border:1px solid #dfe1e8;border-radius:10px;padding:16px;"
       "margin-bottom:18px;box-shadow:0 1px 2px rgba(0,0,0,.04);}\n"
       ".views{display:flex;gap:16px;flex-wrap:wrap;}\n"
       ".view{flex:1 1 360px;min-width:300px;}\n"
       ".kpis{display:flex;gap:24px;flex-wrap:wrap;}\n"
       ".kpi{min-width:150px;} .kpi .v{font-size:22px;font-weight:700;}\n"
       ".kpi .l{font-size:12px;color:#666;text-transform:uppercase;letter-spacing:.04em;}\n"
       "table{border-collapse:collapse;width:100%;font-size:13px;}\n"
       "th,td{text-align:right;padding:6px 10px;border-bottom:1px solid #eceef2;}\n"
       "th:first-child,td:first-child{text-align:left;}\n"
       ".legend{display:flex;gap:20px;align-items:center;font-size:13px;color:#333;flex-wrap:wrap;}\n"
       ".sw{display:inline-block;width:26px;height:6px;border-radius:3px;vertical-align:middle;margin-right:6px;}\n"
       ".note{font-size:12px;color:#777;margin-top:10px;line-height:1.5;}\n"
       "</style></head><body><div class=\"wrap\">\n";

  o << "<h1>cynistruct load-path solver</h1>\n";
  o << "<p class=\"sub\">" << cr.description
    << " &nbsp;·&nbsp; units N, mm, MPa</p>\n";

  // KPI card
  o << "<div class=\"card\"><div class=\"kpis\">\n";
  o << "<div class=\"kpi\"><div class=\"v\">" << fmt(cr.stiffness, 4) << " "
    << cr.stiffnessUnit << "</div><div class=\"l\">stiffness</div></div>\n";
  if (cr.kind == LoadCase::Torsion) {
    o << "<div class=\"kpi\"><div class=\"v\">" << fmt(cr.twistDeg, 4)
      << " deg</div><div class=\"l\">twist</div></div>\n";
  } else {
    o << "<div class=\"kpi\"><div class=\"v\">" << fmt(cr.deflection, 4)
      << " mm</div><div class=\"l\">deflection</div></div>\n";
  }
  o << "<div class=\"kpi\"><div class=\"v\">" << fmt(cr.appliedLoad, 4)
    << " N</div><div class=\"l\">applied load</div></div>\n";
  o << "<div class=\"kpi\"><div class=\"v\">" << fmt(maxAxial, 4)
    << " N</div><div class=\"l\">peak |axial|</div></div>\n";
  o << "</div></div>\n";

  // views card
  o << "<div class=\"card\"><div class=\"views\">\n";
  o << "<div class=\"view\">" << panel(doc, lps, projSide, maxAxial, 520, 360, "Side view (X-Z)") << "</div>\n";
  o << "<div class=\"view\">" << panel(doc, lps, projIso, maxAxial, 520, 360, "Isometric") << "</div>\n";
  o << "</div>\n";
  o << "<div class=\"legend\" style=\"margin-top:12px;\">\n"
       "<span><span class=\"sw\" style=\"background:#d1495b;\"></span>tension</span>\n"
       "<span><span class=\"sw\" style=\"background:#2e6f95;\"></span>compression</span>\n"
       "<span><span class=\"sw\" style=\"background:#9aa0a6;\"></span>~zero axial</span>\n"
       "<span>stroke width &prop; |axial force|</span>\n"
       "</div></div>\n";

  // peak members table
  o << "<div class=\"card\"><h1 style=\"font-size:15px;margin:0 0 10px;\">Peak members "
       "(by |axial|)</h1>\n";
  o << "<table><thead><tr><th>member</th><th>axial (N)</th><th>sense</th>"
       "<th>&sigma;<sub>ax</sub> (MPa)</th><th>axial util</th><th>peak &sigma;<sub>vM</sub> (MPa)</th><th>util</th><th>length (mm)</th></tr></thead><tbody>\n";
  for (std::size_t i = 0; i < nPeak; ++i) {
    const MemberLoadPath& lp = peak[i];
    const char* sense = (lp.axialTension > 0) ? "tension" :
                        (lp.axialTension < 0) ? "compression" : "~0";
    o << "<tr><td>" << lp.label << "</td><td>" << fmt(lp.axialTension, 5)
      << "</td><td style=\"text-align:right;\">" << sense << "</td><td>"
      << fmt(lp.axialStress, 4) << "</td><td>"
      << (lp.yield > 0.0 ? fmt(lp.utilization * 100.0, 3) + "%" : std::string("—"))
      << "</td><td>" << (lp.stress.known ? fmt(lp.stress.vonMises, 4) : std::string("—"))
      << "</td><td>"
      << (lp.combinedUtilization() >= 0.0 ? fmt(lp.combinedUtilization() * 100.0, 3) + "%"
                                          : std::string("—"))
      << "</td><td>" << fmt(lp.length, 5) << "</td></tr>\n";
  }
  o << "</tbody></table>\n";
  if (!doc.model.shells.empty()) {
    o << "<p class=\"note\">Peak sheet stress (either face): "
      << peakSheetLine(shellLoadPaths(doc, cr.result)) << ".</p>\n";
    for (const std::string& line : bucklingSummary(doc, checkPanels(doc, cr.result)))
      o << "<p class=\"note\">" << line << "</p>\n";
  }
  o << "<p class=\"note\">Peak member stress (axial + bending + torsion): "
    << peakStressLine(lps) << ". Yielding only; buckling, welds and holes are not checked.</p>\n";
  o << "<p class=\"note\">This visualization <b>informs and checks</b> load-path "
       "faithfulness; it does <b>not certify</b>. Joints are modelled rigid in v0 — "
       "bonded/riveted aluminium joint compliance (the dominant real uncertainty) "
       "is out of scope. See loadpath/README.md.</p>\n";
  o << "</div>\n";

  o << "</div></body></html>\n";
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_SVG_VIEW_HPP
