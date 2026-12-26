#ifndef LOADPATH_STANDALONE_SVG_HPP
#define LOADPATH_STANDALONE_SVG_HPP

// standalone_svg.hpp — emit self-contained *.svg image files (not HTML) of a
// solved frame, straight from the solver's own geometry + results.
//
// @design 2026-07-21 — the HTML report (svg_view.hpp) is great for browsing but
// is not a portable image. For owner review we want plain SVG files (diff-able,
// rasterisable). Two emitters, both driven by the REAL solved data (node coords
// from the model, member colours from the recovered per-member axial force):
//
//   standaloneGeometrySvg(doc)      — the undeformed wireframe in four views
//                                     (isometric, side X-Z, front Y-Z, top X-Y),
//                                     nodes dotted + labelled, a projected X/Y/Z
//                                     axis triad and an mm scale bar per view.
//   standaloneLoadPathSvg(doc, cr)  — the same frame for one solved load case,
//                                     members coloured by axial sense (tension
//                                     red / compression blue / ~zero grey) and
//                                     line WIDTH proportional to |axial|, with
//                                     load arrows, support symbols, a legend
//                                     mapping colour+width to N, and a caption
//                                     carrying the stiffness result + peak force.
//
// These INFORM review; they do not certify (see loadpath/README.md). Colours are
// shared with svg_view.hpp so the two artefacts read the same.

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "loadpath/assembly.hpp"   // findNode
#include "loadpath/loadcases.hpp"  // CaseResult, LoadCase, NodalLoad
#include "loadpath/model_io.hpp"
#include "loadpath/report.hpp"     // MemberLoadPath, memberLoadPaths

namespace loadpath {

namespace detail_ssvg {

// Shared palette (identical to svg_view.hpp).
constexpr const char* kTension = "#d1495b";
constexpr const char* kCompress = "#2e6f95";
constexpr const char* kZero = "#9aa0a6";
constexpr const char* kNeutral = "#5b6470";  // geometry members
constexpr const char* kNode = "#2b2b2b";
constexpr const char* kLoad = "#b5179e";     // load arrows (magenta)
constexpr const char* kSupport = "#1b7f3b";  // support symbols (green)

// Minimal XML text escape for a caption string (the deck's own archetype tag is
// the only untrusted text that reaches a title).
inline std::string svgEscape(const std::string& in) {
  std::string out;
  out.reserve(in.size());
  for (char c : in) {
    switch (c) {
      case '&':  out += "&amp;";  break;
      case '<':  out += "&lt;";   break;
      case '>':  out += "&gt;";   break;
      case '"':  out += "&quot;"; break;
      case '\'': out += "&apos;"; break;
      default:   out += c;        break;
    }
  }
  return out;
}

// What to call the structure in an image caption. The renderer knows nothing
// about vehicles: it prints the deck's own `archetype:` tag when the deck sets
// one, and otherwise says only how big the frame is. No archetype name is
// compiled in.
inline std::string docTitle(const ModelDoc& doc) {
  std::string t;
  if (!doc.archetype.empty()) t = doc.archetype + " \xE2\x80\xA2 ";
  t += std::to_string(doc.model.nodes.size()) + " nodes, " +
       std::to_string(doc.model.members.size()) + " members";
  return t;
}

struct P2 { double x, y; };

enum class ProjKind { Iso, Side, Front, Top };

// Linear projection of a global-frame point to raw 2D (SVG y-down, so the
// vertical axis is negated to put +Z up). Being linear, project(dir) - project(0)
// gives a direction's projected screen delta — used for the axis triad + arrows.
inline P2 project(ProjKind k, double x, double y, double z) {
  switch (k) {
    case ProjKind::Iso:   return P2{(x - y) * 0.866, (x + y) * 0.5 - z};
    case ProjKind::Side:  return P2{x, -z};   // look from +Y: X across, Z up
    case ProjKind::Front: return P2{y, -z};   // look from -X: Y across, Z up
    case ProjKind::Top:   return P2{x, y};     // look down +Z: X across, Y down
  }
  return P2{x, -z};
}

inline std::string fmt(double v, int prec = 4) {
  std::ostringstream o; o.precision(prec); o << v; return o.str();
}

inline std::string projLabel(ProjKind k) {
  switch (k) {
    case ProjKind::Iso:   return "Isometric";
    case ProjKind::Side:  return "Side (X-Z, from +Y)";
    case ProjKind::Front: return "Front (Y-Z, from front)";
    case ProjKind::Top:   return "Top (X-Y, from above)";
  }
  return "";
}

// A round scale-bar length (mm) whose on-screen length is <= targetPx.
inline double niceLen(double pxPerMM, double targetPx) {
  const double raw = targetPx / std::max(pxPerMM, 1e-9);
  const double cand[] = {50, 100, 200, 250, 500, 1000, 2000, 5000};
  double best = cand[0];
  for (double c : cand)
    if (c <= raw) best = c;
  return best;
}

// Draw an arrow (line + solid head) between two screen points, given colour.
inline void arrow(std::ostringstream& o, double x1, double y1, double x2,
                  double y2, const std::string& color, double w) {
  const double dx = x2 - x1, dy = y2 - y1;
  const double len = std::sqrt(dx * dx + dy * dy);
  if (len < 1e-6) return;
  const double ux = dx / len, uy = dy / len;      // along
  const double px = -uy, py = ux;                  // perpendicular
  const double hl = 9.0, hw = 4.5;                 // head length / half-width
  const double bx = x2 - ux * hl, by = y2 - uy * hl;
  o << "<line x1=\"" << fmt(x1) << "\" y1=\"" << fmt(y1) << "\" x2=\"" << fmt(bx)
    << "\" y2=\"" << fmt(by) << "\" stroke=\"" << color << "\" stroke-width=\""
    << fmt(w) << "\" stroke-linecap=\"round\"/>\n";
  o << "<polygon points=\"" << fmt(x2) << "," << fmt(y2) << " "
    << fmt(bx + px * hw) << "," << fmt(by + py * hw) << " "
    << fmt(bx - px * hw) << "," << fmt(by - py * hw)
    << "\" fill=\"" << color << "\"/>\n";
}

// Options controlling one panel.
struct PanelOpts {
  ProjKind proj = ProjKind::Iso;
  bool colorByLoad = false;
  const std::vector<MemberLoadPath>* lps = nullptr;  // required if colorByLoad
  double maxAxial = 1.0;
  bool labelNodes = true;
  bool overlays = false;                    // draw supports + load arrows
  const CaseResult* cr = nullptr;           // required if overlays
};

// Emit one panel of size pw x ph, translated to (ox, oy) in the parent SVG.
// Auto-fits the projected frame; draws members, nodes, axis triad, scale bar,
// and (optionally) load/support overlays.
inline void emitPanel(std::ostringstream& o, const ModelDoc& doc, const Model& m,
                      double ox, double oy, double pw, double ph,
                      const PanelOpts& opt) {
  const ProjKind k = opt.proj;
  // bbox of projected nodes
  double minx = 1e300, miny = 1e300, maxx = -1e300, maxy = -1e300;
  for (const Node& n : m.nodes) {
    P2 p = project(k, n.x, n.y, n.z);
    minx = std::min(minx, p.x); maxx = std::max(maxx, p.x);
    miny = std::min(miny, p.y); maxy = std::max(maxy, p.y);
  }
  const double padL = 16, padR = 16, padT = 30, padB = 34;
  const double spanx = std::max(maxx - minx, 1.0), spany = std::max(maxy - miny, 1.0);
  const double scale = std::min((pw - padL - padR) / spanx, (ph - padT - padB) / spany);
  // centre the drawing in the free area
  const double freeW = pw - padL - padR, freeH = ph - padT - padB;
  const double offx = padL + (freeW - spanx * scale) * 0.5;
  const double offy = padT + (freeH - spany * scale) * 0.5;
  auto sx = [&](double x) { return offx + (x - minx) * scale; };
  auto sy = [&](double y) { return offy + (y - miny) * scale; };
  auto sp = [&](const Node& n) { P2 p = project(k, n.x, n.y, n.z); return P2{sx(p.x), sy(p.y)}; };

  o << "<g transform=\"translate(" << fmt(ox) << "," << fmt(oy) << ")\">\n";
  o << "<rect x=\"0\" y=\"0\" width=\"" << fmt(pw) << "\" height=\"" << fmt(ph)
    << "\" rx=\"6\" fill=\"#ffffff\" stroke=\"#d8d8e0\"/>\n";
  o << "<text x=\"12\" y=\"19\" font-family=\"sans-serif\" font-size=\"13\" "
       "font-weight=\"bold\" fill=\"#333\">" << projLabel(k) << "</text>\n";

  // sheets, under the members
  for (const Shell& sh : m.shells) {
    o << "<polygon points=\"";
    for (NodeId n : sh.nodes) {
      const P2 p = sp(findNode(m, n));
      o << fmt(p.x) << "," << fmt(p.y) << " ";
    }
    o << "\" fill=\"#8aa4c0\" fill-opacity=\"0.12\" stroke=\"#9fb0c3\" stroke-width=\"0.6\"/>\n";
  }

  // members
  for (const Member& mem : m.members) {
    P2 a = sp(findNode(m, mem.fromNode));
    P2 b = sp(findNode(m, mem.toNode));
    std::string color = kNeutral;
    double width = 1.6;
    if (opt.colorByLoad && opt.lps) {
      // find load path for this member id
      const MemberLoadPath* lp = nullptr;
      for (const MemberLoadPath& c : *opt.lps)
        if (c.id == mem.id) { lp = &c; break; }
      if (lp) {
        const double frac = (opt.maxAxial > 0.0) ? std::fabs(lp->axialTension) / opt.maxAxial : 0.0;
        width = 1.4 + 6.0 * frac;
        const double thr = 1e-6 * (opt.maxAxial + 1e-9);
        color = (lp->axialTension > thr) ? kTension
                : (lp->axialTension < -thr) ? kCompress : kZero;
      }
    }
    o << "<line x1=\"" << fmt(a.x) << "\" y1=\"" << fmt(a.y) << "\" x2=\"" << fmt(b.x)
      << "\" y2=\"" << fmt(b.y) << "\" stroke=\"" << color << "\" stroke-width=\""
      << fmt(width) << "\" stroke-linecap=\"round\"/>\n";
  }

  // overlays: supports + load arrows (drawn under nodes so dots stay visible)
  if (opt.overlays && opt.cr) {
    const bool clamp = (opt.cr->kind == LoadCase::Torsion ||
                        opt.cr->kind == LoadCase::RoofCrush);
    for (NodeId sid : opt.cr->supportNodes) {
      P2 p = sp(findNode(m, sid));
      if (clamp) {  // encastre: small hatched square on the ground
        o << "<rect x=\"" << fmt(p.x - 7) << "\" y=\"" << fmt(p.y + 3)
          << "\" width=\"14\" height=\"8\" fill=\"none\" stroke=\"" << kSupport
          << "\" stroke-width=\"1.6\"/>\n";
        for (int i = 0; i < 4; ++i)
          o << "<line x1=\"" << fmt(p.x - 7 + i * 4) << "\" y1=\"" << fmt(p.y + 11)
            << "\" x2=\"" << fmt(p.x - 11 + i * 4) << "\" y2=\"" << fmt(p.y + 15)
            << "\" stroke=\"" << kSupport << "\" stroke-width=\"1.2\"/>\n";
      } else {  // pinned: triangle on a ground line
        o << "<polygon points=\"" << fmt(p.x) << "," << fmt(p.y + 2) << " "
          << fmt(p.x - 6) << "," << fmt(p.y + 12) << " " << fmt(p.x + 6) << ","
          << fmt(p.y + 12) << "\" fill=\"none\" stroke=\"" << kSupport
          << "\" stroke-width=\"1.6\"/>\n";
        o << "<line x1=\"" << fmt(p.x - 9) << "\" y1=\"" << fmt(p.y + 12)
          << "\" x2=\"" << fmt(p.x + 9) << "\" y2=\"" << fmt(p.y + 12)
          << "\" stroke=\"" << kSupport << "\" stroke-width=\"1.6\"/>\n";
      }
    }
    // load arrows: project the force direction; arrowhead lands on the node.
    for (const NodalLoad& ld : opt.cr->model.loads) {
      const Node& n = findNode(m, ld.node);
      P2 tip = sp(n);
      P2 d0 = project(k, 0, 0, 0);
      P2 d1 = project(k, ld.Fx, ld.Fy, ld.Fz);
      double dx = d1.x - d0.x, dy = d1.y - d0.y;
      double dl = std::sqrt(dx * dx + dy * dy);
      if (dl < 1e-9) continue;
      const double alen = 40.0;  // fixed screen length
      double tail_x = tip.x - dx / dl * alen, tail_y = tip.y - dy / dl * alen;
      arrow(o, tail_x, tail_y, tip.x, tip.y, kLoad, 2.2);
      const double mag = std::sqrt(ld.Fx * ld.Fx + ld.Fy * ld.Fy + ld.Fz * ld.Fz);
      o << "<text x=\"" << fmt(tail_x + 3) << "\" y=\"" << fmt(tail_y - 3)
        << "\" font-family=\"sans-serif\" font-size=\"9\" fill=\"" << kLoad
        << "\">" << fmt(mag, 5) << " N</text>\n";
    }
  }

  // nodes + labels
  for (const Node& n : m.nodes) {
    if (!m.shells.empty()) break;  // a mesh of dots and names hides the sheet
    P2 p = sp(n);
    o << "<circle cx=\"" << fmt(p.x) << "\" cy=\"" << fmt(p.y)
      << "\" r=\"2.6\" fill=\"" << kNode << "\"/>\n";
    if (opt.labelNodes)
      o << "<text x=\"" << fmt(p.x + 4) << "\" y=\"" << fmt(p.y - 4)
        << "\" font-family=\"sans-serif\" font-size=\"9\" fill=\"#555\">"
        << doc.nodeLabel[n.id] << "</text>\n";
  }

  // axis triad (top-right corner), projected unit directions
  {
    const double ax = pw - 60, ay = 52, aLen = 26;
    P2 o0 = project(k, 0, 0, 0);
    struct A { double dx, dy; const char* c; const char* lab; };
    P2 ux = project(k, 1, 0, 0), uy = project(k, 0, 1, 0), uz = project(k, 0, 0, 1);
    A axes[3] = {
        {ux.x - o0.x, ux.y - o0.y, "#c0392b", "X"},
        {uy.x - o0.x, uy.y - o0.y, "#27ae60", "Y"},
        {uz.x - o0.x, uz.y - o0.y, "#2c3e90", "Z"},
    };
    for (const A& a : axes) {
      double dl = std::sqrt(a.dx * a.dx + a.dy * a.dy);
      if (dl < 1e-9) continue;  // axis points into the screen (degenerate)
      double ex = ax + a.dx / dl * aLen, ey = ay + a.dy / dl * aLen;
      arrow(o, ax, ay, ex, ey, a.c, 1.6);
      o << "<text x=\"" << fmt(ex + a.dx / dl * 5) << "\" y=\""
        << fmt(ey + a.dy / dl * 5 + 3) << "\" font-family=\"sans-serif\" "
        << "font-size=\"10\" font-weight=\"bold\" fill=\"" << a.c << "\">"
        << a.lab << "</text>\n";
    }
  }

  // scale bar (bottom-left)
  {
    const double barLenMM = niceLen(scale, pw * 0.32);
    const double barPx = barLenMM * scale;
    const double bx = 16, by = ph - 14;
    o << "<line x1=\"" << fmt(bx) << "\" y1=\"" << fmt(by) << "\" x2=\""
      << fmt(bx + barPx) << "\" y2=\"" << fmt(by) << "\" stroke=\"#333\" "
      << "stroke-width=\"2\"/>\n";
    o << "<line x1=\"" << fmt(bx) << "\" y1=\"" << fmt(by - 4) << "\" x2=\"" << fmt(bx)
      << "\" y2=\"" << fmt(by + 4) << "\" stroke=\"#333\" stroke-width=\"2\"/>\n";
    o << "<line x1=\"" << fmt(bx + barPx) << "\" y1=\"" << fmt(by - 4) << "\" x2=\""
      << fmt(bx + barPx) << "\" y2=\"" << fmt(by + 4)
      << "\" stroke=\"#333\" stroke-width=\"2\"/>\n";
    o << "<text x=\"" << fmt(bx + barPx + 6) << "\" y=\"" << fmt(by + 3)
      << "\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#333\">"
      << fmt(barLenMM, 5) << " mm</text>\n";
  }

  o << "</g>\n";
}

inline std::string svgHead(double W, double H) {
  std::ostringstream o;
  o << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
  o << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << fmt(W) << " "
    << fmt(H) << "\" width=\"" << fmt(W) << "\" height=\"" << fmt(H) << "\">\n";
  o << "<rect x=\"0\" y=\"0\" width=\"" << fmt(W) << "\" height=\"" << fmt(H)
    << "\" fill=\"#eef0f4\"/>\n";
  return o.str();
}

}  // namespace detail_ssvg

// ---------------------------------------------------------------------------
// Geometry image: undeformed frame, four views, no load case.
// ---------------------------------------------------------------------------
inline std::string standaloneGeometrySvg(const ModelDoc& doc) {
  using namespace detail_ssvg;
  const Model& m = doc.model;
  const double W = 1000, gap = 14, margin = 16, titleH = 62;
  const double pw = (W - 2 * margin - gap) / 2.0;
  const double ph = 330;
  const double H = titleH + 2 * ph + gap + margin;

  std::ostringstream o;
  o << svgHead(W, H);
  o << "<text x=\"" << fmt(margin) << "\" y=\"28\" font-family=\"sans-serif\" "
    << "font-size=\"18\" font-weight=\"bold\" fill=\"#1c1c22\">"
    << "Frame geometry &#183; " << svgEscape(docTitle(doc)) << "</text>\n";
  o << "<text x=\"" << fmt(margin) << "\" y=\"48\" font-family=\"sans-serif\" "
    << "font-size=\"12\" fill=\"#555\">X fore/aft (+ rear), "
    << "Y lateral (+ right), Z vertical (+ up) &#183; " << m.nodes.size()
    << " nodes, " << m.members.size() << " members"
    << (m.shells.empty() ? "" : ", " + std::to_string(m.shells.size()) + " sheets")
    << " &#183; units mm</text>\n";

  const ProjKind order[4] = {ProjKind::Iso, ProjKind::Side, ProjKind::Front, ProjKind::Top};
  for (int i = 0; i < 4; ++i) {
    PanelOpts po;
    po.proj = order[i];
    po.colorByLoad = false;
    po.labelNodes = true;
    po.overlays = false;
    const double ox = margin + (i % 2) * (pw + gap);
    const double oy = titleH + (i / 2) * (ph + gap);
    emitPanel(o, doc, m, ox, oy, pw, ph, po);
  }
  o << "</svg>\n";
  return o.str();
}

// ---------------------------------------------------------------------------
// Load-path image: one solved case, coloured by axial, with overlays + legend.
// ---------------------------------------------------------------------------
inline std::string standaloneLoadPathSvg(const ModelDoc& doc, const CaseResult& cr) {
  using namespace detail_ssvg;
  std::vector<MemberLoadPath> lps = memberLoadPaths(doc, cr.result);
  double maxAxial = 0.0;
  std::string peakMember;
  for (const auto& lp : lps)
    if (std::fabs(lp.axialTension) > maxAxial) {
      maxAxial = std::fabs(lp.axialTension); peakMember = lp.label;
    }

  const double W = 1000, gap = 14, margin = 16, titleH = 66, legendH = 96;
  const double pw = (W - 2 * margin - gap) / 2.0;
  const double ph = 380;
  const double H = titleH + ph + gap + legendH + margin;

  const char* caseName = loadCaseName(cr.kind);

  std::ostringstream o;
  o << svgHead(W, H);
  o << "<text x=\"" << fmt(margin) << "\" y=\"28\" font-family=\"sans-serif\" "
    << "font-size=\"18\" font-weight=\"bold\" fill=\"#1c1c22\">"
    << "Load path, " << caseName << " case &#183; "
    << svgEscape(docTitle(doc)) << "</text>\n";
  o << "<text x=\"" << fmt(margin) << "\" y=\"48\" font-family=\"sans-serif\" "
    << "font-size=\"12\" fill=\"#555\">" << cr.description
    << " &#183; members coloured by axial force, width &#8733; |axial|</text>\n";

  PanelOpts iso; iso.proj = ProjKind::Iso; iso.colorByLoad = true; iso.lps = &lps;
  iso.maxAxial = maxAxial; iso.labelNodes = false; iso.overlays = true; iso.cr = &cr;
  PanelOpts side = iso; side.proj = ProjKind::Side;
  emitPanel(o, doc, cr.model, margin, titleH, pw, ph, iso);
  emitPanel(o, doc, cr.model, margin + pw + gap, titleH, pw, ph, side);

  // legend + caption band
  const double ly = titleH + ph + gap;
  o << "<rect x=\"" << fmt(margin) << "\" y=\"" << fmt(ly) << "\" width=\""
    << fmt(W - 2 * margin) << "\" height=\"" << fmt(legendH)
    << "\" rx=\"6\" fill=\"#ffffff\" stroke=\"#d8d8e0\"/>\n";
  const double tx = margin + 16;
  double row = ly + 24;
  // colour swatches
  auto sw = [&](double x, double y, const char* col, const char* lab) {
    o << "<rect x=\"" << fmt(x) << "\" y=\"" << fmt(y - 8) << "\" width=\"26\" "
      << "height=\"7\" rx=\"3\" fill=\"" << col << "\"/>\n";
    o << "<text x=\"" << fmt(x + 32) << "\" y=\"" << fmt(y - 1)
      << "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333\">" << lab
      << "</text>\n";
  };
  sw(tx, row, kTension, "tension");
  sw(tx + 120, row, kCompress, "compression");
  sw(tx + 280, row, kZero, "~zero axial");
  // width scale demo: thin->thick mapping to N
  o << "<line x1=\"" << fmt(tx + 430) << "\" y1=\"" << fmt(row - 5) << "\" x2=\""
    << fmt(tx + 470) << "\" y2=\"" << fmt(row - 5)
    << "\" stroke=\"#5b6470\" stroke-width=\"1.4\"/>\n";
  o << "<line x1=\"" << fmt(tx + 480) << "\" y1=\"" << fmt(row - 5) << "\" x2=\""
    << fmt(tx + 520) << "\" y2=\"" << fmt(row - 5)
    << "\" stroke=\"#5b6470\" stroke-width=\"7.4\"/>\n";
  o << "<text x=\"" << fmt(tx + 526) << "\" y=\"" << fmt(row - 1)
    << "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333\">width 0 &#8594; "
    << fmt(maxAxial, 5) << " N (peak)</text>\n";
  // load + support key
  row = ly + 46;
  arrow(o, tx, row - 4, tx + 26, row - 4, kLoad, 2.2);
  o << "<text x=\"" << fmt(tx + 34) << "\" y=\"" << fmt(row - 1)
    << "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333\">applied load</text>\n";
  o << "<polygon points=\"" << fmt(tx + 150) << "," << fmt(row - 10) << " "
    << fmt(tx + 144) << "," << fmt(row) << " " << fmt(tx + 156) << "," << fmt(row)
    << "\" fill=\"none\" stroke=\"" << kSupport << "\" stroke-width=\"1.6\"/>\n";
  o << "<text x=\"" << fmt(tx + 164) << "\" y=\"" << fmt(row - 1)
    << "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#333\">support "
    << (!cr.supportLabel.empty()
            ? ("(" + cr.supportLabel + ")")
            : std::string(cr.kind == LoadCase::Torsion ? "(rear clamped)"
                                                       : "(pinned axles)"))
    << "</text>\n";

  // caption line with the headline numbers
  row = ly + 74;
  std::ostringstream cap;
  cap << "stiffness " << fmt(cr.stiffness, 5) << " " << cr.stiffnessUnit;
  if (cr.kind == LoadCase::Torsion)
    cap << "  &#183;  twist " << fmt(cr.twistDeg, 4) << " deg";
  else
    cap << "  &#183;  deflection " << fmt(cr.deflection, 4) << " mm";
  cap << "  &#183;  applied " << fmt(cr.appliedLoad, 5) << " N"
      << "  &#183;  peak |axial| " << fmt(maxAxial, 5) << " N (member " << peakMember << ")";
  o << "<text x=\"" << fmt(tx) << "\" y=\"" << fmt(row)
    << "\" font-family=\"sans-serif\" font-size=\"13\" font-weight=\"bold\" "
    << "fill=\"#1c1c22\">" << cap.str() << "</text>\n";

  o << "</svg>\n";
  return o.str();
}

}  // namespace loadpath

#endif  // LOADPATH_STANDALONE_SVG_HPP
