// test_standalone_svg — the standalone *.svg image writers.
//
// @design 2026-07-21 — smoke-tests that standaloneGeometrySvg() and
// standaloneLoadPathSvg() produce self-contained SVG documents (real <svg> root,
// the svg namespace, no external resource refs), draw one <line> per member per
// view, colour the load-path members by axial sense, and carry the stiffness
// caption. Drives the real generate2door -> runCase -> emit path.

#include <string>

#include "loadpath/frame_gen.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/standalone_svg.hpp"
#include "test_util.hpp"

using loadpath::detail_ssvg::docTitle;

using namespace loadpath;
using namespace lptest;

static int count(const std::string& hay, const std::string& needle) {
  int n = 0; std::size_t p = 0;
  while ((p = hay.find(needle, p)) != std::string::npos) { ++n; p += needle.size(); }
  return n;
}

int main() {
  ModelDoc doc = generate2door();
  const std::size_t nMem = doc.model.members.size();

  // --- geometry image ---
  std::string geo = standaloneGeometrySvg(doc);
  check_true(geo.rfind("<?xml", 0) == 0, "geometry is an XML/SVG doc");
  check_true(geo.find("<svg ") != std::string::npos, "geometry has <svg> root");
  check_true(geo.find("http://www.w3.org/2000/svg") != std::string::npos,
             "svg namespace present");
  check_true(geo.find("src=") == std::string::npos, "no external src");
  check_true(geo.find("stylesheet") == std::string::npos, "no external stylesheet");
  // THE CAPTION IS DECK-DERIVED, NOT COMPILED IN. The renderer knows nothing
  // about what kind of structure it is drawing: everything identifying in the
  // title comes from the ModelDoc. Asserting the title EXACTLY means any
  // hard-coded name -- a vehicle, a project, a customer -- breaks this line.
  // Demonstrated failing on 2026-07-30 by hard-coding a name into the geometry
  // title: this assertion went red.
  check_true(geo.find("<text x=\"16\" y=\"28\"") != std::string::npos,
             "geometry title element present at the expected position");
  const std::string geoTitle = "Frame geometry &#183; " + docTitle(doc);
  check_true(geo.find(geoTitle) != std::string::npos,
             "geometry title is exactly the deck-derived caption: " + geoTitle);

  // ...and it really does follow the deck: tag the doc and the caption changes.
  ModelDoc tagged = doc;
  tagged.archetype = "zz_test_archetype";
  const std::string taggedGeo = standaloneGeometrySvg(tagged);
  check_true(taggedGeo.find("zz_test_archetype") != std::string::npos,
             "a deck's archetype tag reaches the caption");
  check_true(geo.find("zz_test_archetype") == std::string::npos,
             "an untagged deck's caption carries no archetype");
  // four views => 4 lines per member (at least)
  check_true(count(geo, "<line ") >= static_cast<int>(4 * nMem),
             "a line per member across four views");

  // --- load-path image (bending) ---
  CaseResult cr = runCase(doc, LoadCase::Bending, 6000.0);
  std::string lp = standaloneLoadPathSvg(doc, cr);
  check_true(lp.find("<svg ") != std::string::npos, "load-path has <svg> root");
  check_true(lp.find("#d1495b") != std::string::npos, "tension colour present");
  check_true(lp.find("#2e6f95") != std::string::npos, "compression colour present");
  check_true(lp.find("stiffness") != std::string::npos, "caption carries stiffness");
  check_true(lp.find("peak |axial|") != std::string::npos, "caption carries peak axial");
  const std::string lpTitle = "Load path, bending case &#183; " + docTitle(doc);
  check_true(lp.find(lpTitle) != std::string::npos,
             "load-path title is exactly the deck-derived caption: " + lpTitle);
  // two views => 2 lines per member (at least)
  check_true(count(lp, "<line ") >= static_cast<int>(2 * nMem),
             "a line per member across two views");

  // --- load-path image (torsion) carries the torsional unit ---
  CaseResult ct = runCase(doc, LoadCase::Torsion, 3000.0);
  std::string tp = standaloneLoadPathSvg(doc, ct);
  check_true(tp.find("N.m/deg") != std::string::npos, "torsion caption uses N.m/deg");
  check_true(tp.find("twist") != std::string::npos, "torsion caption carries twist");

  return finish("test_standalone_svg");
}
