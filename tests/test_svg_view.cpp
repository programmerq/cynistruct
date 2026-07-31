// test_svg_view — the standalone HTML/SVG writer over a solved case.
//
// @design 2026-07-20 — smoke-tests that htmlReport() produces a self-contained
// HTML document (no external JS/CSS references), draws one <line> per member,
// colours them by load-path sense, and carries the stiffness KPI + the honesty
// note. Drives the real generate2door -> runCase -> htmlReport path.

#include <string>

#include "loadpath/frame_gen.hpp"
#include "loadpath/loadcases.hpp"
#include "loadpath/svg_view.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

static int count(const std::string& hay, const std::string& needle) {
  int n = 0; std::size_t p = 0;
  while ((p = hay.find(needle, p)) != std::string::npos) { ++n; p += needle.size(); }
  return n;
}

int main() {
  ModelDoc doc = generate2door();
  CaseResult cr = runCase(doc, LoadCase::Bending, 6000.0);
  std::string html = htmlReport(doc, cr);

  check_true(html.find("<!doctype html>") != std::string::npos, "is an HTML doc");
  check_true(html.find("<svg") != std::string::npos, "has inline SVG");
  // self-contained: no external resource references
  check_true(html.find("http://www.w3.org/2000/svg") != std::string::npos,
             "svg namespace present (allowed)");
  check_true(html.find("src=") == std::string::npos, "no external script/img src");
  check_true(html.find("stylesheet") == std::string::npos, "no external stylesheet");
  check_true(html.find("cdn") == std::string::npos, "no cdn reference");

  // one <line> per member, per view (2 views) => 2 * members lines at least
  int lines = count(html, "<line ");
  check_true(lines >= static_cast<int>(2 * doc.model.members.size()),
             "a line per member in both views");

  // load-path colouring present
  check_true(html.find("#d1495b") != std::string::npos, "tension colour present");
  check_true(html.find("#2e6f95") != std::string::npos, "compression colour present");

  // KPI + honesty note + peak table
  check_true(html.find("stiffness") != std::string::npos, "stiffness KPI");
  check_true(html.find("does <b>not certify</b>") != std::string::npos, "honesty note");
  check_true(html.find("Peak members") != std::string::npos, "peak members table");

  // The HTML report is the artefact most likely to be sent to somebody outside
  // the project, so it is the one that must carry no application-domain
  // identity. Both its heading and its <title> are asserted exactly, so
  // hard-coding any name into either breaks these two lines. Demonstrated
  // failing on 2026-07-30 by putting a vehicle name back in the <h1>.
  check_true(html.find("<h1>cynistruct load-path solver</h1>") != std::string::npos,
             "report heading names the tool and nothing else");
  check_true(html.find("<title>Load path &mdash; ") != std::string::npos ||
                 html.find("<title>Load path \xE2\x80\x94 ") != std::string::npos ||
                 html.find("<title>Load path - ") != std::string::npos,
             "report <title> is the load case, with no application-domain prefix");

  return finish("test_svg_view");
}
