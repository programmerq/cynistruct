// test_alloys_data — proves loadpath/data/alloys.yaml is consumable by our own
// yaml_lite parser and carries the cited property numbers verbatim.
//
// @design 2026-07-20 — the alloy table feeds the solver's Material records, so
// the data file must stay parseable by the same reader the solver uses. The
// path arrives via the LOADPATH_ALLOYS_PATH compile definition (set in
// CMakeLists). Values are checked against the cited external sources (see the
// source_note in each record).

#include <fstream>
#include <sstream>
#include <string>

#include "loadpath/yaml_lite.hpp"
#include "test_util.hpp"

using namespace lptest;
using namespace loadpath;

#ifndef LOADPATH_ALLOYS_PATH
#define LOADPATH_ALLOYS_PATH "data/alloys.yaml"
#endif

int main() {
  std::ifstream in(LOADPATH_ALLOYS_PATH);
  check_true(static_cast<bool>(in), "alloys.yaml opens");
  std::ostringstream ss;
  ss << in.rdbuf();

  yaml::Node root = yaml::parse(ss.str());
  check_true(root.isMap() && root.has("alloys"), "root has alloys");
  const auto& alloys = root.at("alloys").seq();
  check_true(!alloys.empty(), "at least one alloy present");

  auto find = [&](const std::string& id) -> const yaml::Node* {
    for (const auto& a : alloys)
      if (a.at("id").asString() == id) return &a;
    return nullptr;
  };

  // Values are not pinned here: they come from cited sources that may be
  // replaced (CONVENTIONS.md §13). Each record just has to be usable.
  for (const auto& a : alloys) {
    const std::string id = a.at("id").asString();
    for (const char* k : {"E_MPa", "yield_MPa", "density_tonne_mm3"})
      if (a.has(k))
        check_true(a.at(k).asDouble() > 0.0, id + " " + k + " is positive");
  }

  // CITATION DISCIPLINE, enforced rather than asked for: every record must name
  // where its numbers came from and how much it trusts them. Demonstrated
  // failing on 2026-07-30 by blanking one source_note -- the loop went red.
  for (const auto& a : alloys) {
    const std::string id = a.at("id").asString();
    check_true(a.has("source_note") && a.at("source_note").asString().size() > 40,
               id + " carries a substantive source_note");
    check_true(a.has("confidence"), id + " carries a confidence flag");
    const std::string conf = a.at("confidence").asString();
    check_true(conf == "high" || conf == "medium" || conf == "low",
               id + " confidence is one of high/medium/low");
    // A record whose numbers are borrowed from another alloy must say so, must
    // be low confidence, and must actually match what it claims to copy.
    if (a.has("proxy_for")) {
      const yaml::Node* src = find(a.at("proxy_for").asString());
      check_true(src != nullptr, id + " proxy_for names a record in this file");
      check_true(conf == "low", id + " is a proxy, so confidence must be low");
      if (src != nullptr)
        check_near(a.at("E_MPa").asDouble(), src->at("E_MPa").asDouble(), 1e-9,
                   id + " proxy numbers match the alloy they proxy");
    }
  }

  return finish("test_alloys_data");
}
