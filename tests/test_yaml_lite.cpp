// test_yaml_lite — exercises the YAML-subset parser (yaml_lite.hpp) against the
// features the loadpath schema relies on: nested block maps/seqs, the
// "- key: value" inline-map sequence form, flow maps + flow seqs, comments,
// typed scalars (int / float / sci-notation / bool / null), and quoted strings.
//
// @design 2026-07-20 — drives the real parse() entry point; no reimplementation.

#include <string>

#include "loadpath/yaml_lite.hpp"
#include "test_util.hpp"

using namespace lptest;
using namespace loadpath;

int main() {
  // ---- nested block map + block sequence + comments ----------------------
  {
    const std::string doc =
        "# leading comment\n"
        "units:\n"
        "  force: N      # inline comment\n"
        "  length: mm\n"
        "materials:\n"
        "  - id: al\n"
        "    E_MPa: 70000\n"
        "    poisson: 0.33\n"
        "  - id: steel\n"
        "    E_MPa: 210000\n";
    yaml::Node root = yaml::parse(doc);
    check_true(root.isMap(), "root is a map");
    check_true(root.at("units").isMap(), "units is a map");
    check_true(root.at("units").at("force").asString() == "N", "units.force == N");
    check_true(root.at("units").at("length").asString() == "mm", "units.length == mm");
    const yaml::Node& mats = root.at("materials");
    check_true(mats.isSeq(), "materials is a sequence");
    check_true(mats.seq().size() == 2, "materials has 2 entries");
    check_true(mats.seq()[0].at("id").asString() == "al", "materials[0].id == al");
    check_near(mats.seq()[0].at("E_MPa").asDouble(), 70000.0, 1e-9, "materials[0].E_MPa");
    check_near(mats.seq()[0].at("poisson").asDouble(), 0.33, 1e-12, "materials[0].poisson");
    check_true(mats.seq()[0].at("E_MPa").isInt(), "70000 parses as int");
    check_true(mats.seq()[0].at("poisson").isDouble(), "0.33 parses as double");
    check_near(mats.seq()[1].at("E_MPa").asDouble(), 210000.0, 1e-9, "materials[1].E_MPa");
  }

  // ---- flow map + flow sequence -----------------------------------------
  {
    const std::string doc =
        "units: {force: N, length: mm, stress: MPa}\n"
        "sections: [ {id: 1, A_mm2: 100.0, Iy_mm4: 5.0e3}, {id: 2, A_mm2: 50} ]\n"
        "fix: [true, false, true]\n";
    yaml::Node root = yaml::parse(doc);
    check_true(root.at("units").isMap(), "flow units is a map");
    check_true(root.at("units").at("stress").asString() == "MPa", "flow units.stress");
    const yaml::Node& secs = root.at("sections");
    check_true(secs.isSeq() && secs.seq().size() == 2, "flow sections seq of 2");
    check_near(secs.seq()[0].at("A_mm2").asDouble(), 100.0, 1e-9, "flow sections[0].A");
    check_near(secs.seq()[0].at("Iy_mm4").asDouble(), 5000.0, 1e-6, "sci-notation 5.0e3");
    check_true(secs.seq()[0].at("Iy_mm4").isDouble(), "5.0e3 is double");
    check_near(secs.seq()[1].at("A_mm2").asDouble(), 50.0, 1e-9, "flow sections[1].A (int)");
    const yaml::Node& fx = root.at("fix");
    check_true(fx.isSeq() && fx.seq().size() == 3, "flow bool seq of 3");
    check_true(fx.seq()[0].asBool() == true, "fix[0] == true");
    check_true(fx.seq()[1].asBool() == false, "fix[1] == false");
    check_true(fx.seq()[2].asBool() == true, "fix[2] == true");
  }

  // ---- null, negative numbers, quoted strings, nested flow --------------
  {
    const std::string doc =
        "a: null\n"
        "b: ~\n"
        "c: -90\n"
        "d: -2.670e-9\n"
        "e: \"a: colon inside\"\n"
        "f: {p: [1, 2, 3], q: {x: 1}}\n";
    yaml::Node root = yaml::parse(doc);
    check_true(root.at("a").isNull(), "a is null");
    check_true(root.at("b").isNull(), "b (~) is null");
    check_true(root.at("c").isInt() && root.at("c").asInt() == -90, "c == -90 int");
    check_near(root.at("d").asDouble(), -2.670e-9, 1e-20, "d == -2.670e-9");
    check_true(root.at("e").asString() == "a: colon inside", "quoted string preserves colon");
    const yaml::Node& f = root.at("f");
    check_true(f.at("p").isSeq() && f.at("p").seq().size() == 3, "nested flow seq");
    check_near(f.at("p").seq()[2].asDouble(), 3.0, 1e-9, "nested flow seq value");
    check_true(f.at("q").at("x").asInt() == 1, "nested flow map value");
  }

  // ---- deeper nesting: block map -> block seq -> block map --------------
  {
    const std::string doc =
        "supports:\n"
        "  - node: 1\n"
        "    fix: [true, true, true, true, true, true]\n"
        "  - node: 2\n"
        "    prescribed:\n"
        "      uz: -1.5\n";
    yaml::Node root = yaml::parse(doc);
    const yaml::Node& s = root.at("supports");
    check_true(s.seq().size() == 2, "supports has 2");
    check_true(s.seq()[0].at("fix").seq().size() == 6, "fix has 6 bools");
    check_near(s.seq()[1].at("prescribed").at("uz").asDouble(), -1.5, 1e-12,
               "nested prescribed.uz");
  }

  // ---- num() convenience default -----------------------------------------
  {
    yaml::Node root = yaml::parse("x: 4\n");
    check_near(root.num("x", 99.0), 4.0, 1e-12, "num() present");
    check_near(root.num("missing", 99.0), 99.0, 1e-12, "num() default");
  }

  return finish("test_yaml_lite");
}
