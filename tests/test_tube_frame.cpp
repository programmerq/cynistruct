// test_tube_frame — the welded tube chassis deck, models/tube_frame.yaml.
//
// No published answer exists for this frame, so nothing here says its stiffness
// is right about any real chassis. What is checked:
//   (A) the deck's section numbers are the closed forms for its stated tubes;
//   (B) statics, independent of any stiffness: cut the frame between stations
//       and the member forces crossing the cut must carry exactly the applied
//       torque, and nothing else, at every bay from front axle to rear axle,
//       and nothing at all in the unloaded nose;
//   (C) triangulation does its job: without the side diagonals the frame loses
//       most of its torsional stiffness.
//
// Demonstrated failing 2026-12-24: a brace Iy changed in its fourth digit
// fails (A); dropping one crossing member from the cut sum fails (B); erasing
// the floor diagonals in (C) instead of the side ones fails (C).

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "loadpath/loadcases.hpp"
#include "loadpath/model_io.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

int main() {
  const ModelDoc doc = loadModelFile(LOADPATH_TUBE_FRAME_PATH);

  // ---- (A) sections -------------------------------------------------------
  const double dims[3][2] = {{25.4, 2.0}, {19.0, 1.5}, {42.4, 2.6}};
  for (int i = 0; i < 3; ++i) {
    const double D = dims[i][0], d = D - 2.0 * dims[i][1];
    const double A = units::pi / 4.0 * (D * D - d * d);
    const double I = units::pi / 64.0 * (std::pow(D, 4) - std::pow(d, 4));
    const Section& s = doc.model.sections[i];
    const std::string n = doc.sectionLabel[i];
    check_rel(s.A, A, 1e-6, n + " A");
    check_rel(s.Iy, I, 1e-6, n + " Iy");
    check_rel(s.Iz, I, 1e-6, n + " Iz");
    check_rel(s.J, 2.0 * I, 1e-6, n + " J");
  }

  // ---- (B) torque through every cut ---------------------------------------
  const double F = 1000.0;
  const CaseResult cr = runCase(doc, LoadCase::Torsion, F);
  const Model& m = cr.model;
  const std::vector<ElementCache> cache = buildElements(m);
  const double arm = 2.0 * 260.0;  // axleF_BL to axleF_BR
  const double stations[] = {0, 600, 1100, 1500, 1900, 2500};
  for (int bay = 0; bay < 5; ++bay) {
    const double cut = 0.5 * (stations[bay] + stations[bay + 1]);
    double w[6] = {0, 0, 0, 0, 0, 0};
    for (std::size_t e = 0; e < cache.size(); ++e) {
      const Node& a = m.nodes[cache[e].ni];
      const Node& b = m.nodes[cache[e].nj];
      if ((a.x < cut) == (b.x < cut)) continue;
      const int o = a.x < cut ? 0 : 6;  // the end on the front side of the cut
      const Node& n = o == 0 ? a : b;
      double g[6] = {0, 0, 0, 0, 0, 0};
      for (int c = 0; c < 6; ++c)
        for (int r = 0; r < 12; ++r) g[c] += cache[e].T(r, o + c) * cr.result.memberForces[e].fLocal[r];
      w[0] += g[0]; w[1] += g[1]; w[2] += g[2];
      w[3] += g[3] + n.y * g[2] - n.z * g[1];
      w[4] += g[4] + n.z * g[0] - n.x * g[2];
      w[5] += g[5] + n.x * g[1] - n.y * g[0];
    }
    // +F at y = -260 and -F at y = +260: Mx = -F * arm, nothing else.
    const std::string where = "cut at x = " + std::to_string(cut);
    const double T = bay == 0 ? 0.0 : -F * arm;
    for (int k = 0; k < 3; ++k) check_near(w[k], 0.0, 1e-7 * F, where + " net force");
    check_near(w[3], T, 1e-7 * F * arm, where + " torque");
    check_near(w[4], 0.0, 1e-7 * F * arm, where + " My");
    check_near(w[5], 0.0, 1e-7 * F * arm, where + " Mz");
  }

  // ---- (C) side diagonals ------------------------------------------------
  ModelDoc bare = doc;
  auto& mem = bare.model.members;
  mem.erase(std::remove_if(mem.begin(), mem.end(),
                           [&](const Member& x) { return doc.memberRole[x.id] == "side_diagonal"; }),
            mem.end());
  const double kBare = runCase(bare, LoadCase::Torsion, F).stiffness;
  std::printf("  torsion %.1f N.m/deg; without side diagonals %.1f\n", cr.stiffness, kBare);
  check_true(kBare < 0.15 * cr.stiffness, "side diagonals carry most of the torsional stiffness");

  return finish("test_tube_frame");
}
