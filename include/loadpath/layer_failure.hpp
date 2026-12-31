#ifndef LOADPATH_LAYER_FAILURE_HPP
#define LOADPATH_LAYER_FAILURE_HPP

// layer_failure.hpp — how many times its load a fibre layer takes before it first
// fails, and which way, from its stresses and its five measured strengths.
//
// Hashin (1980), J. Appl. Mech. 47(2), 329-334, doi:10.1115/1.3153664, plane stress,
// p. 332. With s1 along the fibres, s2 across them and t their shear:
//
//   fibres pulled    (s1/Xt)^2 + (t/S)^2 = 1     eq. (24)
//   fibres pressed   |s1| = Xc                   eq. (25)
//   matrix pulled    (s2/Yt)^2 + (t/S)^2 = 1     eq. (26)
//   matrix pressed   (s2/Yc)^2 + (t/S)^2 = 1     eq. (27) with the shear strength
//                    through the thickness taken as Yc/2, as it is seldom measured
//
// Each is quadratic in the stresses, so stresses that grow together reach it at
// 1/sqrt(left side) times the load. The lower of the fibre's and the matrix's wins.
//
// What this deliberately does NOT do:
//   - the laminate's strength. This is the FIRST failure in any layer. A matrix crack
//     often leaves a laminate carrying more; nothing here softens and carries on;
//   - judge a layer with no strengths given: a core, a metal face, an adhesive;
//   - layers peeling apart, a core crushing, a face wrinkling, holes and edges;
//   - shear strength that rises under pressure across the fibres, which this rule
//     leaves out, or that a layer held between others cracks later than on its own;
//   - supply strengths. They belong to a material as made and tested.
//
// @design 2026-12-31

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "loadpath/model.hpp"

namespace loadpath {

struct LayerFailure {
  double factor = std::numeric_limits<double>::infinity();  // times the load; below 1 it has failed
  const char* mode = "";
};

// `s` is PlyStress::s: along the fibres, across them, in-plane shear [MPa].
inline LayerFailure layerFailure(const PlyStrength& k, const std::array<double, 3>& s) {
  auto square = [](double x) { return x * x; };
  const double shear = square(s[2] / k.S);
  const double fibre = s[0] >= 0 ? square(s[0] / k.Xt) + shear : square(s[0] / k.Xc);
  const double matrix = square(s[1] / (s[1] >= 0 ? k.Yt : k.Yc)) + shear;
  const double worst = std::max(fibre, matrix);
  if (!(worst > 0)) return {};
  const char* mode = fibre > matrix ? (s[0] >= 0 ? "fibres pulled" : "fibres pressed")
                                    : (s[1] >= 0 ? "matrix pulled" : "matrix pressed");
  return {1 / std::sqrt(worst), mode};
}

}  // namespace loadpath

#endif  // LOADPATH_LAYER_FAILURE_HPP
