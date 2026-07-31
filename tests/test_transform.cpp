// test_transform — direction-cosine triad R: orthonormality (R R^T = I),
// right-handedness (det R = +1), the default up-reference, the vertical-member
// fallback, and the near-threshold straddle (spec §4.2-§4.3, §7 tests 3-5).

#include "loadpath/beam_element.hpp"
#include "test_util.hpp"

using namespace loadpath;
using namespace lptest;

static double det3(const Mat3& R) {
  return R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) -
         R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0]) +
         R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]);
}

// Assert R R^T = I and det R = +1.
static void checkR(const Mat3& R, const std::string& name) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double s = 0.0;
      for (int k = 0; k < 3; ++k) s += R[i][k] * R[j][k];
      check_near(s, (i == j) ? 1.0 : 0.0, 1e-12, name + " R R^T");
    }
  check_near(det3(R), 1.0, 1e-12, name + " det=+1");
}

int main() {
  // Member along +X, default reference (+Z): local-y must point up (+Z).
  {
    Mat3 R = directionCosines({0, 0, 0}, {1000, 0, 0});
    checkR(R, "+X default");
    check_near(R[0][0], 1.0, 1e-12, "+X: e_x = global +X");
    check_near(R[1][2], 1.0, 1e-12, "+X default: e_y = global +Z (up)");
  }

  // Member along +X with an explicit +Y reference: R = identity.
  {
    double ref[3] = {0.0, 1.0, 0.0};
    Mat3 R = directionCosines({0, 0, 0}, {1000, 0, 0}, ref);
    checkR(R, "+X refY");
    check_near(R[0][0], 1.0, 1e-12, "identity R[0][0]");
    check_near(R[1][1], 1.0, 1e-12, "identity R[1][1]");
    check_near(R[2][2], 1.0, 1e-12, "identity R[2][2]");
  }

  // A skew member in 3D (1,1,1)-ish direction: still orthonormal, det +1.
  {
    Mat3 R = directionCosines({0, 0, 0}, {100, 200, 300});
    checkR(R, "skew 3D");
  }

  // 45-degree member in the x-y plane.
  {
    Mat3 R = directionCosines({0, 0, 0}, {1000, 1000, 0});
    checkR(R, "45deg xy");
  }

  // Vertical member (+Z): fallback (+X) must yield a valid, deterministic triad
  // with no NaN/Inf.
  {
    Mat3 R = directionCosines({0, 0, 0}, {0, 0, 1000});
    checkR(R, "vertical +Z");
    check_near(R[0][2], 1.0, 1e-12, "vertical: e_x = global +Z");
    // Determinism: recompute, must be byte-identical.
    Mat3 R2 = directionCosines({0, 0, 0}, {0, 0, 1000});
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        check_near(R[i][j], R2[i][j], 0.0, "vertical deterministic");
  }

  // Vertical member (-Z): also fallback, valid triad.
  {
    Mat3 R = directionCosines({0, 0, 0}, {0, 0, -1000});
    checkR(R, "vertical -Z");
  }

  // Near-threshold straddle of |e_x . +Z| = 1 - 1e-6 (~0.081 deg from vertical).
  // The switch is deterministic (not continuous): both sides give a valid,
  // right-handed, orthonormal, repeatable triad; the reorientation between them
  // is bounded — we do NOT assert continuity. (spec §7 test 5)
  {
    // Angle from vertical where cos = 1 - 1e-6: theta ~ sqrt(2e-6) ~ 0.001414 rad.
    // Just-more-vertical (inside fallback band) and just-less-vertical (uses +Z).
    const double L = 1000.0;
    // more vertical: theta = 0.0010 rad -> cos ~ 1-5e-7 -> |dot|>1-1e-6 -> +X
    double t1 = 0.0010;
    Mat3 Ra = directionCosines({0, 0, 0},
                               {L * std::sin(t1), 0.0, L * std::cos(t1)});
    checkR(Ra, "near-vert inside band");
    Mat3 Ra2 = directionCosines({0, 0, 0},
                                {L * std::sin(t1), 0.0, L * std::cos(t1)});
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        check_near(Ra[i][j], Ra2[i][j], 0.0, "inside-band deterministic");

    // less vertical: theta = 0.0020 rad -> cos ~ 1-2e-6 -> |dot|<1-1e-6 -> +Z
    double t2 = 0.0020;
    Mat3 Rb = directionCosines({0, 0, 0},
                               {L * std::sin(t2), 0.0, L * std::cos(t2)});
    checkR(Rb, "near-vert outside band");
  }

  // Pathological fallback (@design 2026-07-20): member parallel to global +X
  // AND a caller-supplied refVector also parallel to +X. The hardcoded-+X
  // fallback used to collapse y_tmp to ~0 and throw; the least-aligned-axis
  // rule must instead build a valid, right-handed, orthonormal triad.
  {
    double refX[3] = {1.0, 0.0, 0.0};
    Mat3 R = directionCosines({0, 0, 0}, {1000, 0, 0}, refX);
    checkR(R, "+X member, +X ref (least-aligned fallback)");
    check_near(R[0][0], 1.0, 1e-12, "+X refX: e_x = global +X");
  }

  // Re-confirm the common case is unchanged: vertical (+Z) member, default
  // reference must still yield an orthonormal right-handed triad with e_y=+X.
  {
    Mat3 R = directionCosines({0, 0, 0}, {0, 0, 1000});
    checkR(R, "vertical +Z default (post-fix)");
    check_near(R[1][0], 1.0, 1e-12, "vertical default: e_y = global +X");
  }

  return finish("test_transform");
}
