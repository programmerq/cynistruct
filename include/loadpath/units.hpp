#ifndef LOADPATH_UNITS_HPP
#define LOADPATH_UNITS_HPP

// units.hpp — the units contract for the load-path solver (matrix structural
// analysis) solver.
//
// @design 2026-07-20 — single, consistent unit system, taken verbatim from the
// locked beam formulation spec §6 ("Sign & units contract"). Every quantity in
// the solver is a plain `double` in these units; there is no runtime unit
// checking, so the contract below is the whole enforcement mechanism. Keep it.
//
//   | Quantity                         | Unit                         |
//   |----------------------------------|------------------------------|
//   | Force                            | N                            |
//   | Length                           | mm                           |
//   | Modulus E, G, stress             | MPa = N/mm^2                 |
//   | Area A                           | mm^2                         |
//   | Second moments Iy, Iz, torsion J | mm^4                         |
//   | Translation                      | mm                           |
//   | Rotation / twist / angle         | radian (dimensionless)       |
//   | Moment / torque                  | N.mm                         |
//   | Roll angle beta                  | radian                       |
//
// Dimensional consistency of each stiffness block (spec §6):
//   Axial   EA/L      : (N/mm^2)(mm^2)/mm   = N/mm     (force / translation)
//   Torsion GJ/L      : (N/mm^2)(mm^4)/mm   = N.mm/rad (moment / twist)
//   Bending 12EI/L^3  : (N/mm^2)(mm^4)/mm^3 = N/mm     (force / translation)
//   Bending 6EI/L^2   : (N/mm^2)(mm^4)/mm^2 = N        (coupling: moment/transl
//                                                       or force/rotation)
//   Bending 4EI/L,2EI/L: (N/mm^2)(mm^4)/mm  = N.mm/rad (moment / rotation)
//
// Angles are radians everywhere — never convert to degrees inside the element.
//
// MASS extends the same consistent system (added 2026-07-20 for the inertial /
// crash-analog load cases). The mass unit is the TONNE (1000 kg), which makes
// F = m a exact in N-mm-s:
//     1 tonne * 1 mm/s^2 = 1 N            (verified: 1000 kg * 0.001 m/s^2 = 1 N)
//   | Mass       | tonne (1000 kg)        |
//   | Density    | tonne/mm^3             |  (2700 kg/m^3 = 2.700e-9 tonne/mm^3)
//   | Accel      | mm/s^2                 |
//   | Gravity g0 | 9810 mm/s^2           |  (9.81 m/s^2)
// So a g-field of magnitude g_mag [in g] gives a nodal force
//     F[N] = m[tonne] * (g_mag * g0)[mm/s^2].
// Human-friendly YAML masses are given in kg and converted at parse
// (kg -> tonne = * kg_to_tonne); alloy densities are stored in tonne/mm^3.

namespace loadpath {
namespace units {

// Documented reference magnitudes (not conversions — the solver already works
// in the base units below; these exist so calling code can be explicit).
constexpr double N   = 1.0;   // force
constexpr double mm  = 1.0;   // length
constexpr double MPa = 1.0;   // N/mm^2, modulus & stress
constexpr double rad = 1.0;   // angle (dimensionless)

// Mass-system constants (the N-mm-MPa-tonne-s contract above).
constexpr double tonne       = 1.0;      // base mass unit
constexpr double kg_to_tonne = 1.0e-3;   // multiply kg by this to get tonne
constexpr double g0          = 9810.0;   // standard gravity, mm/s^2 (9.81 m/s^2)

// pi, spelled out: M_PI is POSIX, not standard C++17, and MSVC's <cmath> hides
// it unless _USE_MATH_DEFINES is set before the first include.
constexpr double pi = 3.14159265358979323846;

// Shear modulus from Young's modulus and Poisson's ratio (isotropic):
//   G = E / (2 (1 + nu))                                   [spec §6]
inline double shear_modulus(double E, double nu) {
  return E / (2.0 * (1.0 + nu));
}

}  // namespace units
}  // namespace loadpath

#endif  // LOADPATH_UNITS_HPP
