# Scenario and crash-analog load cases

`@design 2026-07-20 claude` — companion to `formulation.md` (the beam math) and
`loadcases.hpp`/`scenario_cases.hpp` (the code). This document defines the
mass-driven load cases added on top of the three classic stiffness cases
(bending / torsion / point), the equivalent-static formulation each uses, its
default magnitude and real-world basis, and — most important — **which cases are
a faithful quasi-static representation and which are elastic-analog-only.**

## Read this first: the honesty ladder

Every case here turns a **mass distribution** and an **acceleration field** into
equivalent-static **nodal and member loads** and solves the *same linear-elastic* frame the
stiffness cases use. That buys a **load path** — where force flows and which
members carry it — and nothing more. In particular **none of these is a crash
simulation.** There is no plasticity, no material failure, no energy absorption,
no contact, no large-deflection (geometric) nonlinearity, and no time-domain
pulse anywhere in this solver.

| Case | What it represents | Fidelity |
|---|---|---|
| `accel` / `brake` / `corner` / `bump` | Steady vehicle inertial loading | **Faithful equivalent-static** within the linear-elastic regime |
| `frontal` | Frontal barrier impact | **Elastic-analog ONLY** — shows where elastic load funnels, not crash outcome |
| `roofcrush` | FMVSS 216a roof strength | **Quasi-static load path is meaningful**; plastic crush / true SWR is NOT captured |

## The mass model (`mass_model.hpp`)

Two mass sources are summed into one **lumped diagonal nodal-mass vector** (no
consistent mass matrix, no eigenproblem — a lumped mass is all an equivalent-
static g-field needs):

1. **Explicit point masses** — `masses:` in the model YAML, `{node, mass_kg,
   label}`. Battery pack, occupants, powertrain, wheels. Human-friendly **kg** in
   the file, converted to **tonne** at parse.
2. **Structural self-weight** — each member's `density × A × L`, booked **half to
   each end node** in the mass totals. Density rides on the material
   (`density_tonne_mm3`, or `density_kg_m3` auto-converted).

The lumped vector is the bookkeeping. Under a g-field, point masses load as
nodal forces, but each member's self-weight loads as a uniform span load
`w = density × A × a` along the member (`selfWeightMemberLoads`), so the
consistent `±qL²/12` end moments reach the frame. On a pin-ended bar the two are
identical; on a cantilever the half-and-half lump would overstate the tip
deflection by 4/3 (`test_mass_model` (5) and (6)).

### Units — the N·mm·MPa·**tonne**·s system

The solver's consistent unit system (`units.hpp`) is extended with mass in
**tonne** so that `F = m·a` is exact:

```
1 tonne × 1 mm/s²  =  1 N            (1000 kg × 0.001 m/s² = 1 N)  ✓
g0 = 9.81 m/s²     =  9810 mm/s²
density: 2700 kg/m³ = 2.700e-9 tonne/mm³
```

A g-field of magnitude `g_mag` (in g) gives each point mass a nodal force
`F_i [N] = m_i [tonne] × (g_mag × 9810) [mm/s²]` in the field's unit direction,
and each member a span load of `density × A × g_mag × 9810` N/mm.

Frame (`model.hpp`): **X** fore/aft **(+ rearward, so forward = −X)**, **Y** +right,
**Z** +up, mm.

## Inertial g-field cases — `accel` / `brake` / `corner` / `bump`

**Formulation.** For each case, a uniform acceleration field of magnitude
`g_mag·g0` and unit direction **d** produces the d'Alembert (felt) inertial force
`F_i = m_i · g_mag · g0 · d` at every point-mass node, plus member self-weight as span loads. The four **tire-patch**
(floor-corner) nodes are pinned in translation (rotations free); the reaction sum
equals the total inertial force by global equilibrium (verified in all six wrench
components in `test_scenario_cases`).

| Case | Direction **d** | Default | Meaning |
|---|---|---|---|
| `accel` | +X (rearward) | 1.0 g | Car accelerating forward throws masses rearward |
| `brake` | −X (forward) | 1.0 g | Braking throws masses forward |
| `corner` | +Y (outboard) | 1.0 g | Lateral cornering load |
| `bump`  | +Z (up) | 2.0 g | Vertical bump / pothole (2 g is a common chassis design point) |

`--g <mag>` overrides the magnitude. Reported: total inertial force, peak nodal
deflection, the per-member load path, and the reaction sum (which **must** equal
the total inertial force — an equilibrium check, not an accuracy claim).

**Fidelity.** Faithful *equivalent-static* representation of steady vehicle
acceleration; the elastic load path is meaningful as long as the frame stays
linear (small deflection, no yield). 1 g steady is real; a *transient* bump is
larger and dynamic — the 2 g is a static design proxy, not a measured pulse.

## Frontal crash **analog** — `frontal`

**Formulation.** A longitudinal equivalent-static deceleration field, default
**~30 g** in the **−X (forward)** direction, applied to the masses, **reacted at
the front barrier**: the front sills are pinned in all translations and the rear
sills hold vertical only (to arrest pitch without reacting the longitudinal
load). The whole mass's forward inertia then **funnels into the front rails**,
which go into compression — that front-rail load path is the object of interest.

> **Reaction placement (design note).** The brief framed this as "reacted at the
> rear". A longitudinal load concentrates in whichever end carries the support:
> reacting at the rear would cantilever the masses off the rear axle and *starve*
> the front rails, the opposite of "load funnels into the front rails". A frontal
> **barrier** impact is physically reacted **at the front** (the wall), so we
> react at the front sills; that is the only configuration in which the front
> rails are the dominant load path (asserted in `test_scenario_cases`).

**Default magnitude basis.** US NCAP / FMVSS 208 frontal is a **~35 mph
(56 km/h)** rigid-barrier test; the occupant-compartment deceleration pulse peaks
on the order of **~30–40 g**. We take **30 g** as a round equivalent-static
magnitude. `--g <mag>` overrides.

**Fidelity — ELASTIC LOAD PATH ONLY (loud caveat).** This is **not** a crash
simulation. It is a linear-elastic, small-deflection, equivalent-static field. It
shows **where elastic load goes** (design comparison of front-rail load paths),
**not** crush, intrusion, deceleration, energy absorption, or survivability — all
of which require nonlinear/explicit dynamic FE and physical testing.

**The demo deck's centreline battery is a topology, not a design.** Routing a
battery down the centreline so it sits inboard of the frontal crush zone is a
common electric-vehicle layout, and the demo deck uses it because it puts mass
somewhere structurally interesting. Nothing about that deck's masses or sections
is taken from a real vehicle, and nothing here says anything about any real
vehicle's crash performance.

## Roof-crush **analog** (FMVSS 216a) — `roofcrush`

**Formulation.** A quasi-static **platen** load on the **front roof-rail /
A-pillar-top** nodes, at the standard platen orientation: **5° pitch nose-down**
about the lateral (Y) axis and **25° roll outboard** about the longitudinal (X)
axis. Starting from straight-down and applying roll-then-pitch gives the exact
unit platen normal

```
n = ( −sin(pitch)·cos(roll),  sin(roll),  −cos(pitch)·cos(roll) )
  = ( −0.0790,  0.4226,  −0.9029 )     for pitch 5°, roll 25°
```

The platen magnitude is **SWR × vehicle weight**, where the vehicle weight is the
model's **own computed** total mass × g0 (point masses + member self-weight), and
the strength-to-weight ratio **SWR defaults to 3.0** (FMVSS 216a). `--swr <v>`
overrides. The four sills are fully clamped (the rigid test buck); the platen
force resists down the A-pillars / B-pillars into the rockers.

Reported: peak roof-node deflection, the resisting load path down the pillars, an
elastic **stiffness** (N/mm), and the initial elastic **strength-to-weight
slope** = `(F/W)/δ` [per mm] — how much SWR the *linear* model accrues per mm of
platen travel.

**Fidelity.** FMVSS 216 **is** a quasi-static test, so the **elastic load path**
down the pillars/rockers is meaningful and useful for design comparison. But we
do **not** capture the **plastic crush** or the **true SWR** — 216a's real metric
is the peak force over **≤127 mm (5 in)** of platen travel *including* plastic
collapse, which needs nonlinear analysis and a physical test. Our SWR-slope is an
**elastic** slope only.

**Which standard.** FMVSS **216a** requires SWR 3.0 for unibody vehicles under
4536 kg; the earlier FMVSS **216** required SWR 1.5. The default here is 3.0.
Run `--swr 1.5` to work against the older requirement, or pass whatever number
the regime you care about specifies — the solver has no opinion.

## Summary of defaults

| Case | Field / load | Default | Override | Faithful? |
|---|---|---|---|---|
| `accel` | +X inertial | 1.0 g | `--g` | equivalent-static ✓ |
| `brake` | −X inertial | 1.0 g | `--g` | equivalent-static ✓ |
| `corner` | +Y inertial | 1.0 g | `--g` | equivalent-static ✓ |
| `bump` | +Z inertial | 2.0 g | `--g` | equivalent-static (static proxy) |
| `frontal` | −X inertial, front-reacted | 30 g | `--g` | **elastic-analog only** |
| `roofcrush` | 5°/25° platen, SWR·W | SWR 3.0 | `--swr` | quasi-static load path; **no plastic crush** |
