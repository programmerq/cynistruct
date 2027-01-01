# cynistruct

A dependency-free **matrix structural analysis** (direct-stiffness) solver for
3D space frames, in C++17 with nothing but the standard library. Give it a frame
of beam-column members, loads and supports; it solves for displacements and
reactions and recovers the per-member internal forces — the **load path** — so
you can see how force flows through a structure and screen members against
material strength.

It also runs a **model-completeness pass**: is this model well-posed,
legitimately floating, under-constrained, or a mechanism? — answered against the
same stiffness matrix the solver factors, and localised to a real
`{node, degree of freedom}`.

## What it has been checked against

Seven answers published by other people, before this code existed, are asserted
by `tests/test_validation_reference_cases.cpp`:

| Reference | Case | Worst relative difference |
|---|---|---|
| Code_Aster *Manuel de Validation* V3.01 | SSLL110, self-weight U-frame | 1.5e-16 |
| CSI SAP2000 verification examples | 1-008, partial end fixity | 6.9e-16 |
| Ansys Mechanical APDL VM | VM217, portal frame (Hoff 1956) | 2.6e-11 |
| Code_Aster V3.01 + V3.90.001 | SSLL14, gable bent, 5 load cases, 24 quantities | 4.6e-6 |
| Code_Aster V3.01 | SSLL11, pin-jointed truss | 8.8e-5 |
| CSI SAP2000 | 1-018, rigid bent, bending / shear / axial isolated | 6.0e-4 |
| SOFiSTiK VERiFiCATiON | BE1, 13-bar truss | 3.8e-4 |

Two of those rows are more interesting than their numbers:

- **CSI 1-008 is reproduced term by term**, not just in total. Its published tip
  deflection of 0.8036 in decomposes into beam bending 0.4608, beam shear 0.0048,
  moment-spring rotation 0.2880 and shear-spring translation 0.0500. All four
  match individually, so the total is not a lucky sum of compensating errors.
- **SSLL11's residual belongs to the reference, not the solver.** A from-scratch
  2-D truss solver written separately, and the unit-load method applied to the
  recovered member forces, both agree with cynistruct to 1.2e-15, while
  Code_Aster's own published value sits further from the analytic answer than
  ours does.

Full write-up, including an error found in EDF's published `u_z` for one SSLL14
load case (caught by the note's own internal additivity), and the seven
deliberate mutations injected to prove the test can actually fail:
[`docs/validation_reference_cases.md`](docs/validation_reference_cases.md).

### Against structures that were built and tested

`models/published/` rebuilds thirteen published structures. Eleven were load tested,
and `tests/test_published_structures.cpp` compares each with the printed result:

| Structure | Against the authors' model | Against their measurement |
|---|---|---|
| NASA CR-4461, four ten-bay trusses | within 0.5%, one at 1.7% | bending 2 to 12% too stiff; twist 7.5% mean error |
| NASA TM-4371, eight-bay truss | 1 to 6% stiffer | 1 to 6% too stiff |
| the same truss, its first six natural frequencies | within 2% | within 2.5% |
| NACA TN 872 / 953, riveted monocoque box in torsion, skin as crossed diagonals | within 1.1% | 10% too stiff |
| NACA TN 2414, box stiffened by posts, buckling in bending | 5% above | 7% above |
| NACA TN 856, stringer panels, sheet buckling in compression | 18% below | inside the spread of three tests |
| NASA TP-3007, six graphite-epoxy laminates in compression | buckling within 3.3%; stiffness exact | buckling 5% below to 13% above, mean 4% above; with a 3 in hole, mean 2% above |
| NASA TP-1081, carbon-epoxy strips pulled at seven angles to the fibres | none given | breaking stress 18% below to 11% above, mean 5% below |
| NACA TN 2637, eight sandwich plates in compression | 0.5 to 4% above | within 8%, mean 2% above |
| NACA TN 2581, ten sandwich plates under pressure | deflection 0.5 to 2.4% less | within 11%, mean 1.5% less |
| the TN 872 box, skin as sheet | skin shear stress within 2% | within 1%; 7% too soft without its end covers |

The box is the nearest thing found to a unibody test article. It is an aircraft
part; no car body with published geometry and a measured stiffness turned up.
Sources, assumptions and blind spots:
[`docs/published_structures.md`](docs/published_structures.md).

## The limitation that matters most

**This solver is verified, not validated.**

The seven textbook cases check the mathematics. The measured ones are bolted
struts in almost pure axial load, aircraft boxes, and flat panels. **No welded frame and no
vehicle has been compared with a measurement**, so nothing here says how well a
model of one will match the real thing.

The nearest candidate found was a Formula Student torsion rig with published
measured stiffness (Padova, Nardin 2015); it publishes the measurement and
withholds the frame geometry, so it cannot be reproduced. If you have a welded
frame with **both** published geometry and a measured stiffness, that is
the single most valuable thing you could contribute — see
[`docs/TODO.md`](docs/TODO.md).

A second limitation, related: joint compliance is usually what dominates a real
frame's global stiffness, and the joint rates shipped here are engineering
defaults, not measurements. Read
[`docs/joint_springs.md`](docs/joint_springs.md) §2.5 before quoting a stiffness
number.

## Build and run

No dependencies beyond a C++17 compiler and CMake.

```bash
make build                 # configure + build (CMake + CTest), -Wall -Wextra
make test                  # build + run the whole suite (51 tests, about half a minute)
make test ARGS=<regex>     # focused, e.g. make test ARGS=validation

# solve a model for one load case -> <prefix>.txt/.json/.html + a stdout summary
./build/loadpath models/2door_generic.yaml --case bending --out /tmp/bending

# regenerate the demo deck reproducibly
./build/loadpath --gen-2door models/2door_generic.yaml

# model-completeness diagnostics
./build/loadpath --diagnose models/2door_generic.yaml                 # bare deck
./build/loadpath --diagnose --case bending models/2door_generic.yaml  # with a case
```

Stiffness cases: `bending` (vertical stiffness, N/mm), `torsion` (N·m/deg),
`point` (jacking/anchor point load, N/mm); `--load N` overrides.

`--joints rigid|weld_bond` overrides every member's end-joint compliance
(default: whatever the model specifies, else rigid). `weld_bond` is softer than
`rigid`, so it reports a lower stiffness — the demo deck's bending case drops
from ~339 N/mm to ~272 N/mm. The reports label the joint class in effect.

Mass-driven cases (see
[`docs/scenario_load_cases.md`](docs/scenario_load_cases.md)): `accel`, `brake`,
`corner`, `bump` (inertial g-field, `--g <mag>`), `frontal` (`--g`, default
~30 g), `roofcrush` (platen analog, `--swr <v>`, default 3.0). **These are
load-path probes, not crash simulations** — there is no plasticity, no failure,
no contact, no time domain anywhere in this solver. The doc states, per case,
which are faithful quasi-static and which are elastic analogs only.

### Buckling

```bash
./build/loadpath --buckling models/tube_frame.yaml --case bending
```

prints the factors on the load at which the whole structure buckles, lowest
first, and what moves in each. `--combination <id>` or the deck's own loads work
too, and `--modes n` asks for more. It finds members bowing between their joints,
frames swaying and sheets rippling, together (`include/loadpath/buckling.hpp`).

- It is linear and assumes a perfect structure, so a real one buckles at or below
  the factor.
- Sheets read high on a coarse mesh. It says `MESH TOO COARSE` when a panel with
  fewer than 8 elements across should buckle first. Refine until the factor settles.
- A beam in bending is not checked for toppling sideways. Tubes rarely do; deep
  open sections can.

### Natural frequencies

```bash
./build/loadpath --frequencies models/tube_frame.yaml
```

prints the lowest natural frequencies in Hz, how much of the structure's mass moves in
each, and what moves most. It uses the
deck's supports, or none: a free structure is fine, as most bodies are tested that
way. Loads are ignored. Materials need `density_kg_m3`, and point `masses:` count
(`include/loadpath/frequencies.hpp`).

- **Large flat sheets drum at low frequencies and fill the list.** Add `--no-drumming` to
  find the structure's own bending and twisting. Each panel then carries its mass at its
  corners and still stiffens the structure, but has nothing of its own to vibrate. It is
  an idealisation: in the real thing a panel drumming near a body mode splits it.
- A panel corner that nothing holds flat can still drum, and it says so. Give one panel
  to each stretch of sheet between real supports.
- A mode with a small share of the mass moving is one part flapping, not the whole. The
  reverse is not certain: many alike panels drumming together move a lot of it.
- There is no damping, and tension does not raise a frequency.

### Naming where a case acts

A named case needs to know which nodes are the axles, the mid-span and so on.
Left alone, it guesses them from the model's extents, which only works on a
frame that ends at its axles and has a flat floor. Name them in the deck
instead:

```yaml
case_points:
  front_left: axleF_BL      # also front_right, rear_left, rear_right
  mid_left: seat_BL         # and mid_right (bending); jack (point)
  roof_left: hoop_HL        # and roof_right (roofcrush)
```

A deck that names any point must name every point the case needs.

A case refuses to answer, with the reason, when its points collapse onto one
node, the structure is a mechanism or close to one (pivot ratio above Nastran's
MAXRATIO, 1e7), the reactions do not balance the load, or nothing moved. It also
refuses a deck that carries its own supports or loads: run those with `--solve`,
which applies the same result checks. `--diagnose` still describes a structure a
case would refuse, unless the factorisation itself fails
(`include/loadpath/case_checks.hpp`).

Outputs: a human `.txt` report, a machine-readable `.json`, and a self-contained
`.html` with SVG views coloured by load path (`reports/` holds committed
examples).

## Units contract (N, mm, MPa, rad)

One consistent system, no runtime unit checking — the contract is the
enforcement (`include/loadpath/units.hpp`, `docs/formulation.md` §6):

| Quantity | Unit |
|---|---|
| Force | N |
| Length / translation | mm |
| Modulus E, G, stress | MPa (= N/mm²) |
| Area A | mm² |
| Second moments Iy, Iz, torsion J | mm⁴ |
| Rotation / twist / angle | radian |
| Moment / torque | N·mm |
| Mass | **tonne** (1000 kg) |
| Density | tonne/mm³ |
| Acceleration / gravity | mm/s² (g0 = 9810) |

`G` defaults to `E / (2(1+ν))` when not supplied. Mass is tonne so `F = m·a` is
exact (`1 tonne × 1 mm/s² = 1 N`); YAML masses are given in kg and converted at
parse.

## Input schema

Parsed by the built-in YAML-subset reader
(`include/loadpath/yaml_lite.hpp`) — block maps and sequences, inline flow
`{}`/`[]`, `#` comments, typed scalars.

```yaml
units: {force: N, length: mm, stress: MPa}   # asserted; error if mismatched
materials:
  - {id: 6063-t6, E_MPa: 68000, poisson: 0.33, G_MPa: 25600, yield_MPa: 214}
sections:
  - {id: rail, A_mm2: 684, Iy_mm4: 2.0e5, Iz_mm4: 3.2e5, J_mm4: 3.8e5}
  - {id: tube, shape: round_tube, D_mm: 38, t_mm: 2}   # or give a shape
    # Asy_mm2 / Asz_mm2 optional -> Timoshenko shear; omitted = Euler-Bernoulli
nodes:
  - {id: FL, x: 700, y: -700, z: 0}          # mm
joints: weld_bond                            # OPTIONAL default class for all
                                             # members (rigid | weld_bond)
members:
  - {id: railL, from: FL, to: ML, section: rail, material: 6063-t6}
    # roll_deg optional (orientation about the member axis)
    # joint optional (per-member override of the default)
    # section_end optional -> tapered from `section` at `from` to section_end
    #   at `to`; taper_iy / taper_iz: linear | parabolic | cubic
supports:
  - {node: FL, fix: [true, true, true, false, false, false]}   # [ux,uy,uz,rx,ry,rz]
  - {node: RL, prescribed: {uz: -1.5}}       # support settlement (optional form)
loads:
  - {node: ML, Fx: 0, Fy: 0, Fz: -3000, Mx: 0, My: 0, Mz: 0, case: dead}  # N, N·mm
member_loads:                                  # distributed span loads
  - {member: rocker_L, wz: -0.42}              # N/mm, global direction
  - {member: rail_R, wy: -0.31, frame: local}  # along the member's own local y
  - {member: rail_R, a: 100, b: 600, wz: -0.2, wz2: -0.5, case: live}
                                               # partial span, trapezoidal
member_strains:                                # initial strain / temperature
  - {member: rail_R, dT: 40, kappa_z: 1.0e-6}  # K (x alpha_per_K), 1/mm
combinations:                                  # solve with --combination ULS
  - {id: ULS, factors: {dead: 1.35, live: 1.5}}
```

`member_loads` intensity is **per unit member length**, so an inclined member
under a global-direction load picks up `w × its own length`, not `w × its
projection`. `frame: local` reads `wx/wy/wz` along the member's local axes;
`global` (the default) reads them along global X/Y/Z. `a`/`b` (mm from the
`from` node) bound a partial span; any of `wx2/wy2/wz2` makes the load
trapezoidal, from `wx/wy/wz` at `a` to `wx2/wy2/wz2` at `b`
(`include/loadpath/span_load.hpp`). Every load, span load and strain takes an
optional `case:`; a combination multiplies each case it names by its factor and
leaves the rest out (`include/loadpath/combinations.hpp`).

Ids may be strings or ints; cross-references resolve by label. `Iy`↔`Iz`
association: deflection in local y bends the section about z → uses **Iz**;
deflection in z bends about y → uses **Iy** (`docs/formulation.md` §1.4).

### Section shapes and stress

Give a section as a shape and its `A`, `Iy`, `Iz` and `J` are worked out:

| `shape:` | Dimensions (mm) |
|---|---|
| `round_tube`, `round_bar` | `D_mm`, and `t_mm` for the tube |
| `rect_tube` | `h_mm`, `b_mm`, `t_mm`; optional corner radii `r_mm` (outer), `r_in_mm` (inner) |
| `rect_bar` | `h_mm`, `b_mm` |
| `thin_wall` | `points_mm: [[y, z], ...]` along the wall centreline, `t_mm`, `closed: true` for one closed cell |

`h` runs along local y, which is the up side of any member that is not vertical.
To try one without a deck:

```bash
./build/loadpath --section "{shape: rect_tube, h_mm: 60, b_mm: 40, t_mm: 3}"
```

With a shape, every report also gives the member's peak stress from axial force,
bending both ways and torsion together, as a von Mises value and a share of
yield. Members whose section is bare numbers report `null`, as do tapered ones.

**It screens for yielding only.** Buckling, welds, holes, shear from bending and
warping of open sections are not checked, so a low share of yield does not mean
a member is strong enough (`include/loadpath/member_stress.hpp`).

### Sheet metal

A sheet is a panel between four nodes, meshed for you:

```yaml
panels:
  - {id: floor, corners: [a, b, c, d], mesh: [8, 4], t_mm: 1.2, material: steel}
shell_loads:
  - {panel: floor, pressure: 0.002}          # MPa along the normal; or wx/wy/wz
members:
  - {id: rib, from: a, to: b, section: hat, material: steel, offset_mm: [0, 0, -15]}
```

- `mesh` is the number of elements along a-b and along a-d.
- Panels that share two corners are joined all along that edge.
- A member between two corners of a meshed edge is split to follow it.
  `offset_mm` sets it off the sheet on rigid links.
- Single four-node elements can be given under `shells:`.
- Reports give each element's forces, moments and peak von Mises stress.

Three things to know (`include/loadpath/shell_element.hpp`,
`include/loadpath/panel_mesh.hpp`):

- **The solve does not know about buckling.** Once thin sheet buckles, the real
  thing is softer. Reports estimate the load that buckles each panel, and past
  it they say `SHEET BUCKLED` and that the stiffness is an upper bound. The
  estimate treats each panel as simply supported on all four edges and names any
  edge nothing holds. `bay_mm: [along a-b, along a-d]` gives the distance between
  real supports where the model leaves some out. Loose `shells:` are not checked.
- **Do not end a beam at one node of a sheet if it carries a moment in the
  sheet's plane.** That joint has no size and softens without limit as the mesh
  is refined. Run the beam into the sheet through several nodes.
- Keep element corners near 90 degrees. Tapered ones are far too stiff when bent
  in their own plane.

### Laminates and sandwich panels

A panel or shell can be made of bonded layers instead of one sheet:

```yaml
materials:
  - {id: tape, E1_MPa: 130000, E2_MPa: 9000, poisson12: 0.3, G12_MPa: 5000, G13_MPa: 5000, G23_MPa: 3000}
  - {id: foam, E_MPa: 50, poisson: 0.3}
laminates:
  - {id: skin, plies: [{material: tape, t_mm: 0.125, angle_deg: 45}, {material: tape, t_mm: 0.125, angle_deg: -45}, {material: foam, t_mm: 5}], symmetric: true}
panels:
  - {id: floor, corners: [a, b, c, d], mesh: [8, 4], laminate: skin, direction: [1, 0, 0]}
```

- Layers run from the face the normal points away from. `symmetric: true` adds the
  mirror image, so the core above is 10 mm; `repeat: n` stacks the list first.
- `direction` is the 0 degrees, laid flat on the sheet. Without it, it is a to b.
- Any material can be a layer. One with a grain needs all six constants.
- Reports give the largest stress in each layer, along and across its fibres.
- Give a layer's material its five strengths and reports say how many times the load
  the first layer fails at, and how: `Xt_MPa` and `Xc_MPa` pulled and pressed along the
  fibres, `Yt_MPa` and `Yc_MPa` across them, `S12_MPa` in shear, all positive. They must
  come from tests of the material as made (`include/loadpath/layer_failure.hpp`).

**First failure is not the laminate's strength.** It may carry more after a layer cracks,
or less at a hole or a joint. Peel, core crushing and face wrinkling are not looked at. The per-panel buckling estimate skips
laminates, so use `--buckling` (`include/loadpath/laminate.hpp`).

**A very soft middle layer needs more care.** In laminated glass the buckling load of a single
layered sheet drops with every finer mesh and means nothing. Model each ply as its own sheet
there, as `experiments/windshield_frame.py` does.

### Member-end joint springs (`joint:`)

Each member end can carry 6-DOF linear joint springs. A member with no `joint:`
is fully rigid — the base 12×12 element, byte-identical — so existing models are
unchanged. Forms:

```yaml
members:
  - {id: m, from: A, to: B, section: s, material: al, joint: weld_bond}  # named class
  - {id: n, from: B, to: C, section: s, material: al,
     joint: {ka: 8.2e5, krz: 3.3e8}}                     # symmetric explicit rates
  - {id: p, from: C, to: D, section: s, material: al,
     joint: {end1: {ka: 8.2e5}, end2: {krz: 3.3e8}}}     # per-end explicit rates
```

Rates by DOF (local frame): `ka` axial, `ksy`/`ksz` shear [N/mm]; `krx` torsion,
`kry`/`krz` bending [N·mm/rad]. An omitted DOF is **rigid**; a rate of `0` is a
full **release** (hinge). An end may instead carry a coupled 6×6 spring
`block: [[...] x6]` (symmetric, positive semi-definite, local frame), the form a
condensed detailed joint model produces (`docs/joint_springs.md` §1.4). All six are sprung, a finite spring may sit on a
shear-flexible (Timoshenko) member, and a span load on a sprung member gets the
modified fixed-end forces that combination implies.

The condensation is exact algebra and rigid-limit exact, and it reproduces the
published Monforton–Wu end-fixity closed form to 1e-12 wherever that form
applies. The *rates* are a different matter: see
[`docs/joint_springs.md`](docs/joint_springs.md).

A named class also resolves **data-driven** from
[`data/joints.yaml`](data/joints.yaml) (`rigid`, `weld_bond`, and the component
classes `adhesive_only` / `spot_weld_only` / `rivet_only` that make the parallel
decomposition visible) via `--joints-lib data/joints.yaml`; absent a library the
built-in rates in `joint.hpp` are the fallback, and a test asserts the two agree.

## Model-completeness diagnostics

`loadpath --diagnose <model.yaml> [--case <case>]` returns a `{node, DOF}`
-localised verdict — `well_posed`, `floating_ok`, `under_constrained`,
`mechanism` or `indefinite` — plus a text and JSON report.

- **B1 — factorisation singularity.** A non-throwing LDLᵀ records every pivot's
  value, sign and Nastran-MAXRATIO diagonal ratio, mapped to the real DOF. A
  *soft* mechanism surfaces as a huge ratio even when nothing is exactly zero.
- **B2 — rigid-body vs mechanism.** A dependency-free cyclic Jacobi eigensolver
  extracts the null space of the free block the solve factors, on supports or
  not; projecting onto the analytic rigid-body generators of each connected body
  splits it into rigid motions the supports leave free and **mechanisms** (a
  missing member, an unintended hinge). A frame standing on its supports with a
  hinge reads `mechanism`; one on too few supports reads `under_constrained`. A
  second body counts as six more rigid-body modes and is named in a
  `disconnected_bodies` finding. Mode counts stay at a `-1` sentinel only when
  B2 is not entered (`"modes_computed": false` in the JSON).
- **B3 — zero-stiffness DOF scan.** A DOF no member stiffens is reported by node
  and direction.
- **B4 — load on a floppy DOF.** A load applied to a zero-stiffness or
  rank-deficient DOF is flagged. Non-fatal; this is the silent-load-loss guard.
- **B5 — post-solve residual.** `ε = |uᵀr|/|uᵀf|`, the backstop for
  ill-conditioning the pivot thresholds let through.

Every threshold is either a multiple of the computed `scale = max|Kᵢᵢ|` — never
an absolute literal — or a comparison against an already-dimensionless quantity.
The 1e7 MAXRATIO and 1e-6 ε anchors match Nastran and Femap practice. Scope and
the four honest limitations are in
[`docs/validation.md`](docs/validation.md#model-completeness-diagnostics).

## Archetype library

The solver core carries **no application-domain vocabulary**. A structure enters
as an ordinary deck. An **archetype** is a structure family expressed as one such
deck, and adding one requires **zero solver change** — a property a test guards.
See [`models/archetypes/README.md`](models/archetypes/README.md).

A deck may carry three **solver-ignored** hooks (`archetype:`, `role:`, `tags:`)
for downstream tooling. The numeric solve never reads them, so a tagged deck
solves byte-identically to an untagged one — enforced by `test_vehicle_agnostic`.

## Licence

**Apache-2.0.** See [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), and
[`docs/licence.md`](docs/licence.md) for why Apache-2.0 rather than MIT — the
argument turns entirely on the patent grant for *inbound contributions*.

**Contributions and corrections are wanted.** The citation standard, the rule
that a new check must be demonstrated failing, and the licence constraint on
adding benchmark material are in
[`CONTRIBUTING.md`](CONTRIBUTING.md). If you find a wrong number here, that is
the most useful thing you can send.

## Where things are

| Path | What |
|---|---|
| `include/loadpath/units.hpp` | units contract |
| `include/loadpath/linalg.hpp` | dense Matrix/Vector + LDLᵀ (diagnostics) |
| `include/loadpath/skyline.hpp` | skyline LDLᵀ + reverse Cuthill-McKee order (the solve) |
| `include/loadpath/model.hpp` | Node/Section/Material/Member/BC/Load/Model structs |
| `include/loadpath/beam_element.hpp` | 12×12 element, transform, end-force recovery |
| `include/loadpath/span_load.hpp` | distributed span loads → consistent nodal loads |
| `include/loadpath/member_strain.hpp` | initial strain, temperature, curvature loads |
| `include/loadpath/tapered.hpp` | tapered-member stiffness and load vectors |
| `include/loadpath/combinations.hpp` | load cases and factored combinations |
| `include/loadpath/support_frame.hpp` | skew and inclined supports |
| `include/loadpath/joint.hpp` | 6-DOF end-joint spring data + weld-bond rate formulas |
| `include/loadpath/joint_condensation.hpp` | end-spring static condensation (rigid-limit exact) |
| `include/loadpath/joint_library.hpp` | joint-class library loader (`data/joints.yaml`) |
| `include/loadpath/joint_payoff.hpp` | rigid-vs-weld_bond comparison + sensitivity sweep |
| `include/loadpath/assembly.hpp` | global assembly + DOF map |
| `include/loadpath/solver.hpp` | partitioned direct-stiffness solve |
| `include/loadpath/eigensolver.hpp` | cyclic Jacobi symmetric eigensolver |
| `include/loadpath/diagnostics.hpp` | model-completeness diagnostics B1–B5 |
| `include/loadpath/yaml_lite.hpp` | dependency-free YAML-subset parser |
| `include/loadpath/model_io.hpp` | model YAML load + serialise |
| `include/loadpath/report.hpp` | text + JSON reports; equilibrium wrench |
| `include/loadpath/frame_gen.hpp` | the generic 2-door demo frame generator |
| `include/loadpath/mass_model.hpp` | lumped nodal-mass model |
| `include/loadpath/loadcases.hpp` | bending / torsion / point cases |
| `include/loadpath/scenario_cases.hpp` | inertial g-field + frontal / roof-crush analogs |
| `include/loadpath/svg_view.hpp`, `standalone_svg.hpp` | HTML and SVG output |
| `src/main.cpp` | thin CLI |
| `data/alloys.yaml` | cited alloy properties |
| `data/joints.yaml` | joint-class library, provenance-tagged per DOF |
| `include/loadpath/section_shape.hpp` | section dimensions → stiffness properties and stress factors |
| `include/loadpath/member_stress.hpp` | peak axial + bending + torsion stress in a member |
| `include/loadpath/shell_element.hpp` | four-node shell for sheet metal |
| `include/loadpath/laminate.hpp` | bonded layers → the shell's stiffness; stress in each layer |
| `include/loadpath/layer_failure.hpp` | those stresses and measured strengths → when a layer first fails, and how |
| `include/loadpath/panel_mesh.hpp` | a panel between four nodes → a mesh of shells |
| `include/loadpath/panel_buckling.hpp` | the load that buckles each panel, estimated |
| `include/loadpath/buckling.hpp` | the loads that buckle the whole structure, and the shapes |
| `include/loadpath/frequencies.hpp` | natural frequencies and their shapes |
| `include/loadpath/modes.hpp` | the eigenvalue solve both of those use |
| `include/loadpath/case_checks.hpp` | named case points; refusing results that are not answers |
| `models/2door_generic.yaml` | the demo deck |
| `models/tube_frame.yaml` | a welded steel tube chassis, original design |
| `models/published/` | thirteen published structures, eleven of them load tested |
| `docs/published_structures.md` | those decks: sources, results, assumptions, blind spots |
| `tools/gen_published_decks.py` | writes them |
| `docs/findings.md` | what was learned by running things, failures included |
| `experiments/` | invented structures: ladders, boxes, a crude car body, a rough convertible windshield frame, and what they do |
| `docs/agent_brief.md` | cold-start brief: what this is, what is checked, what is open |
| `docs/formulation.md` | the locked beam formulation, term by term |
| `docs/joint_springs.md` | joint-spring contract, rate formulas, what they are worth |
| `docs/validation.md` | closed-form ledger + PyNite and Frame3DD cross-checks |
| `docs/validation_reference_cases.md` | the seven published references, and who can check them |
| `docs/scenario_load_cases.md` | mass-driven cases and their honest fidelity |
| `docs/joint_modeling_literature.md` | joint-modelling literature survey |
| `docs/joint_stiffness_payoff.md` | what joint springs change, measured |
| `docs/references.md` | every citation, with DOIs and paywall flags |
| `docs/TODO.md` | known gaps, in priority order |
| `docs/licence.md` | Apache-2.0 vs MIT, decided on the patent grant |
| `CHANGELOG.md` | where this code came from |

## Provenance

Design choices are tagged `@design <date>`; each formula cites its source; each
material value cites its external reference. No number here is invented. The
full bibliography, with DOIs where they exist and an explicit note where a
source is paywalled, is [`docs/references.md`](docs/references.md).
