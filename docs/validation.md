<!-- @design 2026-07-20 — the closed-form validation ledger for the load-path
     solver. Every row is a test that drives the REAL assembled element / solver
     (never a reimplementation) and asserts an exact textbook value. -->

# cynistruct — closed-form validation ledger

Each case below is a CTest in `tests/` that routes its assertion
through the production symbols (assemble → solve → recover), asserting a
closed-form value keyed to a specific bug class (`docs/formulation.md` §7). Run
the whole suite with `make test`.

## Published reference answers (separate ledger)

The tables below are closed forms **we** derived. Seven cases whose answers were
computed by other people and published independently — Code_Aster SSLL11,
SSLL14, SSLL110; CSI 1-018 and 1-008; Ansys VM217; SOFiSTiK BE1 — live in
[`validation_reference_cases.md`](validation_reference_cases.md), driven by
`tests/test_validation_reference_cases.cpp`. All seven now run, including CSI
1-008, which the solver could not express until distributed span loads, shear
joint springs, semi-rigid-plus-shear-flexible members, and modified fixed-end
forces all landed (2026-07-29).

Three more Code_Aster cases, SSLL10, SSLL12 and SSLL100 (modélisation B, the
only one the current document carries), run in
`tests/test_reference_aster_ssll.cpp`, which prints its own comparison table.
Each is compared twice: against the published reference at the declared class
(printed precision, or Code_Aster's own `PRECISION` where the reference is
shown inconsistent), and against Code_Aster's computed `VALE_CALC` for the same
posing at 1e-8. All rows pass. Three findings about the references themselves
are asserted beside the comparisons:

| Case | Finding |
|---|---|
| SSLL10 | The printed rotation `0.227118` and moment `M_AB = 11023.72` are truncated, not rounded; the closed form agrees with both to 1e-16 inside the truncation interval |
| SSLL12 | The reference bar forces leave node D out of equilibrium by 198.6 N (1.9e-3 of the largest force); loadpath matches all 68 `VALE_CALC` bar forces to 1e-8 and the reference within the note's 5e-3 |
| SSLL100 | The self-weight `v_C` reference stays 3.2 % from the computed value at 2x20 and at 2x80 elements, so discretisation does not explain it; the note also labels `w_C` as `w_D` |

## Published structures (separate ledger)

Thirteen structures rebuilt from published reports, eleven of them load tested, are in
[`published_structures.md`](published_structures.md), driven by
`tests/test_published_structures.cpp`.

## The tube-frame deck

`models/tube_frame.yaml` is an original design, so it has no published answer.
`test_tube_frame` checks its section numbers against the closed forms, and that
the member forces crossing a cut through every bay carry exactly the applied
torque. PyNite 3.0.0, given the same nodes, members and supports by a one-off
script on 2026-12-24, returned 4338.726 N.m/deg against 4338.73 here.

## Element- and member-level closed forms

| Test | What it pins | Exact expected value | Source | Status |
|---|---|---|---|---|
| `test_linalg` | LDL^T factor/solve; non-SPD guard | `A x = b` residual ≈ 0; throw on indefinite | Golub & Van Loan §4.1 | PASS |
| `test_beam_element_local` | 12×12 `k_local` structure | symmetry; 6 rigid-body null modes; axial/torsion ⟂ bending uncoupling; 40 nonzeros | Przemieniecki Eq.(5.34); MGZ Eq.(4.34) | PASS |
| `test_transform` | `R`, `T`, congruence | `det R = +1`, `R Rᵀ = I`; strain energy invariant under `k_g = Tᵀ k T`; vertical-member fallback deterministic | MGZ §5.1, Eq.(5.6)-(5.7) | PASS |
| `test_cantilever_bending` | Iy/Iz→plane binding, By sign | `δ_y = PL³/3EIz`, `δ_z = PL³/3EIy`; slopes `PL²/2EI`; tip-moment rotation `ML/EI`; axial `PL/EA` | Logan Ch.5; Roark Table 8.1 | PASS |
| `test_torsion` | St-Venant torsion `GJ/L` | twist `φ = T L / (G J)` | Roark Table 10.1 | PASS |
| `test_propped_cantilever` | statically-indeterminate reactions | `R_A = 11P/16`, `R_B = 5P/16`, `M_A = 3PL/16` | Hibbeler; Roark Table 8.1 | PASS |
| `test_portal_frame` | assembled sidesway (rigid-beam limit) | `Δ = H h³ / (24 E I_col)`; base shear `H/2`; base moment `Hh/4` | Hibbeler / McCormac portal frames | PASS |
| `test_partial_span_loads` | partial-span and trapezoidal member loads (`span_load.hpp`) | triangular fixed-end forces `3qL/20, 7qL/20, qL²/30, qL²/20`; cantilever, propped and clamped closed forms by load moments and the force method, Euler-Bernoulli and Timoshenko, both planes; a partial load equals the member split at the load's ends; free-body equilibrium | McGuire, Gallagher & Ziemian 2nd ed., Table 4.1; Friedman & Kosmatka 1993, doi:10.1016/0045-7949(93)90243-7; Tong 1969, doi:10.2514/3.5067 | PASS |
| `test_member_strain` | initial strain, temperature and curvature loads (`member_strain.hpp`) | free member: zero force; restrained bar: `N = −EAε`; clamped curvature: `M = −EIκ`; sprung bar `N = −εL/(L/EA + 1/k)`; portal and YAML round trip | MGZ §4.4 | PASS |
| `test_skew_support` | inclined supports (`support_frame.hpp`) | answer invariant under rigid rotation of the whole model; prescribed displacement along the support normal; identity frame bit-identical to no frame; refusals on non-orthonormal or left-handed frames | exact elimination `K′ = TᵀKT` | PASS |
| `test_equilibrium` | 3D global + nodal equilibrium | Σ(loads)+Σ(reactions)=0 (force & moment about origin); joint force/moment balance | Cook §2.9; MGZ §5.2 | PASS |

### The sheet element on the MacNeal-Harder problems

Our answer divided by the published one (MacNeal & Harder 1985,
[`references.md`](references.md)). `test_shell_element` prints the full table and
holds every number to 0.002, the bad ones included.

| Problem | Ratio |
|---|---|
| Patch tests, membrane and bending | exact |
| Straight beam, rectangles: extension / in-plane / out-of-plane / twist | 0.996 / 0.993 / 0.980 / 0.941 |
| Same, 45-degree parallelograms | 0.999 / **0.629** / 0.978 / 0.849 |
| Same, 45-degree trapezoids | 0.999 / **0.051** / 0.963 / 0.884 |
| Curved beam: in-plane / out-of-plane | 0.887 / 0.942 |
| Twisted beam, 12 x 2: in-plane / out-of-plane | 0.999 / 1.004 |
| Square plate, 8 x 8, four support and load cases | 0.992 to 1.001 |
| 1:5 plate, 8 x 8, four support and load cases | 0.946 to 1.001 |
| Scordelis-Lo roof: 4 x 4 / 8 x 8 / 16 x 16 | 1.045 / 1.005 / 0.998 |
| Hemisphere: 4 x 4 / 8 x 8 / 16 x 16 | **0.583** / 0.943 / 0.988 |

The in-plane results for skewed elements are the element's real weakness.

**The drilling stiffness was chosen from this sweep.** It is a numerical device
with no physical value, so it was set where every problem stays sound:

| Drilling stiffness | Twisted beam 12 x 2, in-plane | Hemisphere 4 x 4 | Hemisphere 8 x 8 |
|---|---|---|---|
| G t | 0.997 | 0.138 | 0.676 |
| **G t / 10** | 0.999 | 0.583 | 0.943 |
| G t / 100 | 1.028 | 0.924 | 0.984 |
| G t / 1000 | 1.306 | 0.985 | 0.988 |

Broken on purpose, 2026-12-27, eighteen ways. Seventeen fail: the bending modes'
Jacobian, their part in drilling and in stress; drilling stiffness up and down;
transverse shear not tied, sign flipped, or without its 5/6; twist curvature;
warped-node links; pressure shared equally; stiffener offset lost or reversed;
bending left out of peak stress; split members reversed or sprung at every joint;
shared panel edges not shared. The stress one passed at first, and the in-plane
bending check was added for it. The eighteenth, leaving sheets out of the node
ordering, still passes: it costs time, not accuracy.

Panel buckling was broken eighteen ways on 2026-12-27: coefficients, the
combination rule, stress signs and directions, bays, edge detection and report
flags. Four passed at first, and checks were added until all eighteen failed.

The buckling solve was broken 22 ways the same day. Two more checks were added for
breaks that passed at first. One still passes: starting from one vector instead of
four, which costs speed; the count of modes guards the answer.

The frequency solve was broken 30 ways on 2026-12-27: each part of the mass, skew
supports, sprung ends, point masses, units, rigid motions and warnings. Two passed
at first, and checks were added for them. One still passes: starting from four
vectors where a free body has six rigid motions, which the count guards.

**Panels riding along** (`--no-drumming`), 2026-12-30:

| Case | Ours | Closed form |
|---|---|---|
| Sheet on four posts: up and down, then tipping | 10.162, 17.600 Hz | sqrt(4k/m), sqrt(12k/m): the same to 1e-6 and 1e-4 |
| Free box beam, 200 x 200 x 4000 x 0.5 mm, bending | 90.7 Hz | beam with shear and turning inertia: 89.8 |
| the same, twisting | 340.8 Hz | Bredt: 338.9 |
| the same, 12 mm sheet, against the plain solve | 90.9 Hz | plain: 90.2 |

The plain solve of the thin box finds its sides drumming at 43 Hz. The mode was broken
14 ways. Two passed at first, over what counts as holding a corner, and checks were added.

### Laminates

`test_laminate` checks the layered stiffness against hand formulas, then whole sheets
against Navier's solution for a supported cross-ply plate whose normals may tilt:

| 16 x 16 elements | Deflection | Buckling | Frequency |
|---|---|---|---|
| 0/90/90/0 plate, 400 x 200 x 2 mm | -0.2% | +0.6% | +0.5% |
| Sandwich, 400 x 300 x 16 mm | +0.2% | +0.4% | +0.3% |

Errors fall fourfold for half the element size. An unsymmetric strip that curls when
pulled and a skew layer that shears when pulled match their closed forms to 1e-6.

The stiffness in transverse shear assumes that Qx comes only from Mx, along the
laminate's own axes. For a skew stack the answer therefore depends slightly on which
way those axes point: 1.5e-5 of the deflection in the test.

Broken on purpose 2026-12-30, 39 ways: layer angles, Poisson's ratios, coupling,
each part of the shear calculation, the 0 direction, mass, layer stresses, deck input
and output, and report wording. Eight passed at first. Checks were added for seven; the
eighth, a layered sheet's resistance to being turned, turns `test_frequencies` red.

### Breaking the section and stress code on purpose (2026-12-25)

Seventeen changes, one at a time, each fail at least one of the two tests:

- Section shapes: corner areas misplaced; `h` and `b` swapped; the wall term
  dropped from closed-cell `J`; the solid-bar series cut to one term, and
  dropped; the turn advice given the wrong sign; mitred corners left out; the
  outline radius ignored.
- Stress: the sign of `My`; the sign of `Mz`; span sampling off; a span load's
  moment arm wrong; torsion left out of von Mises; tapered members not excluded;
  the tapered-area bug below put back.
- Decks: an edited section still claiming its old shape; stray keys accepted.

The `Mz` sign first got past both tests, because the channel was uneven about one
axis only. The upright channel in `test_member_stress` was added for it.

A tapered member's axial stress used to be divided by the area at its `from`
end, so it read low when the member narrowed. It now uses the smaller end.

## I/O, reporting, frame, and load-case layer

| Test | What it pins | Assertion | Status |
|---|---|---|---|
| `test_yaml_lite` | YAML-subset parser | nested maps/seqs, flow collections, comments, typed scalars, null, quoted-colon strings | PASS |
| `test_model_io` | model loader feeds the real solver | parsed cantilever reproduces `δ_z = PL³/3EIy` AND the programmatic displacement vector DOF-for-DOF; serialize→parse round-trip stable; datum-ref + wrong-units errors raised | PASS |
| `test_alloys_data` | cited alloy table integrity | `data/alloys.yaml` parses via yaml_lite; cited numbers verbatim; every record carries a substantive `source_note` + a `confidence` flag, and any `proxy_for` record is low-confidence and numerically matches what it proxies | PASS |
| `test_section_shape` | section shapes (`section_shape.hpp`) | four rectangular tubes to every digit of EN 10210-2:2006 Table B.3; solid-bar torsion coefficients; a channel by hand; a 720-sided ring against the round tube; advice for a turned section puts it back in place; bad dimensions refused | PASS |
| `test_shell_element` | sheet element and panels (`shell_element.hpp`, `panel_mesh.hpp`) | patch tests exact; six rigid motions and no others; the MacNeal-Harder set, below; offset stiffener against composite-beam theory; loads, meshing, refusals | PASS |
| `test_panel_buckling` | estimated buckling of each panel (`panel_buckling.hpp`) | an energy solution written in the test: compression exact, shear and in-plane bending within 5%; random mixes of two stresses at most 4.5% high, of all five at most 18% high; panel stresses from imposed strains; edges; report wording | PASS |
| `test_buckling` | the buckling solve (`buckling.hpp`) | columns with every end condition, sprung ends, self-weight, twisting, at an angle: within 1%; plates in compression 2% high with 8 elements across and 0.3% with 16, in shear 14% and 3%; sheet tubes, local and overall; modes counted independently | PASS |
| `test_frequencies` | natural frequencies (`frequencies.hpp`) | beams held, free, sprung, tapered, tip-loaded, at an angle: first modes within 0.3%; stretching and twisting waves; a supported plate 1.7% high with 8 elements across and 0.4% with 16; sheet and beam sharing nodes; rigid motions counted; thin sheet; refusals and wording | PASS |
| `test_member_stress` | peak stress (`member_stress.hpp`) | axial + biaxial bending + torsion on a cantilever; uneven channel both ways up; peak inside a span; resultants at the far end equal the solver's end forces; `null` where the section has no shape | PASS |
| `test_report` | text + JSON reporting | bar-in-tension axial = P, σ = P/A, util = (P/A)/yield; JSON round-trips through yaml_lite; reaction_total+applied_total = 0 (force); reacted Fx = −P | PASS |
| `test_frame_gen` | generic 2-door generator | non-mechanism solve; `globalWrench(reactions)+globalWrench(applied)=0` in all 6; serialize→parse→solve stiffness stable | PASS |
| `test_loadcases` | bending / torsion / point | finite, sign-sensible stiffness in the right units; 2× load → 2× deflection; stiffness load-independent (linearity) | PASS |
| `test_svg_view` | HTML/SVG artifact | self-contained (no external src/stylesheet/cdn); a `<line>` per member per view; load-path colouring; KPI + honesty note present | PASS |

## Independent oracle cross-check (DONE — @design 2026-07-20)

**Now scripted.** `tools/pynite_compare.py` repeats this comparison on seeded
random 3D frames (25 by default, up to 48 nodes and 107 members, mixed
isotropic and non-isotropic sections, node loads, and uniform, partial and
trapezoidal member loads in global and local directions) and is registered in
CTest as `pynite_compare` and `pynite_compare_self_test`. Each member's PyNite
`rotation` is set so its triad equals loadpath's, read back from PyNite's
`Member3D.T()` and checked to 1e-12. Every displacement and reaction agrees to
1e-8 of its class's largest magnitude; the observed worst is 4.1e-12, near the floor of
the 12-digit JSON report. Demonstrated failing (@design 2026-10-13): the
self-test scales one member's E by 1.001 on the PyNite side and is caught in
3/3 frames (worst 5.7e-4); skipping the triad alignment fails 25/25 frames;
dropping a partial load's start offset on the loadpath side fails 25/25; posing
a trapezoidal load as uniform fails 23/25 (the two that pass draw no
trapezoidal load). Both tests exit 77 and report as skipped where PyNite is not
installed, which includes CI.

The transcript below is the original hand-run comparison, kept for its
alignment notes.

**Tool:** [PyNiteFEA 3.0.0](https://pypi.org/project/PyNiteFEA/) (`pip install
PyNiteFEA`), an independently-authored, widely-used open-source 3D frame FEA
library. loadpath's **real** production `solve()` was driven two ways with **no
source file modified**: the CLI binary for the 2-door bending case
(`./build/loadpath models/2door_generic.yaml --case bending`) and a small
out-of-tree C++ driver (a throwaway `main` built with `g++ -std=c++17 -Iinclude`)
calling the same header-only solver on clean cantilever / torsion / skew models.

**Verdict: AGREE.** Every checked quantity matches to machine precision;
**max relative difference 7.27e-12** (that worst value is a ~0.03 mm
small-magnitude divisor; the load-bearing quantities agree to 1e-13…1e-16).
This is orders of magnitude tighter than the ≤ 0.1 % bar planned for the stub.

| Case | Quantity | loadpath | oracle | rel. diff |
|---|---|---|---|---|
| Cantilever, axial `Fx=5000 N` | tip `ux` [mm] | 0.10749914000688 | 0.10749914000688 | 0 |
| Cantilever, `Fy=1500 N` (uses Iy) | tip `uy` [mm] | 36.76470588235296 | 36.76470588235296 | 0 |
| Cantilever, `Fz=−3000 N` (uses Iz) | tip `uz` [mm] | −45.95588235294118 | −45.95588235294118 | 1.6e-16 |
| Cantilever | base `Rz` [N] | 3000 | 3000 | 4.6e-16 |
| Cantilever | base `My` [N·mm] | −3000000 | −3000000 | 3.1e-16 |
| Torsion, `T=2.5e6 N·mm` | tip `rx` [rad] | 0.25699013157894735 | 0.25699013157894735 | 0 |
| Torsion | base `Mx` [N·mm] | −2500000 | −2500000 | 0 |
| Skew cantilever (isotropic, exercises transform) | tip `ux` [mm] | 57.13993363254567 | 57.13993363254383 | 3.2e-14 |
| Skew cantilever | tip `uz` [mm] | −66.02137647878764 | −66.02137647878439 | 4.9e-14 |
| Skew cantilever | base `Mz` [N·mm] | 200000.00000002 | 200000.00000016 | 6.9e-13 |
| 2-door bending | loaded-node `ML uz` [mm] | −17.7155 | −17.7155 | 4.4e-13 |
| 2-door bending | loaded-node `MR uz` [mm] | −17.7155 | −17.7155 | 4.3e-13 |
| 2-door bending | support `FL Rz` [N] | 1500 | 1500 | 6.7e-15 |
| 2-door bending | support `RR Rz` [N] | 1500 | 1500 | 8.0e-15 |
| 2-door bending | peak-axial member `railL_f` [N] | 611.27320179 | 611.27320179 | 4.3e-13 |
| 2-door bending | worst-agreeing member `roofX1` [N] | −231.513 | −231.513 | 2.0e-12 |

**Independence caveat (read this).** Independence is at the **implementation**
level, not the **formulation** level. PyNite's local element matrix
(`Member3D._ke_unc`) is the *identical* 12×12 Euler–Bernoulli beam-column as
loadpath's `beam_element.hpp` (same terms, same `−6EIy/L²` sign convention, no
shear) — for a linear-elastic prismatic beam there is essentially one correct
element, so this is expected, not a weakness. What the cross-check independently
corroborates is loadpath's **assembly, direction-cosine transform, DOF mapping,
BC partitioning, force recovery, and sign handling** against a second codebase —
not the beam theory itself. Three alignment steps were required and verified:
(a) a rigid `z-up → y-up` coordinate remap `p=(x, z, −y)` (proper rotation,
det = +1) so PyNite's global-Y-up local-axis convention binds Iy/Iz to the same
planes loadpath does — verified against closed form on the `Iy≠Iz` cantilever;
(b) the 2-door frame has only axis-aligned members, so the **skew isotropic-
section cantilever** is what independently exercises the general Gram–Schmidt
direction-cosine triad + `Tᵀ k T` congruence; (c) PyNite reports axial force
compression-positive vs loadpath tension-positive — normalized before comparing.
Reactions (formulation-independent) match to ~1e-15 as expected.

An oracle cross-check is not an engineering sign-off. This solver informs and
checks; it does not certify. See `../README.md`.

## Frame3DD cross-check (@design 2026-10-18)

`tools/frame3dd_compare.py` compares loadpath with Frame3DD (H. P. Gavin,
GPL-3.0-or-later, https://github.com/hpgavin/frame3dd, built from commit
`58d66510c120785dcf0ea1ffe67d2eccd545c348`), and is registered in CTest as
`frame3dd_compare` and `frame3dd_compare_self_test`. It reaches what PyNite
cannot: shear-deformable (Timoshenko) members, member roll, temperature
gradients, gravity self-weight and prescribed support settlement, each in its
own load case.

- **Random frames.** 25 seeded frames, three load cases each (node, uniform
  and trapezoidal loads; gravity; temperature plus settlement). Every float
  input is rounded to float32 first, since Frame3DD reads section properties,
  loads and roll as float32. Each member's `roll_deg` is set so loadpath's
  triad equals Frame3DD's, checked to 1e-12. All 75 load cases agree to 2e-5 of
  each class's largest magnitude; the worst is 4.3e-6, at the six significant
  digits Frame3DD's .CSV output prints.
- **Frame3DD's own examples.** Of the 17 `.3dd` decks in that commit's
  `examples/`, run with geometric stiffness off: 11 agree in every load case;
  exB (internal concentrated loads), exD, exF and monitor (node radius, that is
  rigid end zones) and exJ (no reactions) are refused as not comparable; SVP10's
  results all fall below the print floor (density 1e-16); template.3dd is not a
  deck. The decks are GPL and are not copied here.
- **Demonstrated failing.** Breaking each input mapping on the loadpath side
  took the 10-frame run from 10/10 to 0/10 agreeing: either curvature sign
  flipped, shear areas left out, roll forced to 0, trapezoid ends swapped,
  settlement dropped, gravity halved. The self-test (one Frame3DD element's E
  x 1.001) is caught in 3/3 frames, worst class differences 1.8e-5 to 6.5e-4.

Independence is again at the implementation level: Frame3DD's element is the
same exact Timoshenko beam-column, so the agreement corroborates assembly,
triads, load vectors (including Frame3DD's shear-corrected trapezoidal
fixed-end moments), thermal mapping and support handling against a second
codebase, not the beam theory. Both tests skip where no `frame3dd` binary is
found, which includes CI.

### Adversarial code audit (@design 2026-07-20)

Three independent adversarial audits read the solver source through orthogonal
bug-class lenses. Result: **no correctness defect found.**

| Lens | What it hunted | Verdict |
|---|---|---|
| signs + stiffness | element-matrix term signs, `k_local` construction | clean |
| DOF + assembly | node→DOF mapping, scatter/gather, BC partitioning | clean |
| units + transform | unit consistency, direction-cosine triad, congruence | one **minor** robustness nit (below) — no numeric impact |

**Resolved:** the units+transform lens flagged that the vertical-member
degeneracy fallback in `beam_element.hpp` hardcoded the substitute reference
axis to global **+X**. It now picks the global basis axis least aligned with the
member (`directionCosines`), so an X-axis member under an X-parallel
`refVector` orients instead of throwing.

## Model-completeness diagnostics (B1–B5 + B2 spectral)

<!-- @design 2026-07-21 claude — the completeness-diagnostics ledger plus the
     honest scope/limitation record for the B2 spectral tier, after an
     independent adversarial validation (numpy/LAPACK oracle + two audit lenses)
     of the rigid-body/mechanism eigen-analysis. -->

`diagnose()` (`include/loadpath/diagnostics.hpp`) is a read-only observer of the
same assembled `K` the solver factors. It answers "is this model well-posed,
legitimately floating, under-constrained, a mechanism, or indefinite?" and
localizes every finding to a real `{node, DOF}`. The whole path is **non-throwing
by contract** — it classifies rather than aborts, so a near-singular *input*
never crashes the diagnostic.

| Tier | Check | Test (in `tests/test_diagnostics.cpp`) |
|---|---|---|
| B1 | non-throwing LDLᵀ pivot value/sign + Nastran MAXRATIO | A (well-posed), B (under-constrained), D (indefinite) |
| B2 | rigid-body vs mechanism eigen-analysis of the free block, grounded or free, per connected body | E (free beam 6/0), F (triangle 6/0), G (hinge 6/1 → mechanism), H (`expected_rbm` guard), I (near-singular non-fatal), J (hinge on a fixed base 0/1 → mechanism), K and M (pinned beam 3/0 → under-constrained, M in a skew frame), C and L (a second body = 6 more rigid-body modes) |
| B3a | zero-stiffness-DOF scan | B, C |
| B4 | load on a floppy/zero-stiffness DOF (silent-load-loss) | B |
| B5 | post-solve strain-energy residual ε | A |

**Independent oracle (@design 2026-07-21).** The B2 eigen-numerics were
cross-checked with `numpy.linalg.eigvalsh` on the production-assembled
unconstrained `K`, and against loadpath's own cyclic-Jacobi on the identical
matrix, over five cases beyond the in-tree tests (disconnected two-body at
`expected_rbm` 6 and 12, a 6-node triangulated free frame, free beam, hinge
chain). **Verdict: agree** — near-zero counts, inertia (0 negative), and the
smallest-nonzero eigenvalue match to full double precision (e.g. free frame
4057.2183, hinge 122.399).

### Scope and known limitations (honest, deliberate)

1. **B2 runs on the free block, grounded or not.** It is entered
   whenever B1 finds a zero pivot and no negative one. A null vector of the free
   block, extended by zeros on the constrained DOFs, is a zero-energy motion of
   the whole structure (K is positive semi-definite), so it is either a rigid
   motion the supports leave free or contains a mechanism. On supports, any
   mechanism makes the verdict `mechanism`; rigid motions alone make it
   `under_constrained`. The mode counts stay at `-1` (`"modes_computed": false`)
   only when B2 is not entered or GROUNDCHECK fails. The 2026-07-21 numpy oracle
   above covered the support-free path only; the grounded path is checked by
   cases J, K and M.

2. **Rigid-body generators are built per connected body.** Members join nodes
   into bodies; each body contributes six generators about its own centroid. A
   disconnected second body therefore reads as six more rigid-body modes, not
   six mechanisms, and a `disconnected_bodies` info finding names each body by
   its size and first node. A member whose joint releases all six DOFs at one
   end is still topologically connected, so its free motion reads as
   mechanisms.

3. **`expected_rbm` is for intended free mechanisms** on a support-free deck (a
   door on a hinge declares 7). Separate bodies are already counted as
   rigid-body modes.

   **False alarms before 2026-12-30.** Everything was measured against the largest
   entry of K, usually the turning stiffness (N.mm) of one short stout member. A
   sound frame of long thin members then showed mechanisms, and so did a joint with
   0.5% of its member's stiffness (cases I and J). Six breaks were tried on the fix;
   five turn the tests red. Leaving out the step that makes the null vectors
   orthonormal again does not.

4. **A detected mechanism can be MASKED under a `floating_ok` verdict** when the
   total zero-energy count does not exceed `expected_rbm`. The mechanism is still
   in `n_mechanisms` and the mode list — consumers must inspect those fields, not
   the top-line verdict alone.

5. **Near-singular cross-check is non-fatal (audit major fix, 2026-07-21).** The
   near-zero eigen count (authoritative) and the zero-pivot inertia count are
   compared, both with every DOF scaled to unit stiffness (since 2026-12-30). A
   pivot counts as zero below 1e-7 of its DOF's stiffness, where a load case
   refuses to answer; an eigenvalue below 1e-9 of the largest. A joint in between
   is soft but real, so the two counts can disagree; the disagreement is **recorded
   as a `spectral_inertia_disagreement` finding** and classification proceeds on
   the eigen count — it never throws (regression test: case I). The eigensolver
   also exposes a `converged` / `off_norm` telemetry so a non-converged
   decomposition is surfaced (`eigensolver_unconverged`) rather than trusted.
