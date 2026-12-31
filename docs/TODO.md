# What is missing

Ordered by how much it would change what this solver can honestly claim, not by
how hard it is. Everything here is an open invitation.

---

## 0. The one that matters: no welded frame or vehicle has been compared with a measurement

**This solver is verified, not validated.**

Ten published reference answers for idealised textbook frames are reproduced,
several to floating-point precision. Eleven structures are also compared
that were built, loaded and measured
([`published_structures.md`](published_structures.md)): five NASA trusses, two
NACA boxes, a NACA stiffened panel and three sets of flat composite or sandwich
plates. The solver lands within about 12%, about as close as the authors'
own models.

That narrows the gap; it does not close it. The trusses are bolted struts loaded
almost purely axially, and the box is an aircraft part. **Nothing measured here
has a welded joint**, which is where a real frame's compliance mostly sits.

The closest welded candidate was a Formula Student steel-tube chassis with a
fully-documented torsion rig and a measured stiffness (A. Nardin, Università di
Padova, 2014/15 — 1847 and 1995 N·m/° clockwise and counter-clockwise with the
engine fitted). Its 203 pages contain the rig, the instrumentation, the torque-arm
formulation and the material — and **no node coordinates anywhere**. The geometry
exists only inside an unpublished CAD model. No car body turned up with both.

**What would close this, in order of value:**

1. **A welded frame with both published geometry and a measured stiffness.**
   A chassis, a gantry, a bike. If you know of one, or
   you have one, that single contribution is worth more than everything else on
   this page.
2. **Measure something and publish the geometry with it.** A torsion rig on a
   welded frame you already have in CAD. The Padova thesis is a usable *method*
   reference even though it is a failed *case* reference — its rig design, sensor
   layout and stiffness definitions are fully documented and directly copyable.
3. Failing both: keep saying "verified, not validated," everywhere, out loud.

Until (1) or (2) exists, the honest claim is that the mathematics is checked, and
that bolted trusses and one stressed-skin box come out close to their tests.

---

## 1. Widen the publicly reproducible set

Of the ten reference cases, **six are reproducible end to end by a reader**,
and all six are Code_Aster: SSLL11, SSLL14 and SSLL110
([`validation_reference_cases.md`](validation_reference_cases.md)), and SSLL10,
SSLL12 and SSLL100 (`tests/test_reference_aster_ssll.cpp`, summarised in
[`validation.md`](validation.md)). The other four are cited corroboration
against documents this repository cannot redistribute.

Code_Aster is GNU FDL for the documents and GPL v3 for the decks, its `.mail`
mesh files are plain text with explicit node coordinates, and roughly 90 distinct
`SSLL` (linear beam/bar statics) cases exist. The next ones are open; the three
the earlier case survey named are done. Two notes from that work, so nobody
re-derives them:

- **SSLL100 has no modélisation A any more.** The current V3.01.100 document and
  the `astest` directory carry only modélisation B (`ssll100b`), which is what the
  test runs.
- **Three of the published references are themselves inconsistent**, and the test
  asserts each inconsistency beside the comparison: SSLL10's printed rotation and
  moment are truncated rather than rounded; SSLL12's reference bar forces leave
  node D out of equilibrium by 198.6 N; SSLL100's self-weight `v_C` reference
  stays 3.2 % from the computed value under 4x mesh refinement, which the note's
  discretisation explanation does not account for.

Explicitly **not** worth taking, recorded so nobody re-derives the finding:

- **SSLL116** — 247 nodes, and its own documentation says the results come from
  an earlier Aster run: *"C'est un cas test de non régression."* No independent
  reference. Fine as a scaling exercise, worthless as evidence.
- **NASTRAN-95** — NASA Open Source Agreement v1.3, so genuinely reusable, and it
  still does not help. All 132 `inp`/`out` pairs were classified by solution
  sequence and element census: no clean linear-static pure-beam frame benchmark
  exists in the distribution (the candidates need thermal loads, general
  stiffness elements, or curved pipe elbows), and the paired `.out` is NASTRAN's
  own output, so agreement would be code-to-code.

---

## 2. Missing capability

Implemented, each with its own test: partial-span and trapezoidal member loads
(`span_load.hpp`); uniform initial strain, temperature and initial-curvature
loads (`member_strain.hpp`); skew or inclined supports (`support_frame.hpp`);
member self-weight as span loads, end moments included (`mass_model.hpp`);
load cases and factored combinations (`combinations.hpp`); tapered members with
linear, parabolic or cubic `I` variation (`tapered.hpp`); a coupled 6x6 joint
compliance block per member end (`joint_condensation.hpp`, `joint_springs.md`
§1.4); B2 mechanism classification on supported frames, with disconnected
bodies named rather than read as mechanisms (`diagnostics.hpp`); and a skyline
`LDLᵀ` solve under a reverse Cuthill-McKee ordering (`skyline.hpp`). The B2
diagnostics still factor the dense `K`, so they suit decks of hundreds of
members, not tens of thousands. Sheet metal has a four-node shell
(`shell_element.hpp`) and a panel mesher (`panel_mesh.hpp`). What remains:

| Gap | Detail | Why it is not done |
|---|---|---|
| **Curved elements** | No `POU_C_T` equivalent; a bend must be discretised as straight segments | A new element formulation, with its own reference cases to verify against. A faceted bend converges to the curved answer as the segments shorten, so the gap costs mesh size, not correctness |
| **Beams toppling sideways** | `--buckling` counts only axial force in a beam, so a deep open section in bending can fail first unseen | Needs the bending terms of the beam's geometric stiffness, and warping; or model the section as sheet |
| **After buckling** | Nothing follows a structure past its first buckle, and factors after the first are too high because the load has moved | A nonlinear solve; or knock down buckled panels and solve again |
| **Speed on fine sheet meshes** | The NACA TN 872 box at three times its mesh, 9,162 nodes, takes 5 s to solve; a sheet structure of 40,000 nodes takes 3.5 minutes and 4.6 GB | A sparse factor with a better ordering than a skyline |
| **Panels that drum near a body mode** | `--no-drumming` finds a body's own modes with its panels carried along; the plain solve finds everything, at most 20 at a time. Nothing links the two, so how a drumming panel splits a body mode is not shown | A search from a chosen frequency upwards, scored against the no-drumming shapes |
| **Strength of laminates past the first crack** | Reports say when a layer first fails (`layer_failure.hpp`), compared with strips of one composite, all fibres one way. Nothing softens a cracked layer and carries on, and peel, core crushing and face wrinkling are not looked at | A published test of a laminate with layers at several angles, with its layer strengths; then a rule for what a cracked layer still carries |
| **A quick buckling estimate for laminates** | The per-panel estimate in reports skips them; only `--buckling` answers | A closed form for a sheared, orthotropic plate, with a source, or a small energy solution per panel |
| **Tapered sheet elements bent in their plane** | A strip of 45-degree trapezoids gives 5% of the right deflection (`test_shell_element`) | A known failing of this element family. Mesh with near-square corners |
| **Warping (7th DOF)** | Open thin-walled sections transmit warping through a corner; a 12-DOF element cannot see it, so pure torsion through a corner is over-stiff. Interim mitigation is a torsional knockdown at the junction | A 14-DOF element, plus a rule for how much warping each joint detail transmits. That rule depends on the joint geometry and has no published reference answer here to check it against |

---

## 3. Continuous integration

`.github/workflows/ctest.yml` runs the suite on every push to `main`
and every pull request, with warnings as errors in every
lane (CMake option `LOADPATH_WERROR`): a gcc Release lane through `make test`;
gcc and clang lanes built in Debug with `-fsanitize=address,undefined` (CMake
option `LOADPATH_SANITIZE`), where any sanitiser report fails the test that
triggered it; and an MSVC Release lane on Windows at `/W4 /WX`.

---

## 4. Cross-solver comparison

The most tractable way to raise confidence without finding a measured
structure. Both comparisons are scripted, registered in CTest with a self-test
that injects a defect on the other solver's side, and skip (exit 77) where the
other solver is not installed, which includes CI.

**PyNite (PyNiteFEA 3.0.0, MIT, `pip install PyNiteFEA`)**:
`tools/pynite_compare.py` generates seeded random 3D frames (mixed section
shapes, node loads, uniform, partial and trapezoidal member loads in global and
local directions), solves each with `loadpath --solve` and with PyNite, and
compares every displacement and reaction. PyNite has no counterpart for
shear-deformable members, joint springs, member strains or skew supports.

**Frame3DD (GPL-3.0-or-later, https://github.com/hpgavin/frame3dd)**:
`tools/frame3dd_compare.py` runs random frames with shear-deformable members,
roll angles, node, uniform and trapezoidal loads, gravity, temperature
gradients and a prescribed settlement, and also reads any `.3dd` deck
(`--deck`). Over the 17 decks in Frame3DD's `examples/`, 11 agree in every load
case and the rest are reported as not comparable, with the reason: node radius
(rigid end zones), internal concentrated loads, or no reactions. The decks are
GPL, so they are read and run against from a local checkout, never vendored
into this Apache-2.0 repository.

**Publish this caveat rather than let someone discover it the hard way:**
FreeCAD's own solver documentation, explaining what its internal fcFEM solver was
written to overcome, states verbatim that *"CalculiX's beam elements seem to give
wrong results"*, and its meshing guidance adds that CalculiX's beam and shell
elements *"are not true elements of this kind … they are internally expanded to
solids."* The obvious free-tooling route to a second opinion on 1-D beam work is
therefore questionable, and a disagreement with it would be uninformative in
both directions.

---

## How to pick something up

Read [`../CONTRIBUTING.md`](../CONTRIBUTING.md) first — in particular the rule
that **a new check must be demonstrated failing** before it counts, and the
licence constraint on adding benchmark material. Then open an issue saying which
item you are taking, so two people do not do §2 twice.
