# What is missing

Ordered by how much it would change what this solver can honestly claim, not by
how hard it is. Everything here is an open invitation.

---

## 0. The one that matters: nothing here has been checked against a real structure

**This solver is verified, not validated.**

Seven published reference answers are reproduced, several to floating-point
precision. Every one of them is an **idealised textbook frame** — a portal, a
gable bent, a pin-jointed truss. That idealisation is exactly what makes the
reference answer exact, and exactly what makes it silent about reality.

**No case here is a structure that was built, loaded and measured.** Not one.

A three-sweep survey of the published literature failed to find a usable one.
The closest candidate was a Formula Student steel-tube chassis with a
fully-documented torsion rig and a measured stiffness (A. Nardin, Università di
Padova, 2014/15 — 1847 and 1995 N·m/° clockwise and counter-clockwise with the
engine fitted). Its 203 pages contain the rig, the instrumentation, the torque-arm
formulation and the material — and **no node coordinates anywhere**. The geometry
exists only inside an unpublished CAD model. The pattern held across every
candidate: publications give the result and withhold the model.

**What would close this, in order of value:**

1. **A structure with both a published node table and a measured stiffness.**
   Any structure. A frame, a gantry, a bike, a bookshelf. If you know of one, or
   you have one, that single contribution is worth more than everything else on
   this page.
2. **Measure something and publish the geometry with it.** A torsion rig on a
   welded frame you already have in CAD. The Padova thesis is a usable *method*
   reference even though it is a failed *case* reference — its rig design, sensor
   layout and stiffness definitions are fully documented and directly copyable.
3. Failing both: keep saying "verified, not validated," everywhere, out loud.

Until (1) or (2) exists, the honest claim is that the mathematics is checked, and
nothing more.

---

## 1. Widen the publicly reproducible set

Of the seven reference cases, **three are reproducible end to end by a reader**
— and all three are Code_Aster. The other four are cited corroboration against
documents this repository cannot redistribute. That ratio is the weakest thing
about the validation story, and it is fixable with ordinary work.

Code_Aster is GNU FDL for the documents and GPL v3 for the decks, its `.mail`
mesh files are plain text with explicit node coordinates, and roughly 90 distinct
`SSLL` (linear beam/bar statics) cases exist. The specific next ones, from a case
survey already done:

| Case | What it adds | Reference strength |
|---|---|---|
| **SSLL10** | plane portal frame, lateral restraints, point load at mid-span **plus** a UDL — exercises the span-load path against a printed closed-form joint-stiffness assembly | `EXAC`, closed form printed in full |
| **SSLL12** | bar truss under **three** load cases; `N_BD = −8.2112e3 N` from Laredo, *Résistance des matériaux*, Dunod 1970, p. 579 | `EXAC` |
| **SSLL100** modélisation A | symmetric structure with a bend discretised as 20 straight elements, 4 load cases | `REFE` (another code's validation file — weaker, and should be labelled as such) |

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

| Gap | Detail | Difficulty |
|---|---|---|
| **Partial-span and trapezoidal loads** | Only the uniform full-span case exists. A partial or varying load must be posed by splitting the member at the load's ends — which is the arithmetic the solver should be doing. This blocked one Code_Aster SSLL14 load case outright | moderate: extend `span_load.hpp`'s `∫Nᵀq dx` to a piecewise-linear `q(x)` |
| **Thermal and prestrain loads** | No `ΔT`, no initial strain, so no thermal case can be posed. CSI 1-002 (temperature) and 1-009 (prestress) are both unreachable, and both are `EXAC` | moderate: an initial-strain fixed-end force vector |
| **Off-axis joint compliance** | The six joint rates are diagonal in the element local frame by construction (`joint_springs.md` §1.4), so a joint can never couple one local DOF to another. The rigorous alternative — a full coupled 6×6 condensed block from a detailed joint model — cannot be expressed at all | hard: a new element type reading a dense block |
| **Self-weight is lumped without end moments** | `mass_model.hpp` splits each member's mass `ρ·A·L` half to each end node — the standard 2-node lumped split — so gravity arrives as two nodal forces. The work-equivalent vector for the same uniform load also carries `±qL²/12` end moments, and those are dropped. It does not affect a pin-jointed bar case (Code_Aster SSLL110 still reproduces to 1.5e-16, because bars carry no moment), but it does bias any gravity case where members bend | small: route self-weight through `span_load.hpp` instead of the lumping path, and assert the two agree on a bar |
| **Grounded-mechanism detection** | The B2 eigen-classification only runs on support-free decks. A frame *sitting on its supports* with an unintended hinge — the case the check is most obviously for — keeps its B1-level verdict and reports `"modes_computed": false`. Needs a leftover-support analysis: the unconstrained `K`'s null space is not the free block's | hard, and the highest-value diagnostics work |
| **Disconnected bodies read as mechanisms** | The classifier deflates one rigid-body generator set about the whole structure's centroid, so a genuinely disconnected second body and one body with six internal hinges are indistinguishable. Callers must declare `expected_rbm` | design question before code |
| **Tapered members** | Prismatic only. CSI 1-006 (four segments, linear/parabolic/cubic `I` variation, 7 load cases) is an `EXAC` case waiting on it | moderate |
| **Curved elements** | No `POU_C_T` equivalent; a bend must be discretised as straight segments | large |
| **Warping (7th DOF)** | Open thin-walled sections transmit warping through a corner; a 12-DOF element cannot see it, so pure torsion through a corner is over-stiff. Interim mitigation is a torsional knockdown at the junction; the real fix is an element-formulation change | large |
| **Vertical-member fallback axis** | The degenerate-triad fallback hardcodes global +X rather than choosing the global axis least aligned with the member. Only reachable when a member is parallel to +X *and* an explicit `refVector` is also parallel to +X, in which case it throws rather than orienting. No shipped model reaches it | trivial, and worth doing |

---

## 3. No CI runs the C++ test suite

The whole suite is 27 tests and finishes in **under half a second**, and until
now nothing ran it automatically. `.github/workflows/ctest.yml` in this
repository fixes that: build with `-Wall -Wextra` and run `ctest` on every push
and pull request.

Still open:

- **No second compiler.** GCC only. Clang and MSVC would catch different things.
- **No sanitiser run.** An `-fsanitize=address,undefined` job would cost seconds
  on a suite this size and is an obvious next step.
- **No warnings-as-errors.** `-Wall -Wextra` is on; `-Werror` is not.

---

## 4. Cross-solver comparison

Real work, and the most tractable way to raise confidence without finding a
measured structure.

**PyNite (PyNiteFEA 3.0.0, MIT, `pip install PyNiteFEA`)** is already this
repository's oracle for the base element and assembly — but the cross-check
recorded in `validation.md` is a *transcript*, not a test. Nothing re-runs it.
Turning it into a scripted comparison that runs on demand, over a family of
random frames rather than four hand-picked ones, would convert a paragraph that
goes stale into a check that does not.

**Frame3DD (GPL-3.0-or-later, https://github.com/hpgavin/frame3dd)** is the
obvious second opinion: plain ANSI C, direct stiffness, static condensation, and
an `examples/` directory holding 62 files — of which **17 are `.3dd` input decks**
with matching CSV variants and 10 reference `.out` outputs. (A count of "62
worked examples" would overstate it; 62 is the file count.) A `.3dd` reader and a
scripted comparison would be a substantial, self-contained contribution. Note the
licence asymmetry: Frame3DD's decks are GPL, so they can be *read and run
against* but not vendored into this Apache-2.0 repository — the same rule that
governs Code_Aster's decks.

**Publish this caveat rather than let someone discover it the hard way:**
FreeCAD's own solver documentation, explaining what its internal fcFEM solver was
written to overcome, states verbatim that *"CalculiX's beam elements seem to give
wrong results"*, and its meshing guidance adds that CalculiX's beam and shell
elements *"are not true elements of this kind … they are internally expanded to
solids."* The obvious free-tooling route to a second opinion on 1-D beam work is
therefore questionable, and a disagreement with it would be uninformative in
both directions.

---

## 5. Smaller things

- **The oracle cross-check is a document, not a test.** Same failure mode as §4:
  `validation.md`'s PyNite table was true when it was written and nothing keeps
  it true.
- **Datum-reference resolution.** `{id: A, ref: datum-...}` parses and is then
  rejected. Either implement resolution or remove the syntax.
- **`--payoff` hardcodes five load cases.** Should take a list.
- **No sparse solver.** Dense `LDLᵀ` on the full DOF set. Fine for hundreds of
  members, not for tens of thousands.
- **No load combinations.** One case per solve; superposition is the caller's
  problem.

---

## How to pick something up

Read [`../CONTRIBUTING.md`](../CONTRIBUTING.md) first — in particular the rule
that **a new check must be demonstrated failing** before it counts, and the
licence constraint on adding benchmark material. Then open an issue saying which
item you are taking, so two people do not do §2 twice.
