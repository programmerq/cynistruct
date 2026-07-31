# Initial brief: picking up cynistruct cold

For the first coordinator or agent on this repository. It assumes you know
structural analysis in general and nothing about this project in particular.
Read it once, then work from `README.md`, `CONTRIBUTING.md` and
[`TODO.md`](TODO.md).

---

## 1. What the thing is

A **matrix structural analysis (direct-stiffness) solver for 3D space frames**,
C++17, header-only under `include/loadpath/`, standard library only. No
third-party dependency, no network, no build step beyond CMake. `make test`
builds it and runs 27 tests in under half a second.

You give it a frame — nodes, beam-column members, sections, materials, supports,
loads — as a YAML deck. It assembles the global stiffness matrix, solves the
partitioned system by `LDLᵀ`, and recovers per-member internal forces: the
**load path**. Outputs are a text report, a JSON report, and a self-contained
HTML page with SVG views coloured by load path.

What is actually in the element library, because this is what distinguishes it
from a homework solver:

- **12-DOF beam-column element**, Euler-Bernoulli by default, **Timoshenko**
  shear-flexible when the deck supplies `Asy_mm2`/`Asz_mm2`.
- **Distributed span loads** — uniform, full-span, global or member-local frame,
  reduced to consistent nodal loads by `∫Nᵀq dx` (`span_load.hpp`).
- **Semi-rigid member-end joints**: 6 linear springs per end (axial, two shear,
  torsion, two bending), removed by exact static condensation
  (`joint_condensation.hpp`). Rigid is the `k → ∞` limit and is byte-identical
  to the base element — a test asserts that. A sprung member under a span load
  gets the modified fixed-end forces the combination implies.
- **Model-completeness diagnostics B1–B5** (`diagnostics.hpp`): factorisation
  singularity with Nastran-MAXRATIO ratios mapped to real DOFs, a cyclic-Jacobi
  null-space split into rigid-body modes versus **mechanisms**, a zero-stiffness
  DOF scan, a load-on-a-floppy-DOF guard, and a post-solve strain-energy
  residual. The verdict is localised to a `{node, DOF}`, not a global "singular".

**The solver core carries no application-domain vocabulary.** A structure enters
as an ordinary deck. Decks may carry three solver-ignored hooks (`archetype:`,
`role:`, `tags:`) for downstream tooling, and `test_vehicle_agnostic` asserts a
tagged deck solves byte-identically to an untagged one. Keep it that way: domain
knowledge belongs in the deck, never in the code.

Units are one consistent system — **N, mm, MPa, radian, mass in tonne** — with no
runtime checking. The contract is the enforcement (`units.hpp`,
`docs/formulation.md` §6).

## 2. Where it stands, stated honestly

**The solver is verified, not validated.**

Seven answers published by other people before this code existed are asserted by
`tests/test_validation_reference_cases.cpp`, several reproduced to floating-point
precision. Every one of them is an **idealised textbook frame** — a portal, a
gable bent, a pin-jointed truss. That idealisation is exactly what makes the
published answer exact, and exactly what makes it silent about reality.

**No reference case anywhere in this repository is a real structure that was
built, loaded and measured.** Not one. A three-sweep survey of the literature
failed to find a usable one; the pattern was that publications give the measured
result and withhold the geometry. The mathematics is checked. The modelling of
any physical object is not.

Never write "validated" about this solver. If you find yourself softening that
sentence, you have found the thing this project most needs you not to do.

A second limitation of the same weight: **the joint rates are uncalibrated.**
Every shipped `weld_bond` rate is marked `[COUPON-TEST-REQUIRED]` — an
engineering default of the right order and the right degree of freedom, nothing
more (`docs/joint_springs.md` §2.5). Joint compliance usually dominates a real
frame's global stiffness, so a `weld_bond` result is comparative, never absolute.
Read that section before quoting any stiffness number out of this solver.

What *is* solid: the formulation is pinned term by term in
`docs/formulation.md`; the closed-form ledger and a PyNite oracle cross-check are
in `docs/validation.md`; the reference-case write-up in
`docs/validation_reference_cases.md` includes the deliberate mutations injected
to prove the test can actually fail, and an error found in a published EDF
reference figure.

## 3. Citation policy — the rule that constrains most work here

**Our results are ours to publish; other people's problem statements are not.**

You may read a restricted verification problem, run this solver against it, and
cite it precisely. You may not copy its text, PDF, input deck, figures or prose
into this repository — not one paragraph, not in a comment, not as a test
fixture. The per-source table of what may be transcribed versus vendored is
`CONTRIBUTING.md` rule 3, and the skill
`.claude/skills/adding-a-reference-case/` walks the whole procedure.

Two consequences worth internalising:

- **The suite must run on a clean clone with no reference material present.**
  The tests hard-code transcribed numbers. A check that only runs if you happen
  to hold a particular document is not a check this project can ship.
- **Say plainly what a reader can and cannot re-derive.** The `Reproducible?`
  column marks each case **open** (fetch the document and its deck, check the row
  end to end — today that means Code_Aster only) or **cited** (the number is a
  fact, correctly cited, but you must obtain the source yourself). Three of seven
  are open. That thinness is the headline, not a footnote.

**Cite at thesis precision.** Edition and page or equation number, never bare
author-year. Every citation must resolve — prefer a DOI verified against the
CrossRef API, not a search snippet and not a `curl` of `doi.org`, because ASCE,
ASME, AIAA and ASTM all return 403 to a bare client. Where a source is paywalled,
say so. Where you could not establish something, write **could not determine**
and name what you checked. `docs/references.md` is the bibliography and holds a
closing section of exactly those unresolved items.

**A new check must be demonstrated failing.** Break the thing on purpose, watch
the test go red, and record what you broke in the commit message or the test's
own comment. An assertion that cannot fail reads like evidence and is not.

## 4. The open work

`docs/TODO.md` is the full list, ordered by how much each item would change what
this solver can honestly claim. The short version:

| | Item | Why it ranks there |
|---|---|---|
| **0** | A structure with **both** a published node table and a measured stiffness | The only thing that would move this project from verified to validated. Any structure — a frame, a gantry, a bike, a bookshelf |
| **1** | Widen the publicly reproducible set | 3 of 7 rows are reader-checkable. Code_Aster **SSLL10** and **SSLL12** are the specific next cases, already surveyed |
| **2** | Capability gaps | Partial-span and trapezoidal loads; thermal/prestrain; grounded-mechanism detection in B2; self-weight lumped without its `±qL²/12` end moments |
| **3** | CI depth | One compiler (GCC), no sanitiser job, no `-Werror` |
| **4** | Cross-solver comparison | The PyNite cross-check is a *transcript*, not a test — nothing re-runs it. A Frame3DD `.3dd` reader is the obvious second opinion |

Two findings recorded so nobody re-derives them: **NASTRAN-95** looked like it
would double the open set and does not (no clean linear-static pure-beam
benchmark in its 132 cases, and its paired `.out` is its own output, so agreement
would be code-to-code). **Code_Aster SSLL116** is explicitly a non-regression
case against an earlier Aster run — a scaling exercise, not evidence.

## 5. Traps

- **Do not add a dependency.** Header-only, C++17, standard library. A new
  dependency is a design discussion, not a patch.
- **Do not vendor benchmark decks.** Code_Aster's decks are GPL v3 and Frame3DD's
  are GPL; both can be read and run against, neither can enter this Apache-2.0
  tree.
- **Do not put domain vocabulary in the solver.** It goes in the deck.
- **Do not present a `VERIF` case as validation.** A publishing code's own
  earlier run is not an independent reference.
- **Thresholds are multiples of a computed scale**, never absolute literals —
  except the two documented dimensionless anchors (Nastran MAXRATIO 1e7,
  strain-energy residual ε 1e-6).
- **No emojis** in source, docs or commit messages.

## 6. Licence

**Apache-2.0**, settled deliberately against MIT. The argument is entirely about
**inbound** patents: §5 makes a contribution arrive under the same terms
including §3's patent grant, which MIT has no equivalent of, and this repository
exists to solicit outside corrections. Reasoning in [`licence.md`](licence.md).

Practical obligations: preserve `NOTICE`, mark modified files, and keep GPL-only
material out of the tree. Contributors keep their copyright; there is no CLA.

## 7. Where this code came from

cynistruct was written as the load-path solver inside a private
vehicle-engineering project and separated out to stand on its own. The separation
removed **coupling, not history** — `CHANGELOG.md` records the origin, because
origin is a source and this project cites its sources, and explains what that
origin accounts for in the design (why `weld_bond` is the worked example, why the
units convention is automotive rather than civil).

Nothing about the originating project is required to build, run, understand or
extend this code, and nothing in this repository depends on anything outside it.
