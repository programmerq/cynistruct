# Changelog

## Where this code came from

cynistruct was written between 2026-07-20 and 2026-07-30 as the load-path solver
inside a private vehicle-engineering project, and then separated out to stand on
its own. The separation removed **coupling**, not **history** — this section is
the history, because origin is a source and this project cites its sources.

What that origin explains about the design:

- **The solver core was already domain-free**, deliberately and from the first
  commit. The application-specific parts lived in the input deck, never in the
  code, and a test (`test_vehicle_agnostic`) asserted that a deck carrying
  semantic tags solves byte-identically to one without. Separating the two was
  therefore an editing job on comments, titles and one alloy record — not a
  rewrite.
- **The joint-spring work exists because bonded and weld-bonded joints were the
  dominant uncertainty in that project.** That is why `weld_bond` is the shipped
  worked example rather than, say, a bolted steel connection, and why the
  literature survey in `docs/joint_modeling_literature.md` leans on automotive
  body-in-white sources.
- **The units contract is N-mm-MPa with mass in tonne**, which is the automotive
  and general-mechanical FE convention rather than the civil-engineering one.
- **"Informs, does not certify"** is a phrase inherited verbatim. It was true
  there and it is true here.

Nothing about the originating project is required to build, run, understand or
extend this code, and nothing in this repository refers to it.

## 2026-12-31 — when a composite layer first fails

- A material with a grain can carry five strengths, and reports then say how many times the load
  the first layer fails at, where, and how: fibres or matrix, pulled or pressed
  (`include/loadpath/layer_failure.hpp`, Hashin 1980). Layers without strengths are counted, not
  passed. In JSON each of `layers` gains `judged`, `fails_at` and `fails_by`.
- Compared with NASA TP-1081, one carbon-epoxy sheet pulled at seven angles to its fibres: 18% below
  to 11% above, mean 5% below (`docs/published_structures.md`).

## 2026-12-30 — laminates and sandwich panels

- `laminates:` describes bonded layers, and `panels:` and `shells:` take `laminate:`
  in place of a thickness and material. Materials can have a grain (`E1_MPa` and so on).
- They count in stiffness, buckling, mass, self-weight and frequencies. Reports and
  the JSON (`layers`) give the largest stress in each layer. No strength check.
- Four decks from three published reports: graphite-epoxy plates whole and with a
  hole, and sandwich plates in compression and under pressure.
- Fixed: `--buckling` could report a factor near 1e17 for a structure that only bends,
  from rounding. It now says nothing buckles.
- `--frequencies --no-drumming` finds the structure's own modes, its panels carried along
  without vibrating themselves. Every mode now says how much of the mass moves with it.
- `--diagnose` no longer calls a sound frame of long thin members a mechanism. It compared
  N/mm with N.mm; each direction is now judged against its own stiffness.
- Large solves run 2 to 3 times faster: the factor takes eight rows at a time. Same
  answers to rounding, no new dependency.
- `--frequencies` finds the free motions of a structure whose supports do not hold it, such as
  half a free body, when some of its joints are very stiff. It used to list them as
  frequencies near zero and stop, or set its search from the joints and miss the lowest ones.
  Near what rounding allows it now says the answer is not to be used.
- `--buckling` and `--frequencies` leave stubby members whole. Cutting up thousands of
  short joint ties ran a large sheet structure out of memory.
- `experiments/plate_holes.py` compares all 40 plates of NASA TP-3007 with their measured
  stiffness, and a closed form for a small hole is now a test. The gap lies in the tests.
- `experiments/skins.py`: the invented shapes in other skins of the same mass.
- For users of the headers: `shellMass()` takes a `SheetMass`, and `meshPanel()` a
  `Shell` to copy, in place of density, thickness and material.

## 2026-12-27 — sheet metal

- A four-node shell element: `shells:`, `shell_loads:`, and `panels:`, which mesh
  a sheet between four nodes and join it to its neighbours and stiffeners.
- Members take `offset_mm`, to sit a stiffener off a sheet.
- Sheets count in mass, self-weight, combinations, diagnostics, reports and
  pictures. The JSON gains `shells` when a deck has any.
- The NACA box is rebuilt with its skins as sheet and compared with its test.
- Reports estimate the load that buckles each panel, and call the stiffness an
  upper bound once any panel is past it. `bay_mm` sets the distance between supports.
- `--buckling` finds the loads that buckle the whole structure, members and sheets
  together, and counts independently that none was missed.
- The solve itself is still linear.

- Two more published structures, both buckled in a test: a NACA box stiffened by
  posts and NACA stringer panels.
- `--frequencies` finds natural frequencies, held or free. The NASA TM-4371 truss
  now carries its masses, and its six measured frequencies are matched within 2.5%.
- `--modes` now refuses anything but 1 to 20.
- `experiments/`: fourteen invented structures and a thickness sweep, with what they
  showed in `docs/findings.md`.

## 2026-12-25 — section shapes and combined stress

- Sections can be given as a shape (`round_tube`, `round_bar`, `rect_tube`,
  `rect_bar`, `thin_wall`) and their stiffness is worked out. `--section` does
  the same from the command line.
- Reports give each member's peak stress from axial force, bending and torsion
  together, where its section has a shape. Yielding only: no buckling, welds or
  holes. The JSON gains `peak_normal_stress`, `torsion_shear`, `von_mises`,
  `peak_x` and `combined_utilization`; `utilization` is still axial alone. The
  text report's old `util=` is now `util_axial=`.
- Fixed: a tapered member's axial stress used the area at its `from` end, not
  the smaller end, so it read low when the member narrowed.
- `models/tube_frame.yaml` gives its tubes as shapes. Its results are unchanged.

## 2026-12-24 — structures that were built and tested

- `models/published/`: eight decks from published reports, compared with the
  printed results by `test_published_structures`. Five NASA trusses and a
  riveted NACA monocoque box were load tested; two frames come from another code.
- These are the first comparisons with measurement here. The solver
  lands within about 12% of them, usually too stiff in bending and either way in
  twist, close to the authors' own models. None is welded and none is
  a vehicle, so it is still verified, not validated.
- Details, assumptions and one known blind spot: `docs/published_structures.md`.

## 2026-12-24 — named case points, refused results, a tube frame

- `case_points:` names the nodes a load case acts on. Without it a case still
  guesses from the model's extents, and now refuses when the guesses collapse
  onto one node. That collapse used to print an infinite stiffness and exit 0.
- Load cases and `--solve` refuse near-mechanisms, unbalanced reactions and
  zero movement. A near-mechanism used to report deflections of 1e11 mm.
- Load cases refuse a deck with its own supports or loads, which they used to
  add to silently.
- The torsion couple's arm is the spacing of the two loaded nodes. It was the
  model's full width, which overstated the stiffness of any frame wider than
  its axle nodes. Models whose axle nodes are the widest are unchanged.
- `models/tube_frame.yaml`: an original welded steel tube chassis, 24 nodes and
  65 members. 4338.73 N.m/deg in torsion; PyNite 3.0.0 gives 4338.726.

## 2026-12-24 — brought up to date with the working copy

After the separation, development carried on in the copy inside the originating
project. That work is now here, and **this repository is the main copy**:
partial-span and trapezoidal loads, initial strains and temperature, skew
supports, self-weight with its end moments, load combinations, tapered members,
a coupled 6x6 joint block, mechanism detection on supported frames, a skyline
solver, `--solve`, scripted PyNite and Frame3DD comparisons, three more
Code_Aster reference cases, and sanitiser and MSVC lanes in CI. The suite went
from 27 tests to 39.

One change was made on the way in: a datum-reference test used point names and
coordinates from the originating project; they are now invented.

## 2026-07-30 — separated out

**Removed, being coupling rather than substance:**

- All application-domain identity from the code, comments, output titles, data
  files and documentation.
- **Four disclaimers of the form "this is not X-specific."** They were deleted
  rather than reworded: a denial of provenance is meaningless in a repository
  that was never about X, and it drags the name it denies into the reader's
  head. The invariant they were gesturing at is now **enforced** instead. Both
  SVG emitters and the HTML report have their captions asserted *exactly*, and
  the SVG captions are built from the input deck rather than compiled in — so
  hard-coding any name into a title breaks a test. Demonstrated failing by
  hard-coding a fictitious vehicle name into both renderers: three assertions
  went red, including one proving the caption still follows the deck's own
  `archetype:` tag.
- The `c210-t6` alloy record. It was an unresolvable designation read off one
  manufacturer's service manual, with every property borrowed from A356-T6 and a
  `source_note` that was entirely about that vehicle's archaeology. Its removal
  cost the `test_alloys_data` suite a case, so that case was replaced by a
  **generalised** invariant: every alloy record must carry a substantive
  `source_note` and a `confidence` flag, and any record with `proxy_for` must be
  low-confidence and numerically match the record it proxies. That check now
  applies to every future entry rather than to one.
- A requirements dossier about the state of structural-analysis software in 1994
  and how two specific in-house tools measured against it. Program history, not
  solver documentation.

**Added:**

- `LICENSE` (Apache-2.0), `NOTICE`, and `docs/licence.md` recording why
  Apache-2.0 rather than MIT — the argument is entirely about the inbound patent
  grant for contributions. Carried as an open question, and settled on
  Apache-2.0.
- `CONTRIBUTING.md` — the citation standard, the rule that a check must be
  demonstrated failing, the licence constraint on adding benchmark material, and
  the difference between *verified* and *validated*.
- `docs/references.md` — every source with an identifier that resolves. Each DOI
  was checked against the CrossRef API (author, year and title returned), not
  against a search-result snippet. Two errors were caught doing this: SAE 910548
  was credited to "Honda R&D" as a corporate author when CrossRef returns
  Komatsu, and the DOI initially guessed for Mundo et al. 2009 belonged to an
  unrelated paper.
- `docs/joint_springs.md` — the joint-spring contract. `joint.hpp`,
  `data/joints.yaml` and `test_joint_springs.cpp` all cited section numbers in a
  spec file that had never been committed; that document now exists, in this
  repository, reconstructed from the code it governs and re-cited. The same
  applies to two other dangling spec references, now pointed at
  `docs/formulation.md` and `docs/validation.md`.
- `docs/TODO.md` — the gaps, led by the one that matters: **no reference case
  anywhere here is a real structure that was built, loaded and measured.**
- A `Reproducible?` column on the reference-case table, splitting the seven
  published cases into the three a reader can check end to end and the four that
  rest on documents this project may cite but not redistribute.
- `.github/workflows/ctest.yml`. The suite ran in under half a second and
  nothing ran it automatically.
- `.claude/` — skills for an agent working in this repository.

## Before the separation

Condensed from the originating project's history; the dates are when the work
landed there.

### 2026-07-29 — distributed span loads, full 6-DOF joint springs

Span loads (`member_loads`) with global or local direction. Joint springs
generalised from per-block Monforton–Wu end-fixity factors to exact static
condensation of the spring extensions, which lifted two refusals: a rotational
spring may now sit on a shear-flexible (Timoshenko) member, and a finite
shear-translation spring is accepted. Modified fixed-end forces fall out of the
same algebra. Monforton–Wu survives as the test oracle, agreeing to 1e-12.

Consequence: **CSI verification example 1-008 became expressible and reproduced
to 6.9e-16**, with all four of its published decomposition terms — beam bending,
beam shear, moment-spring rotation, shear-spring translation — matching
individually rather than summing to a lucky total.

### 2026-07-28 — seven published reference answers

Code_Aster SSLL11, SSLL14, SSLL110; CSI 1-018; Ansys VM217; SOFiSTiK BE1, all
asserted by one test. SSLL14 reproduces F. Voldoire's 31-page hand derivation
across 24 quantities. Two findings came out of it: **SSLL11's residual belongs to
the published reference, not to this solver** (a from-scratch check agrees with
us to 1.2e-15 while Code_Aster's own published value sits further from analytic),
and **one of EDF's published `u_z` figures for SSLL14 is contradicted by the
note's own internal additivity.**

Seven deliberate mutations were injected into the beam element to establish which
bug classes the suite detects. Six were caught. The seventh — corrupting a single
upper-triangle entry — is invisible by construction, because `LDLᵀ` never reads
the upper triangle; that bug class is caught by the symmetry assertion in a
different test, and the gap is recorded rather than hidden.

### 2026-07-21 — joint springs, joint library, diagnostics B2

6-DOF member-end springs; the data-driven joint-class library; the cyclic-Jacobi
eigensolver and the rigid-body-versus-mechanism classification, with its scope
limits documented as limits.

### 2026-07-20 — the solver

The locked beam formulation, the direct-stiffness solve, the YAML-subset reader,
the reporting and SVG output, the completeness diagnostics B1/B3/B4/B5, and the
independent PyNite cross-check (worst relative difference 7.27e-12, with an
explicit note that the independence is at the implementation level and not the
formulation level).
