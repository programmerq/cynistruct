---
name: adding-a-reference-case
description: Add a published verification problem to cynistruct's reference suite without breaking the licence rule or shipping a check that cannot fail. Use when adding or modifying tests/test_validation_reference_cases.cpp, when touching docs/validation_reference_cases.md, or when considering any third-party benchmark, deck or manual.
---

# Adding a reference case

A reference case is a problem somebody else solved and published, that this
solver is then asserted against. Getting one right is mostly about two things
that have nothing to do with the physics: what you are allowed to copy, and
whether your new assertion can actually fail.

## First: what you may and may not copy

**Our results are ours to publish; other people's problem statements are not.**

You may read a restricted verification problem, run this solver against it, and
cite it precisely. You may not copy its text, PDF, input deck, figures or prose
into this repository — not even one paragraph, not even in a comment.

| Source | Transcribe numbers | Vendor the document or deck |
|---|---|---|
| Code_Aster (GNU FDL docs, GPL v3 decks) | yes | **no** — GPL decks cannot go into this Apache-2.0 tree |
| NASA / NASTRAN-95 (NASA OSA 1.3) | yes | yes |
| CSI (licence could not be determined) | yes, as facts, citing Cook & Young 1985 p. 244 | **no** |
| Ansys ("proprietary and confidential") | yes, citing Hoff 1956 | **no** |
| SOFiSTiK (reproduction forbidden in writing) | numeric model only | **no**, not one word |
| Cast3M (teaching and public research only) | credit its EXAC/REFE/VERIF taxonomy | **no**, and do not accept its licence on the project's behalf |

Whatever you read the numbers out of stays out of this repository — no PDF, no
deck, no scan, no quoted paragraph, not in `docs/`, not as a test fixture.
Transcribe the values into the test and cite the source precisely; that is the
whole mechanism. The test hard-codes the transcribed numbers, so `ctest` passes
on a clean clone with **no** reference material present, and it must stay that
way: a check that only runs if you happen to hold a particular document is not a
check this project can ship.

## Second: classify the reference honestly

Two independent axes. Both go in the tables.

**Reference strength** (Cast3M's taxonomy, credited):

- `EXAC` — an independent closed-form or analytical answer.
- `REFE` — an independent published bibliographic answer (a textbook, a standard,
  another code's validation file).
- `VERIF` — **no independent reference**; the "answer" is the publishing code's
  own earlier run. Agreeing with one of these proves nothing about correctness.
  Code_Aster's SSLL116 and every NASTRAN-95 demonstration problem are in this
  class. They are scaling exercises. Do not present one as validation.
- `MEAS` — physically measured on a rig. Eleven structures, all in
  `docs/published_structures.md`. Report the difference; never tune to it.

**Reproducibility** (the `Reproducible?` column):

- **open** — a reader can fetch the reference and its deck and check your row end
  to end. Today that means Code_Aster only.
- **cited** — the number is a fact and is cited, but the reader must obtain the
  source themselves.

If in doubt, it is `cited`.

## Third: declare the tolerance before you run

Declare the agreement bar **before** the first run, and by class — one global
tolerance erases the only distinction that matters, whether a difference is
floating-point noise or a difference of physics.

| Class | When | Bar |
|---|---|---|
| identical idealisation | your model is mathematically the same problem | 1e-9 relative |
| printed precision | the reference is quoted to N significant figures | half a unit in the last printed place |
| different idealisation | the reference solves a problem you cannot pose | 5 % — **and the difference must be explained, not tolerated** |

Retro-fitting a tolerance to the answer you got is the failure this rule exists
to prevent.

## Fourth: prove the assertion can fail

**A check that cannot fail is worse than none, because it reads like evidence.**

Break the element or the solver on purpose, rebuild, and confirm your new
assertion goes red. Record what you broke and what happened, in the test comment
or the commit message.

The existing suite did this with seven mutations to `beam_element.hpp` and found
that **one bug class is invisible to it** — corrupting a single upper-triangle
entry, which `ldlt` never reads. That gap is written down rather than hidden, and
the symmetry assertion that does catch it lives in `test_beam_element_local`.
There is also a worked lesson about coverage: the first draft of the suite posed
every case in the global X-Z plane, which never touches the local x-y bending
block, so a whole family of sign mutations passed. CSI 1-018 is now run twice,
once in each principal plane, for that reason.

## Fifth: write the row

Add to `docs/validation_reference_cases.md`:

1. a results row with reference strength, reproducibility, quantities compared,
   worst relative difference, bar and outcome;
2. a provenance row giving the licence **as found by opening the document**,
   quoted verbatim where quotable;
3. a short section explaining anything that did not simply agree.

If the case cannot be posed at all, say so and say why — a capability finding is
a result. If the reference itself looks wrong, do not quietly adjust; establish
it independently and publish the argument. This repository has done both: it
traced SSLL11's residual to Code_Aster's published value rather than to the
solver, and it found an error in EDF's published `u_z` for one SSLL14 load case
using the note's own internal additivity.
