# Contributing

Corrections are more welcome than features. If a number in this repository is
wrong, that is the most useful thing you can tell us.

Start with [`docs/TODO.md`](docs/TODO.md) — it is ordered by how much each item
would change what this solver can honestly claim.

## Build and test

```bash
make test        # 50 tests, about half a minute
```

C++17, standard library only. No dependencies to install. If a change needs a
dependency, that is a design discussion before it is a patch.

## The four rules

### 1. Cite it, at the precision a thesis would demand

Every formula traces to a source, and the citation names the **edition and the
page or equation number** — not just author and year. "See Cook" is not a
citation; "Cook et al., 4th ed., §2.10" is.

A citation must **resolve**. Prefer a DOI. If a source is paywalled, say so in
the entry rather than leaving a reader to discover it. If a claim rests on
something you could not check, write "could not determine" and name what you
checked — there are worked examples of both at the bottom of
[`docs/references.md`](docs/references.md).

New sources go in `docs/references.md` with an access flag.

### 2. A new check must be demonstrated failing

An assertion that cannot fail is worse than no assertion, because it reads like
evidence. Before you claim a test guards something:

- **Break the thing on purpose and watch the check go red.** Then say so, in the
  commit message or in the test's own comment, naming what you broke.
- If it stays green, the check does not test what you think. Find out why before
  writing anything down.

This is not a formality. The reference-case suite in this repository had seven
mutations injected into the beam element to establish which bug classes it
actually detects, and **one of them was invisible** — corrupting a single
upper-triangle entry, which the `LDLᵀ` factorisation never reads. That gap is
documented rather than papered over, and the symmetry assertion that *does*
catch it lives in a different test. Every check in
[`docs/validation_reference_cases.md`](docs/validation_reference_cases.md)
carries that kind of evidence.

### 3. Never add benchmark material you cannot redistribute

This is the rule that keeps the project publishable, and it is the one most
easily broken by accident.

**Our results are ours to publish; other people's problem statements are not.**

You may read a restricted verification problem, run this solver against it, and
cite it precisely. You may **not** copy its text, its PDF, its input deck, its
figures, or its prose into this repository — not even "just the relevant
paragraph."

Concretely, per source:

| Source | You may | You may not |
|---|---|---|
| **Code_Aster** (GNU FDL docs, GPL v3 decks) | transcribe geometry, materials, loads and reference values freely | vendor the GPL `.comm` decks into this Apache-2.0 tree |
| **NASA / NASTRAN-95** (NASA Open Source Agreement 1.3) | reuse | — |
| **CSI** (licence could not be determined) | transcribe the numbers as facts, citing Cook & Young 1985 p. 244 | redistribute any PDF or text |
| **Ansys** ("proprietary and confidential") | transcribe the closed form, citing Hoff 1956 | redistribute anything |
| **SOFiSTiK** (reproduction forbidden in writing) | transcribe the numeric model | copy one word of the manual |
| **Cast3M** (teaching and public research only) | credit its `EXAC`/`REFE`/`VERIF` taxonomy | accept its licence on this project's behalf, or bulk-download its cases |

When you add a case, add a row to the provenance table in
`docs/validation_reference_cases.md` giving the licence **as found by opening the
document**, and set the `Reproducible?` column honestly:

- **open** — a reader can fetch the reference and its deck and check your row end
  to end. Today that means Code_Aster.
- **cited** — the number is a fact and is cited, but the reader must obtain the
  source themselves.

If in doubt, it is `cited`.

### 4. Say what a thing is, including when it is weak

An honest limitation is worth more than a clean-looking claim, and hiding a
weakness only relocates its discovery.

The vocabulary this project holds itself to:

- **verified** — the code computes what the mathematics says it computes,
  checked against a closed form or a published answer. This solver is verified.
- **validated** — the model has been checked against a physical structure that
  was built, loaded and measured, of the kind the claim is about. **This solver
  is not validated.** Six cases are *compared with measurement*
  ([`docs/published_structures.md`](docs/published_structures.md)); they are
  bolted trusses and an aircraft box, not welded frames or vehicles. Name the
  case and give the difference; do not use the word "validated".
- **`[COUPON-TEST-REQUIRED]`** — a value is an engineering default of the right
  order and the right degree of freedom, and nothing more. Every shipped joint
  rate is one of these.

If your change makes a claim, the claim needs a receipt in the same change: the
assertion you added, the number before and after, or the command whose output
you read.

## Style

- Headers are `include/loadpath/*.hpp`, header-only, one concern each.
- A header comment says what the file is for and what it deliberately does not
  do, before any code.
- Tests drive the **real** production symbols. A test that reimplements the
  thing it is testing proves nothing.
- Thresholds are multiples of a computed scale, never absolute literals — except
  the two dimensionless anchors (MAXRATIO 1e7, ε 1e-6) that match established
  Nastran and Femap practice, which are documented where they appear.
- No emojis in source, docs or commit messages.

## Licence of contributions

The project is Apache-2.0. Under §5 of that licence, anything you deliberately
submit for inclusion is licensed under the same terms unless you say otherwise
in writing — including the §3 patent grant covering your own contribution. That
inbound grant is the whole reason this project is Apache-2.0 and not MIT; the
reasoning is in [`docs/licence.md`](docs/licence.md).

You keep the copyright in your work. There is no CLA.
