---
name: running-the-suite
description: Build cynistruct and run its tests, and interpret what passing does and does not mean. Use whenever you are about to claim the solver works, whenever a change touches include/ src/ tests/ or data/, and before writing any sentence containing the word "validated".
---

# Running the suite

## The commands

```bash
make test                  # configure, build, run all 50 tests. About half a minute.
make test ARGS=<regex>     # focused, e.g. make test ARGS=validation
make build                 # build without running
make clean                 # remove build/
./build/test_validation_reference_cases    # prints the full results table
```

C++17 and the standard library. No dependencies to install, no network access
needed, no reference material needed on disk — the reference-case test hard-codes
the transcribed numbers, so a clean clone passes.

**A run of about half a minute is normal.** If `make test` is slow, something is
rebuilding that should not be.

## Reading a failure

The suite is closed-form assertions, not snapshots. A failure names the quantity,
what the solver produced, and what the reference says. There is nothing to
"re-bless" — if a number changed, either the physics changed or something broke.

Two failure shapes are worth recognising:

- **"factorisation goes indefinite"** — the stiffness matrix stopped being
  positive definite. Usually a sign error in the element matrix, not a
  conditioning problem.
- **A cluster of assertions failing at once** in
  `test_validation_reference_cases` means an element-level defect. A single
  assertion failing usually means a case-specific mistake.

## What passing means

**Verified: the code computes what the mathematics says it computes.** Seven
published reference answers are reproduced, several to floating point, and seven
deliberate mutations were injected to establish that the suite can actually fail.

## What passing does NOT mean

**It is not validation.** Most reference cases are idealised textbook frames.
Eleven structures are compared with measurements (`docs/published_structures.md`), and
they are bolted trusses, aircraft boxes and flat panels. **None is a welded frame or a
vehicle.**

Never write that this solver is "validated", and do not let a document drift into
implying it. The distinction is in `CONTRIBUTING.md` under rule 4, and closing it
is item 0 in `docs/TODO.md`.

Two more things a green suite does not tell you:

- **The joint rates are uncalibrated.** Every shipped `weld_bond` rate is tagged
  `[COUPON-TEST-REQUIRED]` — an engineering default of the right order and
  degree of freedom, nothing more (`docs/joint_springs.md` §2.5). Stiffness
  numbers from a `weld_bond` run are comparative, not absolute.
- **The cross-solver comparisons skip unless their solver is installed.**
  `pynite_compare` and `frame3dd_compare` (and their self-tests) report as
  skipped without PyNite or a `frame3dd` binary, which includes CI. A green
  suite there says nothing about them; install the solver and run them.

## Before saying the work is done

Run `make test` and read the output. Then check the claim you are about to make
against the two sections above.
