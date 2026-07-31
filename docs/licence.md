# Licence: Apache-2.0, and why not MIT

The repository ships **Apache-2.0**. The choice was carried as an open question
against MIT and was **settled on Apache-2.0**; this page is the reasoning,
because the alternative was close and the decision turns on one clause.

## The short version

Both licences grant everything a user of a beam solver could want: use, modify,
distribute, sell, sublicense, no copyleft. On *use* they are equivalent.

They differ on **patents**, and that difference runs in the direction this
project cares about — **inbound**, from contributors.

| | MIT | Apache-2.0 |
|---|---|---|
| Copyright grant | yes | yes |
| Express patent grant from contributors | **no** | **yes** (§3) |
| Contributions default to the project's licence | not stated | **yes** (§5) |
| Patent-retaliation termination | no | yes (§3) |
| Requires preserving a NOTICE file | no | yes (§4d) |
| Requires marking modified files | no | yes (§4b) |
| Length | ~170 words | ~1600 words |
| Compatible with GPLv2-only | yes | **no** |
| Compatible with GPLv3 | yes | yes (one-way) |

## Why the patent grant decides it here

The solver core is 1960s public mathematics — Przemieniecki's space-beam element,
Monforton and Wu's semi-rigid condensation, Guyan reduction. The patent surface
of *what is here today* is negligible, and if that were the whole picture MIT
would win on brevity.

It is not the whole picture. **This repository exists to solicit outside
contributions and corrections.** The realistic patent exposure is not in the
existing code; it is in a future contribution from somebody employed by a
structural-analysis software vendor, whose employer holds patents in exactly this
field. Under MIT, no patent licence flows with that contribution at all: the
copyright is granted and the patent rights stay entirely with the employer, who
could later assert them against everyone downstream. Under Apache-2.0 §5, a
contribution is submitted under the same licence unless explicitly stated
otherwise, and §3 makes each contributor grant a patent licence covering their
own contribution.

That is not a hypothetical distinction for a project whose whole ask is "send us
corrections." It is the single reason to prefer the longer licence.

## What Apache-2.0 costs

1. **Ceremony.** A `NOTICE` file to preserve and a requirement to mark modified
   files. Both are one-time.
2. **GPLv2-only incompatibility.** Apache-2.0 code cannot be combined into a
   GPLv2-only project. It *is* compatible with GPLv3 in the one-way direction.
   The neighbours here are Frame3DD (GPL-3.0-or-later), Code_Aster (GPL v3) and
   PyNite (MIT) — none of them GPLv2-only — so the practical cost of this is
   close to zero today.
3. **"Most permissive" reads as MIT.** If permissiveness is measured in words
   and conditions, MIT is the more permissive licence and Apache-2.0's
   patent-retaliation clause is a condition MIT does not have. Apache-2.0 grants
   strictly more rights (it adds patents); it also asks for slightly more
   process.

## Reversing it

Recorded because it is a fair question to ask of any licence choice, not because
this one is still open. Nothing in this repository depends on the choice, and
reversing it would be:

1. replace `LICENSE` with the MIT text,
2. delete `NOTICE` (or keep it — it is useful documentation either way),
3. update the licence line in `README.md` and in this file.

There are no per-file licence headers to sweep, no `SPDX-License-Identifier`
lines in the sources, and no dependency whose licence constrains the choice —
the solver links nothing but the C++ standard library.

## What the licence does not cover

The licence governs **this code and these documents**. It does not, and cannot,
grant anything over the third-party verification problems this project measures
itself against. Those are cited, never redistributed — see `NOTICE` and
[`validation_reference_cases.md`](validation_reference_cases.md).
