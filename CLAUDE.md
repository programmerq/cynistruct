# cynistruct — working notes for agents

A dependency-free C++17 direct-stiffness solver for 3D space frames. Public,
Apache-2.0, actively seeking outside contributions and corrections.

**New here?** [`docs/agent_brief.md`](docs/agent_brief.md) is the cold-start
brief — what the solver does, what is verified versus validated, the citation
policy and the open work, in one pass. Then `README.md` and `docs/TODO.md`.
Three skills in `.claude/skills/` cover the recurring tasks:
`running-the-suite`, `citing-a-source`, `adding-a-reference-case`.

## The five things that get this project wrong

1. **Verified is not validated.** Eleven structures in `models/published/` are compared
   with measurements: five bolted trusses, two riveted or bolted aircraft boxes, a
   stiffened panel, and three sets of flat laminated or sandwich plates. **None is a welded frame or a vehicle.** Say "compared with measurement" and name the case; never
   write "validated" about this solver. `docs/TODO.md` item 0.

2. **Cite at thesis precision.** Edition and page or equation number, never bare
   author-year. Every citation must resolve — prefer a DOI, verified against the
   CrossRef API, not a search snippet and not a `curl` of `doi.org` (publishers
   return 403 to bare clients). Where a source is paywalled, say so. Where you
   could not establish something, write **could not determine** and name what you
   checked.

3. **A check must be demonstrated failing.** Break the thing on purpose, watch it
   go red, and record what you broke. An assertion that cannot fail reads like
   evidence and is not.

4. **Never redistribute third-party benchmark material.** Our results are ours to
   publish; other people's problem statements are not. Read it, run against it,
   cite it — never copy its text, PDF or deck into this repository. The per-source
   table is in `CONTRIBUTING.md` rule 3.

5. **The joint rates are uncalibrated.** Every shipped `weld_bond` rate is
   `[COUPON-TEST-REQUIRED]` — an engineering default of the right order and
   degree of freedom, nothing more (`docs/joint_springs.md` §2.5). Results from a
   `weld_bond` run are comparative, never absolute.

## Build

```bash
make test        # 51 tests, about half a minute. No dependencies, no network.
```

## Conventions

- Header-only under `include/loadpath/`, one concern per header, C++17 and the
  standard library only. A new dependency is a design discussion, not a patch.
- A header comment says what the file is for **and what it deliberately does
  not do** before any code.
- Tests drive the real production symbols. A test that reimplements what it
  tests proves nothing.
- Thresholds are multiples of a computed scale, never absolute literals — except
  the two dimensionless anchors (Nastran MAXRATIO 1e7, strain-energy residual
  ε 1e-6), documented where they appear.
- Design decisions carry `@design <date>`. Inferences carry `@inferred <date>`.
- No emojis anywhere.
