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
| `test_equilibrium` | 3D global + nodal equilibrium | Σ(loads)+Σ(reactions)=0 (force & moment about origin); joint force/moment balance | Cook §2.9; MGZ §5.2 | PASS |

## I/O, reporting, frame, and load-case layer

| Test | What it pins | Assertion | Status |
|---|---|---|---|
| `test_yaml_lite` | YAML-subset parser | nested maps/seqs, flow collections, comments, typed scalars, null, quoted-colon strings | PASS |
| `test_model_io` | model loader feeds the real solver | parsed cantilever reproduces `δ_z = PL³/3EIy` AND the programmatic displacement vector DOF-for-DOF; serialize→parse round-trip stable; datum-ref + wrong-units errors raised | PASS |
| `test_alloys_data` | cited alloy table integrity | `data/alloys.yaml` parses via yaml_lite; cited numbers verbatim; every record carries a substantive `source_note` + a `confidence` flag, and any `proxy_for` record is low-confidence and numerically matches what it proxies | PASS |
| `test_report` | text + JSON reporting | bar-in-tension axial = P, σ = P/A, util = (P/A)/yield; JSON round-trips through yaml_lite; reaction_total+applied_total = 0 (force); reacted Fx = −P | PASS |
| `test_frame_gen` | generic 2-door generator | non-mechanism solve; `globalWrench(reactions)+globalWrench(applied)=0` in all 6; serialize→parse→solve stiffness stable | PASS |
| `test_loadcases` | bending / torsion / point | finite, sign-sensible stiffness in the right units; 2× load → 2× deflection; stiffness load-independent (linearity) | PASS |
| `test_svg_view` | HTML/SVG artifact | self-contained (no external src/stylesheet/cdn); a `<line>` per member per view; load-path colouring; KPI + honesty note present | PASS |

## Independent oracle cross-check (DONE — @design 2026-07-20)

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

### Adversarial code audit (@design 2026-07-20)

Three independent adversarial audits read the solver source through orthogonal
bug-class lenses. Result: **no correctness defect found.**

| Lens | What it hunted | Verdict |
|---|---|---|
| signs + stiffness | element-matrix term signs, `k_local` construction | clean |
| DOF + assembly | node→DOF mapping, scatter/gather, BC partitioning | clean |
| units + transform | unit consistency, direction-cosine triad, congruence | one **minor** robustness nit (below) — no numeric impact |

**Known-and-accepted (minor, no numeric impact):** the units+transform lens
flagged that the vertical-member degeneracy fallback in `beam_element.hpp`
(≈ lines 169–171) hardcodes the substitute reference axis to global **+X**
rather than picking the global axis *least* aligned with the member direction.
This is only reachable in a **pathological user-supplied input**: a member
parallel to global +X **and** an explicit `refVector` also ~parallel to +X — in
which case the code throws "degenerate triad" instead of orienting the element.
It does **not** affect any shipped model: the default reference vector is +Z, so
every real member (including all axis-aligned 2-door members and vertical
members) builds a well-conditioned triad, and the oracle cross-check above
confirms the transform to 1e-13. Accepted as a hardening opportunity (make the
fallback data-driven: choose the basis axis minimizing `|e_x·axis|`), tracked
separately from this validation; not a blocker.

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
| B2 | rigid-body vs mechanism eigen-analysis (support-free decks) | E (free beam 6/0), F (triangle 6/0), G (hinge 6/1 → mechanism), H (`expected_rbm` guard), **I (near-singular non-fatal)** |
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

1. **B2 runs only for support-FREE decks.** It is entered only when B1 flags a
   support-free deck rank-deficient with no negative pivot — exactly when the
   reduced free block *is* the whole unconstrained `K`. A **grounded** deck keeps
   its B1-level verdict (`floating_ok` / `under_constrained` / `indefinite`) and
   its mode counts stay at the `-1` sentinel, which here means **"deliberately
   skipped"**, not "not yet computed". The JSON carries `"modes_computed": false`
   and the text stream prints a note so a consumer is never misled.

2. **The spec §B2 flagship grounded-hinge mechanism case is NOT reachable
   today** — a known, deliberately-deferred gap. Detecting a mechanism in a
   *grounded* frame needs a leftover-support / grounded-mechanism analysis (the
   unconstrained-`K` null space no longer equals the free block's). That work is
   **deferred by @design 2026-07-21 claude**; this doc is its tracking record, and
   the `diagnose()` comment at the `runModes` gate points here. Until it lands,
   the mechanism verdict is only produced for support-free decks (cases G, I).

3. **Single global-centroid generator `R` → a disconnected second body reads as
   6 "mechanisms".** The classifier deflates ONE six-column rigid generator set
   about the whole structure's centroid. A genuinely disconnected second body and
   one body with six internal hinges are therefore **indistinguishable** — both
   land 6 extra zero-energy modes orthogonal to `R`, counted as "mechanisms".
   This layer honestly reports the *count* and defers the topological
   interpretation to the caller via `expected_rbm` (a declared two-body deck sets
   `expected_rbm = 12`, so it is not false-flagged; verified in the oracle set).

4. **A detected mechanism can be MASKED under a `floating_ok` verdict** when the
   total zero-energy count does not exceed `expected_rbm`. The mechanism is still
   in `n_mechanisms` and the mode list — consumers must inspect those fields, not
   the top-line verdict alone.

5. **Near-singular cross-check is non-fatal (audit major fix, 2026-07-21).** The
   near-zero eigen count (authoritative) and the zero-pivot inertia count are
   compared within ONE shared near-zero band (`|x| < kZeroEigRel·λmax`) so they
   are commensurate. For a genuinely near-singular model a soft-but-real mode has
   a near-zero eigenvalue while its LDLᵀ pivot is not correspondingly small, so
   the two counts can still legitimately disagree; the disagreement is **recorded
   as a `spectral_inertia_disagreement` finding** and classification proceeds on
   the eigen count — it never throws (regression test: case I). The eigensolver
   also exposes a `converged` / `off_norm` telemetry so a non-converged
   decomposition is surfaced (`eigensolver_unconverged`) rather than trusted.
