<!-- @design 2026-07-20 — what modelling joints as springs instead of rigid ties
     actually buys, quantified across five load cases, plus the joint-rate
     sensitivity sweep that bridges the shipped ~20% to the literature's 60-70%.
     Reproducible from committed JSON + the plot script. Every benchmark number
     is cited. -->

# What joint springs change: rigid vs weld_bond

> **The direction and the mechanism are real; the magnitude is only as good as
> the joint rates.** This page shows that idealising junctions as rigid
> over-states a frame's stiffness, and that finite joint springs soften it, and
> by which mechanism. It does **not** establish how much any *real* joint
> softens a *real* structure: the `weld_bond` rates driving these numbers are
> physics-grounded defaults tagged `[COUPON-TEST-REQUIRED]`, not measurements of
> anything ([`joint_springs.md`](joint_springs.md) §2.5). A number for a real
> flange needs a coupon test.

## What this measures

The solver models every member-to-member junction one of two ways:

- **rigid** — full moment continuity, the base 12×12 element. This is the
  `k → ∞` limit of every joint model and, per the literature, the **over-stiff
  upper bound**.
- **weld_bond** — a structural-epoxy bondline **in parallel with** resistance
  spot welds/rivets, resolved to per-DOF member-end springs by the joint library
  ([`../data/joints.yaml`](../data/joints.yaml)) and the condensation in
  `joint_condensation.hpp`.

For each of five load cases we solve the **same generic 2-door model** twice
(rigid, then weld_bond) and report the case's stiffness metric for each, the
absolute delta, and the % softening. The scenario/crash cases apply a
mass-driven load that does **not** depend on stiffness, so a softer frame simply
deflects more and its effective stiffness drops — the softening sign is
therefore meaningful for every case.

## The payoff table (generic 2-door placeholder model)

| load case | metric | unit | rigid | weld_bond | delta | % softening (rigid→weld_bond) |
|---|---|---|---:|---:|---:|---:|
| bending | bending stiffness | N/mm | 338.7 | 271.8 | 66.85 | **19.74 %** |
| torsion | torsional stiffness | N·m/deg | 1732 | 1452 | 279.7 | **16.15 %** |
| accel | effective stiffness | N/mm | 7587 | 6242 | 1345 | **17.72 %** |
| frontal | frontal load-path stiffness | N/mm | 7323 | 6048 | 1275 | **17.42 %** |
| roofcrush | roof-crush elastic stiffness | N/mm | 435.1 | 354.8 | 80.37 | **18.47 %** |

Every case softens; the sign is consistent (weld_bond ≤ rigid). Machine-readable
source: [`../reports/joint_payoff.json`](../reports/joint_payoff.json).

![rigid vs weld_bond stiffness per load case](../reports/joint_payoff_bars.svg)

*Bar chart (`../reports/joint_payoff_bars.svg`): each pair is normalized to its
own rigid value (=100 %) because the units differ per case (N/mm vs N·m/deg);
the annotated % is the softening. Absolute rigid values are printed inside the
red bars.*

## What the numbers show — and what they do NOT

**They show DIRECTION + MECHANISM (trustworthy):**

- Rigid joints **over-estimate** whole-frame stiffness; the weld-bond springs
  soften every load path. This is the correct sign and the whole point of the
  upgrade — it matches the field consensus that treating body junctions as rigid
  is the single most important thing a beam solver gets wrong about a
  spaceframe (Chang 1974).
- The softening is largest in **bending** (~20 %) and present in torsion and the
  crash-analog cases — consistent with a bonded/welded flange giving mostly in
  end-rotation (peel/prying) and axial pull-through.

**They do NOT show a magnitude for any real structure (do not over-read):**

- The ~16–20 % here depends entirely on the uncalibrated rates. It is *smaller*
  than the literature's 60–70 % (below) because those rates are **stiff relative
  to the stubby members** of this synthetic 2-door fixture, whereas the
  literature's numbers are for **joint-dominated real bodies** with slender
  members. Change the rates or the member slenderness and the number moves —
  which is exactly what the sensitivity sweep demonstrates.

## The honest bridge — why ~20 % here, not 60–70 %

The automotive-body literature reports that a **rigid** idealization over-states
body stiffness by **~60–70 %** versus the true joint-flexible value
[Chang 1974, *verified*], and that an **uncorrected** bonded model over-predicts
the bonding's torsional-stiffness gain (**+30 % uncorrected vs +22 %** corrected
for real joint compliance) [Kho & Beevers et al. 2001, *probable*] — see the
benchmark discussion in [`joint_modeling_literature.md`](joint_modeling_literature.md) §1.

Our generic-model reduction (~20 % on bending) is **smaller** than that band.
That is not a contradiction — it is the expected consequence of the placeholder
rates being stiff **relative to this fixture's short members** (the joint/member
`EI/L` pairing, joint spec §2.5). To show this properly rather than assert it, we
sweep a scalar multiplier **λ** on the weld_bond rates and record global bending
and torsion stiffness as λ ranges from very soft (λ ≪ 1, joint-dominated)
through the nominal placeholder rate (λ = 1) toward very stiff (λ ≫ 1):

![joint-stiffness sensitivity sweep](../reports/joint_sensitivity.svg)

*Sensitivity plot (`../reports/joint_sensitivity.svg`): global stiffness
reduction vs the joint-rate multiplier λ (log x). The dashed line is the **rigid
asymptote** (λ → ∞, 0 % softening); the ringed marker is the **nominal
placeholder rate** (λ = 1, bending ≈ −20 %); the shaded band is the literature's
**60–70 %** over-stiffness range.*

The sweep makes two things visible and reproducible:

1. **Rigid is the stiff-joint limit.** As λ → ∞ the softening → 0 %: the rigid
   model is literally the `k → ∞` corner of this curve, not a separate model.
2. **Softer (coupon-realistic) rates GROW the reduction into the literature
   band.** At λ ≈ 0.1 — joint rates ~10× softer than the placeholders, i.e.
   moving toward what a compliant real bonded flange in slender members looks
   like — the bending reduction reaches **~70 %**, at the upper edge of the
   Chang 1974 band; torsion reaches **~63 %**. The solver therefore reproduces
   the literature's **mechanism**; the percentage for any real joint is the point
   on this curve set by coupon-calibrated rates, which nobody has supplied yet.

| λ (rate multiplier) | bending softening | torsion softening | reading |
|---:|---:|---:|---|
| 0.01 | 95.5 % | 93.4 % | joint-dominated (near-hinge) |
| 0.1 | 69.8 % | 63.0 % | **in the literature 60–70 % band** |
| 1 (nominal placeholder) | 19.7 % | 16.2 % | our current figure |
| 10 | 2.4 % | 1.9 % | stiff joints, approaching rigid |
| → ∞ | 0 % | 0 % | the rigid idealization |

Full data: [`../reports/joint_sensitivity.json`](../reports/joint_sensitivity.json).

## Reproduce

```bash
cd loadpath
make build
# refresh the JSON from the solver (rigid vs weld_bond + the λ sweep):
./build/loadpath --payoff models/2door_generic.yaml \
    --joints-lib data/joints.yaml --out-dir reports
# redraw the committed SVGs (+ optional PNGs for delivery, not committed):
python3 tools/plot_joint_payoff.py            # SVGs -> reports/
python3 tools/plot_joint_payoff.py --png-dir /tmp/out   # + PNGs
```

The payoff logic is a unit-tested header, `include/loadpath/joint_payoff.hpp`
(smoke test `tests/test_joint_payoff.cpp`: weld_bond ≤ rigid for every case,
finite results, monotone sweep toward the rigid asymptote). The joint library
round-trip is `tests/test_joint_library.cpp`.

## Benchmarks cited

- **Chang, D. C. (1974).** *Effects of Flexible Connections on Body Structural
  Response.* SAE 740041 / SAE Transactions 83 — rigid idealization over-states
  body stiffness **~60–70 %** [*verified*].
- **Kho, A. C. P., Beevers, A., Steidler, S. & Durodola, J. (2001).** *Analysis
  of stiffness of adhesive joints in car bodies.* J. Materials Processing
  Technology — uncorrected bonded model **+30 %** torsional gain vs **+22 %**
  corrected for joint compliance [*probable*].

Both, with confidence flags and the surrounding survey, are in
[`joint_modeling_literature.md`](joint_modeling_literature.md) §1 and §7.
