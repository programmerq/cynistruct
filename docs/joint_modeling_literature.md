<!-- @design 2026-07-21 claude — owner-facing literature review of bonded/adhesive
     and mechanically-fastened joint load-path modeling, written to steer the
     loadpath solver's member-end joint-stiffness upgrade. Every non-obvious
     claim carries an inline citation; confidence flags (verified/probable) are
     carried through from the six source research passes and summarized in §7.
     This doc INFORMS the solver design; it does not certify anything. -->

# Joint Modeling for the Load-Path Solver — a Literature Review

**Purpose:** explain how bonded (and riveted/bolted) joints change a
spaceframe's load-path calculation, survey how the field has modelled them from
the 1940s through today, and lay out a concrete, staged upgrade path for a
from-scratch 3D direct-stiffness beam solver.

**Standing honesty statement.** This solver informs and checks a frame's load
path and stiffness. It does not certify anything, and nothing below changes
that. The joint-stiffness work described here is about making the numbers *less
wrong and honestly bounded*; the thing that would actually validate them is a
physical coupon test.

A note on jargon: the joint-modeling world is dense with acronyms. Each is
glossed in plain language on first use.

**Quantified follow-through.** The rigid-vs-weld_bond comparison this review
motivates is built and measured — see
[`joint_stiffness_payoff.md`](joint_stiffness_payoff.md), which reports the %
softening across five load cases and a joint-rate sensitivity sweep showing our
placeholder ~20 % grows into the 60–70 % band (§1 below) as the rates soften
toward coupon-realistic values. The direction-dependent joint library those
numbers resolve from is [`../data/joints.yaml`](../data/joints.yaml).

---

## 1. Why joints are the hard part

In a bonded aluminium spaceframe, **the adhesive bondline — not the extruded
tube — frequently governs how stiff the whole structure is.** The tubes are
stiff and their behaviour is textbook; the thin glue line where two tubes meet
is comparatively soft, and because every load path in the frame must cross
those joints, the joints set the global answer. This is not a small correction.
The single most important thing a beam solver can get wrong about a spaceframe
is to treat its joints as rigid.

The size of the error is documented. In automotive body engineering the
consensus, tracing to D.C. Chang's foundational 1974 work, is that idealizing
sheet-metal body junctions as rigid **overstates** the body's stiffness by on
the order of 60–70% versus the true joint-flexible value [Chang 1974, *verified*].
For adhesive joints specifically, a 2001 study of a vehicle plenum-chamber
substructure found that an uncorrected shell-solid model predicted a **+30%**
torsional-stiffness gain from bonding, but the same model corrected for real
joint compliance predicted only **+22%** — roughly a 27% relative
over-estimate of the joint's contribution when compliance is ignored
[Kho/Beevers et al. 2001, *probable*]. A separate concept-modeling study
(2014) bracketed the two failure modes directly: rigid "spider" joints
(a stiff multi-point tie) drove global natural frequencies **above** the
detailed-model truth, while untuned reduced-stiffness springs drove them
**−15.2%** (torsion) and **−10.9%** (bending) below it — and since global
stiffness scales roughly as frequency squared, that is a ~30% stiffness band
that swings entirely on how the joint is idealized [De Gaetano/Mundo et al.
2014, *probable*].

The physics of *why* a bonded lap is soft is worth internalizing, because it
tells us what to model. Load does not transfer uniformly along an overlap: it
concentrates within a short distance of each end and leaves the middle of the
overlap nearly unloaded — the classic **shear-lag** picture (the two bonded
parts stretch by different amounts, and the glue carries that difference in
shear) [Volkersen 1938, *probable*]. Worse, a *single*-lap joint carries its
load along an offset line, so pulling on it also **bends** it: axial tension
induces local rotation and a through-thickness "peel" stress that often
initiates failure and adds a rotational softness a rigid model cannot see
[Goland & Reissner 1944, *verified*]. The practical upshot for us: a real
bonded joint is a finite spring — soft in shear, softer still in
peel/rotation, and directionally biased — sitting in series with two stiff
tubes. A rigid joint is the infinitely-stiff limit of that spring, so a
rigid-jointed model's global torsional and bending stiffness is an **upper
bound**. Finite springs are implemented now (the v1 stage of §6 has landed);
what has not landed is a *calibrated* rate, so the numbers remain comparative
rather than absolute.

---

## Weld-bonding: when the joint is two mechanisms in parallel

Section 1 treats the joint as a single adhesive bondline — a lap in shear plus
peel. A large class of production sheet-metal bodies is not that. In
**weld-bonding**, a structural adhesive is laid into the flange *together with*
resistance spot welds or rivets, so the bondline and the discrete fasteners carry
load **side by side across the same flange**.

In spring terms the member-end joint must then represent a **parallel system**:
an adhesive shear-lag/peel spring in parallel with a fastener-flexibility spring.
Parallel springs add, so a weld-bond is **stiffer and far more redundant than
adhesive alone**. The two mechanisms also do different jobs. The spot welds or
rivets set the initial small-displacement stiffness and give a discrete,
fail-safe load path even if the bondline degrades. The adhesive spreads load
along the whole flange — relieving the fastener end-peaks — and supplies the peel
and rotational coupling that discrete fasteners alone cannot carry.

The consequence for populating rates: pure Volkersen/Goland-Reissner shear-lag
(§2a) is a **lower-bound component** of a weld-bonded joint — the adhesive share
only. Fastener-flexibility formulas (§3) alone are the other component and miss
the bondline's rotational coupling entirely. Populate both and add them; see
[`joint_springs.md`](joint_springs.md) §2 for the shipped worked example, and
calibrate (§6 v2) against a coupon of the *actual* flange, adhesive and fasteners
together, not an adhesive-only lap.

The two contrasting idioms in §2b are the endpoints this sits between: an
all-bonded extruded chassis puts nearly all joint compliance in one epoxy
bondline, while a cast-node space frame pushes compliance *out* of a near-rigid
junction into the member spans. A weld-bonded flange splits it between a bondline
and a row of fasteners sharing one flange, and belongs in neither idiom.

---

## 2. What they had in the '90s

Two separate bodies of knowledge were mature by the 1990s: the **analytical
bonded-joint theories** (closed-form stress/compliance of a single adhesive
lap, from aerospace) and **automotive spaceframe joint-modeling practice**
(how a whole car body's stiffness was actually earned and modeled).

### 2a. The analytical bonded-joint classics

These three theories are the backbone, and they nest: each adds a physical
effect to the last.

- **Volkersen shear-lag (1938)** — the founding closed-form for shear stress
  along a bonded/riveted overlap. It idealizes the adhesive as a continuous
  bed of **distributed shear springs** of stiffness `Ga/ta` per unit bond area
  (adhesive shear modulus ÷ bondline thickness), with each adherend a 1-D bar.
  A single "shear-lag parameter" sets the decay length over which load
  transfers; integrating gives an **effective axial/shear joint stiffness**.
  Thinner or stiffer glue → stiffer joint but sharper end-peaks; softer glue →
  more even transfer but a more compliant joint [Volkersen 1938, *probable*
  — the 1938 original was not directly accessed; its role is corroborated by
  many secondary citations].

- **Goland & Reissner (1944)** — adds the **peel** spring (`Ea/ta`,
  a distributed through-thickness normal spring) and the **eccentric-load
  bending** that Volkersen omitted. Its "edge-moment factor" `k` is the single
  scalar capturing how much an axial load turns into local end-rotation and
  peel — i.e. the joint's **rotational compliance and its tension-bending
  coupling** [Goland & Reissner 1944, *verified*]. This is the natural fit for
  a 12-DOF (degree-of-freedom) beam element because it supplies exactly the
  rotational end-spring and the axial-to-moment coupling a rigid joint hides.

- **Hart-Smith (NASA CR-112235/-112236/-112237, 1973)** — the definitive
  pre-1990 *design* methodology. Adds adhesive **plasticity** (elastic-plastic
  shear), adherend-stiffness imbalance, and thermal mismatch, with separate
  closed forms for single-lap, double-lap, and scarf/stepped-lap joints. Its
  key stiffness insight: once the adhesive yields, the plastic zone spreads
  load transfer over a longer length, so the joint's **effective (secant)
  stiffness drops as load rises** — a load-dependent knockdown on the elastic
  value [Hart-Smith 1973, *verified*]. Still underlies MIL-HDBK-17/CMH-17
  bonded-joint practice today.

The unifying idea that makes all three usable in a *stiffness* model: **smear
the thin adhesive layer into a small set of lumped springs** — one
shear/axial, one peel/transverse, one rotational — computed from `Ga/ta`,
`Ea/ta`, bond area, and the edge-moment factor. A rigid joint is just the
`ta → 0` limit [da Silva et al. review, *probable*]. The standard reduction to
a *pair* of springs (one shear, one peel) connecting adherend nodes is
documented as accepted FE practice, attributed to Loss & Kedward
[FAA DOT/FAA/AR-05/12, *probable*]. That pair-of-springs seam is precisely
what our member-end model is built to accept.

### 2b. '90s automotive spaceframe practice

- **Joint flexibility as rotational springs (Chang 1974; Lee & Nikolaidis
  1992).** Chang established that a car body idealized as a rigid-jointed beam
  frame over-predicts stiffness, and inserted a **rotational spring** at each
  junction to release rotational continuity [Chang 1974, *verified*]. Lee &
  Nikolaidis formalized *how to get the numbers*: load the detailed (shell)
  model or the physical joint, read the relative rotation, invert to a spring
  constant — "identify the joint stiffness from the static response"
  [Lee & Nikolaidis 1992, *verified*]. This identify-from-a-test-case recipe
  is the direct template for calibrating our springs.

- **Bonded composite spaceframe reduced to an effective rotational stiffness
  (GM, 1988).** The closest period-and-organization match to our question:
  General Motors engineers designed an adhesively bonded T-joint for a
  composite space frame and **reduced each bonded joint to a single effective
  rotational stiffness in kN·m/rad**, obtained three consistent ways (a
  strain-energy formula, a ~2800-element detailed solid model, and physical
  bending tests). Reported values showed strong **load-direction anisotropy** —
  e.g. vertical vs fore-aft stiffness differing ~2–5× for the same joint
  [Johnson & Kardomateas, SAE 880892, 1988, *verified*]. This validates the
  entire "detailed model once → scalar spring in the global beam model"
  workflow we are targeting, and warns that our springs must be
  direction-dependent. The same bonded-extrusion philosophy underlies the
  Lotus Elise chassis (epoxy-bonded, rivet-assisted aluminium extrusions),
  though no peer-reviewed FE joint-idealization paper for the Elise was located
  [*gap*].

- **The two contrasting idioms — bonded vs. cast-node.** The 1991 all-aluminium
  Honda/Acura NSX earned steel-equivalent rigidity at ~40% mass by modeling the
  *whole* body in detailed shell FE and **stiffening the junctions directly**
  (thick multi-cell side-sill extrusions, local reinforcement) rather than
  reducing them to springs — the "truth model" the spring methods approximate
  [Komatsu et al., SAE 910548, 1991, *verified*]. The first-generation Audi Space
  Frame (A8 1994, A2 1999) went the other way: large **cast nodes** MIG-welded
  to extrusions make the junction nearly *rigid*, pushing compliance into the
  member spans and panels [ASF review + Audi documentation, *verified* for
  construction; the "cast node ≈ rigid junction" is the standard modeling
  idealization implied by it, *probable* at the modeling-detail level]. The
  lesson: **rigid joints are the right idealisation for a cast-node frame;
  springs are for bonded/riveted junctions.**

- **The torsion/warping caveat.** A distinct 1980s strand recognized that for
  vehicle bodies the dominant joint effect is on **torsion**, and that plain
  beam theory misses it because it ignores cross-section **warping** (how an
  open thin-walled section deforms out of plane) and how much warping is
  transmitted vs. restrained at a corner [thin-walled analysis citing Sharman
  & Beerman, 1985, *probable*]. Our Euler-Bernoulli 12-DOF elements have no
  7th (warping) DOF, so pure torsion through a corner will be overstated. The
  practical mitigation is a torsional-spring knockdown at the junction; the
  full fix (a warping DOF) is a larger element-formulation change. **This is a
  real structural limitation of our solver and is flagged as such** (per the
  "speak up" convention) should whole-body torsional stiffness ever become a
  hard target output.

- **The 2000s successor (context).** What distinguishes modern concept modeling
  from the '90s scalar spring is **static condensation of a detailed joint FE
  into a reduced multi-DOF joint stiffness matrix** — a "joint superelement"
  retaining only the beam-interface DOF, reproducing full-body torsion/bending
  to a few percent [Mundo et al. 2009, *verified*]. This is our eventual
  endgame (see §6, v3) and is discussed further in §4.

---

## 3. Transferable aerospace methods

Airframe practice has spent 80 years turning joints into design numbers, and
almost all of it transfers to a beam solver because it, too, ultimately wants a
**spring constant per connection**.

- **Fastener-flexibility formulas (Huth; Swift; Tate & Rosenfeld).** The
  aerospace-standard way to turn a riveted/bolted lap into a single scalar
  **shear spring**. Huth's semi-empirical compliance `C` combines plate
  bearing, fastener shear, and fastener bending into one experimentally-anchored
  number from plate thicknesses, fastener diameter, moduli, and joint-type
  coefficients `a,b,n`; the spring rate is `k = 1/C`
  [Huth, ASTM STP 927, 1986, *verified*]. It sits in a lineage from Tate &
  Rosenfeld (NACA TN 1051, 1946) through Swift (1971), and the competing
  formulas disagree by tens of percent, so the choice matters. **Caveat carried
  through:** the ASTM STP 927 printing has a known typo (an `n` that should be a
  `2`) in the third term — pull coefficients from Huth's original 1984
  dissertation, not the summary [*verified* caveat]. This is a first-principles
  way to *populate* a member-end spring rather than guess it.

- **ESDU and MIL-HDBK data sheets (the packaged, validated form).** ESDU
  (Engineering Sciences Data Unit) bonded-joint sheets — 79016 (inelastic
  shear-lag) and 92041 (single-lap, shear + peel, elastic or inelastic) — are
  the codified, industry-accepted procedures that package Volkersen/
  Goland-Reissner/Hart-Smith into design inputs (geometry + adhesive/adherend
  properties → stress and effective transfer stiffness) [ESDU 79016/92041,
  *verified*]. On the metallic-fastener side, MIL-HDBK-5 / MMPDS (the
  FAA-maintained metallic-materials handbook) Chapter 8 "Structural Joints"
  supplies **statistically-based** ("A"/"B"-basis) joint allowables and an
  empirical **joint load-deflection curve** — whose initial slope is an
  experimentally-grounded joint stiffness, and whose 4%-of-fastener-diameter
  offset defines joint yield [MIL-HDBK-5J / MMPDS, *verified*]. For composite or
  hybrid adherends (relevant if any node uses composite gussets), MIL-HDBK-17 /
  CMH-17 carries the Hart-Smith bonded method plus composite-adherend fastener
  flexibility [MIL-HDBK-17-3F, *verified*]. These are where we **source
  calibrated numbers** for a spring, and where solved member-end forces should
  be checked against allowables in post-processing. (The exact coefficient
  tables sit behind ESDU/ASTM paywalls — pull them from the primary source
  before use, *gap*.)

- **The macro-element bridge (Paroissien).** The cleanest architectural link
  between the aerospace compliance literature and a direct-stiffness beam code:
  Paroissien and co-workers formalized bolted and bonded joints as finite
  **"macro-elements"** whose elementary stiffness matrices are derived in
  closed form and **assembled exactly like ordinary finite elements**. A
  fastener macro-element is a 1-D beam plus six springs (fed by Huth/Swift);
  a bonded-lap macro-element integrates the shear-lag equations into one element
  stiffness matrix [Paroissien et al., J. Aircraft 2007 / IJAA 2017,
  *verified*]. This is the most direct match to our assembler — a "joint
  element" stamped into the global matrix like a member.

- **Multiple-load-path / fail-safe philosophy (14 CFR 25.571; Swift).** Not a
  spring but a *systems* discipline: no single member or joint failure should be
  catastrophic — provide redundant paths so load redistributes with adequate
  residual strength [14 CFR 25.571; Swift, *verified*]. Realistic joint
  stiffness feeds this directly, because it governs *how* load sheds to
  neighbours when one path is lost. For us this is concrete: the same member-end
  **release** mechanism (spring stiffness → 0) that models a pinned joint also
  lets us run a scripted family of "one member/joint removed" solves and check
  the redistributed forces against allowables — turning the airframe philosophy
  into a regression suite over our solver, with no new element type.

---

## 4. Modern joint-stiffness FE

Modern practice has largely converged on **discrete connector elements** whose
stiffness is either computed from a flexibility formula or condensed from a
detailed model — which is exactly our solver's architecture.

- **Connector elements: CBUSH, CWELD, CFAST.** These are the production-FE
  primitives, and they map 1:1 onto our member-end model.
  - **CBUSH** — a generalized **6-DOF spring** between two points, with six
    user-supplied rates `[Kx,Ky,Kz,Krx,Kry,Krz]`. A joint becomes a zero-length
    6-DOF spring; a release is a zero rate, a rigid tie an infinite one.
  - **CFAST** — a fastener/rivet/adhesive-dot connection that internally
    *generates* a CBUSH between two shell patches, mesh-independently [CFAST /
    Altair OptiStruct, *verified*].
  - **CWELD** — a short **shear-flexible 12-DOF beam** (2 nodes × 6 DOF) tied to
    non-coincident surfaces by internal constraints; because it *is* a 12-DOF
    beam with a physical stiffness, it is the most directly transferable idea to
    our solver — it is essentially our own beam element repurposed as a joint
    [Fang et al., CWELD, 2000, *probable* — an MSC user-conference paper
    corroborated by the peer-reviewed Palmonella/Friswell 2005 review]. Notably,
    sensitivity studies show the *patch area/modulus* dominates a body-in-white's
    modal stiffness while nugget diameter barely matters — i.e. it is joint
    compliance, not local detail, that moves the global answer.

- **Populating the spring from a formula: Huth again.** The transverse rate of a
  CBUSH/CFAST is routinely set to `k = 1/C` from the Huth compliance above
  [Huth 1986, *verified*] — the modern connector and the 1980s aerospace formula
  are the same idea in different packaging.

- **Cohesive-zone and continuum-adhesive models (CZM).** A CZM represents an
  adhesive layer as an interface obeying a **traction-separation law**: an
  elastic penalty stiffness up to damage onset, then softening to failure at a
  fracture energy `Gc` [Campilho et al. 2013, *verified*]. For a *stiffness*
  model only the elastic branch matters, and its penalty stiffness is simply
  `E/t` (normal) and `G/t` (shear) per unit area — integrate over the bonded
  area to get lumped spring rates `k_n = A·E/t`, `k_s = A·G/t`, and a rotational
  rate from the bond's second moment. Damage/`Gc` is out of scope for a linear
  stiffness solve, and we note that. (The rotational area-integration is
  dimensional reasoning from the stated `E/t` penalty definition, not lifted
  from a single reference — flagged as synthesis.)

- **Micro-to-macro calibration for car bodies (the workflow we want).** A 2001
  automotive study modeled adhesive "coach joints" in detailed shell+solid FE,
  validated against 4-point-bend tests, then introduced an "undercut/substitute
  element" so the detailed joint stiffness could be injected into a coarse
  full-body model without meshing every bondline [JMPT 2001, *probable* — method
  and venue verified, authorship uncertain]. This is our target workflow in
  miniature: **estimate a detailed joint stiffness once, condense it, inject it
  into the coarse (beam) model** — with our member-end spring playing the role
  of their substitute element.

- **Static condensation to a node-to-node stiffness matrix (the rigorous
  route).** The most rigorous "produce a member-end stiffness from a joint"
  method found: build a detailed FE of a joint, constrain each connected
  cross-section to its centroid node, apply unit loads to build a flexibility
  matrix, invert to a **full (coupled) condensed stiffness matrix**, and stamp
  that into the global frame analysis — capturing cross-DOF coupling
  (shear→rotation, axial→bending) that diagonal springs miss. Loureiro et al.
  did this for 754 steel joints and meta-modeled the result so new joints get a
  matrix without re-running FE [Loureiro et al. 2019, *verified*]; Mundo et al.
  did the equivalent for multi-branch body joints [Mundo et al. 2009,
  *verified*]. Because our direct-stiffness assembler already sums element
  stiffness blocks, a condensed joint block is *just another element*.

- **Evidence our whole approach is a recognized method.** Concept-phase
  automotive practice models the body as a **beam skeleton with major joints as
  calibrated springs**, tuned to reproduce detailed-FE bending/torsion — which
  is precisely our solver's architecture, described in the literature as an
  accepted method, not an approximation of convenience [reduced-order BIW
  modeling, SAE 2025, *probable*; six-spring beam T-junction validated on
  tubular frames, Materials 2022, *probable*]. The tubular-frame study is the
  closest published match to our exact situation (3D beams, tubular members,
  member-end springs) and carries a useful warning: springs calibrated on a
  *single* joint interact once assembled ("crossed influences"), so we must
  validate the **assembled frame** stiffness, not just individual joints.

---

## 5. Comparison table

Fidelity = how much real joint physics it captures. "Maps onto our solver" is
the concrete integration point in `loadpath/`.

| Method | Era | How it models the joint | Fidelity | Data needed | How it maps onto our beam solver |
|---|---|---|---|---|---|
| **Rigid tie** | — | Member ends share one node; full moment continuity | Upper bound (over-stiff) | None | The default, and the `k → ∞` limit of every method below |
| **Volkersen shear-lag** [1938, *probable*] | 1938 | Distributed shear springs `Ga/ta`; 1-D bars | Axial/shear only, no bending | `Ga, ta`, bond area, adherend `EA` | One scalar axial/shear rate on the member-end spring |
| **Goland–Reissner** [1944, *verified*] | 1944 | Shear + peel springs + edge-moment factor `k` | Adds peel + tension-bending coupling | Above + `Ea`, adherend `E,t` | Rotational end-spring + axial→moment coupling + rigid offset link |
| **Hart-Smith elastic-plastic** [1973, *verified*] | 1973 | Elastic-plastic shear-lag; elastic + plastic zones | Load-dependent (secant) stiffness | Adhesive shear yield + strain-energy curve | Elastic rate as above; plastic zone → load-level secant knockdown |
| **Huth / Swift fastener flexibility** [1986, *verified*] | 1946–86 | Scalar shear compliance `C`; `k = 1/C` | Empirical, shear-dominant | Plate `t`, fastener `d`, moduli, `a,b,n` | Drop-in generator for member-end translational rates |
| **ESDU / MIL-HDBK sheets** [*verified*] | 1979– | Packaged shear-lag / allowables + load-deflection | Validated design data | Joint geometry + material props (from sheets) | Source the spring number; check member forces vs allowables |
| **Chang / Lee-Nikolaidis rotational spring** [1974/1992, *verified*] | 1974–92 | Rotational spring identified from static response | Global stiffness, calibrated | A unit-load rotation (test or detailed FE) | Member-end rotational spring `kθ`, calibrated per corner |
| **GM bonded-node effective `kN·m/rad`** [1988, *verified*] | 1988 | Detailed model → single direction-dependent `kθ` | Global, anisotropic | One detailed sub-model or coupon per joint type | Direction-dependent diagonal rotational springs |
| **CBUSH / CFAST / CWELD connectors** [2000s, *verified*/*probable*] | 2000s | 6-DOF spring (CBUSH) or 12-DOF beam (CWELD) | Diagonal 6-DOF, tunable | Six rates (from formula or test) | 1:1 — a zero-length 6-DOF spring or short joint member |
| **Cohesive-zone (elastic branch)** [2013, *verified*] | 2010s | Distributed `E/t`, `G/t` interface springs | Area-integrated elastic bed | Adhesive `E,G,t`, bond area/geometry | Lump to `k_n=A·E/t`, `k_s=A·G/t` at the joint node |
| **Static condensation → joint matrix** [2009/2019, *verified*] | 2000s+ | Guyan-condensed full coupled stiffness block | Highest (all coupling terms) | A detailed joint FE per joint type | A dense 6×6-per-branch element stamped into global `K` |
| **Semi-rigid fixity-factor / condensation** [1963/2021, *verified*] | 1963– | Rotational spring folded into `k_e` via fixity `r` | Linear semi-rigid, exact static | Spring constant per end (or M-θ curve) | Modify local `k_e` before assembly; DOF count unchanged |

**For a weld-bonded flange, no single row is the whole joint.** It combines the
**Volkersen/Goland-Reissner** row (the adhesive share) *in parallel with* the
**Huth/Swift fastener-flexibility** row (the weld/rivet share) across one flange
— add the two rates (see §6 v1). The pure-adhesive rows are a lower bound; the
fastener rows alone miss the bondline's peel/rotational coupling.

---

## 6. Recommended upgrade path for our solver

The good news from the entire survey: **our architecture is the recognized one.**
A 3D 12-DOF beam frame with member-end springs is exactly how concept-phase body
engineering models global stiffness and load path [SAE 2025 / Materials 2022,
*probable*]. The member-end release/spring seam already on `Member` is the
correct extension point. What follows is staged so each step is a strict
superset of the last — **a rigid joint is the `k → ∞` limit of every stage, so a
rigid-jointed model stays byte-identical as later stages land.** Stage v1 below
is implemented; v2 and v3 are not.

### v1 (IMPLEMENTED): 6-DOF linear end-springs, stiffness from theory or coupon

Give each member end an optional 6-DOF spring block `[kx,ky,kz,kθx,kθy,kθz]`,
diagonal to start. **Implementation:** the cleanest route is static (Guyan)
condensation of the sprung DOF back into the local 12×12 element matrix, so the
global DOF count, bandwidth, assembler, and solver are all untouched — a single
helper that takes `k_e` + up to six spring constants and returns a modified
`k_e` plus adjusted fixed-end forces [Kassimali §9.6, 2021, *verified*; Guyan
1965, *probable*]. The algebraically-cheaper equivalent is the Monforton–Wu
fixity-factor correction `r = 1/(1 + 3EI/(kL))` applied per bending plane
[Monforton & Wu 1963, *verified*], and McGuire-Gallagher-Ziemian is our
reference implementation pattern for doing releases at element level
[MGZ 2000, *verified*]. **Populate the rates** from bonded-joint theory —
`k_shear` from Volkersen/`Ga·A/ta`, `k_peel/kθ` from Goland-Reissner's `Ea/ta`
and edge-moment factor — or from the Huth fastener formula for riveted nodes
[Volkersen 1938 *probable*; Goland-Reissner 1944 *verified*; Huth 1986
*verified*]. **For a weld-bonded flange the two are not either/or:** the joint
is a *parallel* adhesive + spot-weld/rivet system, so its
rate is the **sum** of an adhesive shear-lag/peel spring (Volkersen/
Goland-Reissner) and a fastener-flexibility spring (Huth/Swift) acting across
the same flange — populate *both* and add them, never adhesive-only. Parallel
springs add, so this both raises the rate and encodes the weld-bond's fail-safe
redundancy (the fastener path survives a degraded bondline). **Data needed:**
adhesive `Ga, Ea, ta` and bond geometry (from
`data/alloys.yaml`-style cited inputs), or fastener geometry. **Guardrails to
port from production solvers:** accept the rate either absolutely or as a
percentage of `4EI/L`, and reject releasing the same DOF at both ends (which
would leave a global DOF unrestrained and singular) [RISA/CSI/Tekla docs,
*verified*]. **Cross-check** the condensed `k_e` against MASTAN2 (the free MGZ
companion) and a RISA/CSI portal-frame result as acceptance tests.

### v1 → v2: calibrated joint library + semi-rigid fixity, direction-dependent

Move from theoretical rates to **calibrated** ones. Adopt the
identify-from-response recipe: apply a unit moment about each axis to a detailed
sub-model or a physical coupon of each joint type — for a weld-bond that coupon
is the *whole flange* (adhesive + welds/rivets together), so the identified `kθ`
already embeds the parallel combination rather than the adhesive alone — read
the relative rotation, set `kθ = M/θ` per axis [Lee & Nikolaidis 1992, *verified*; El-Sayed 3-D joint
method, *probable*]. Store these as a small **joint library** keyed by joint
type, exactly as GM did for its bonded composite nodes — and carry the
**direction anisotropy** those results showed (vertical vs fore-aft differing
2–5×) as distinct diagonal entries [Johnson & Kardomateas 1988, *verified*].
For nonlinear-connection data, feed a moment-rotation curve (e.g. Frye-Morris
odd-power polynomial) and use its tangent slope [Frye & Morris 1975,
*verified*]. **Data needed:** a coupon test or detailed FE per distinct joint
type. **Validation discipline:** because single-joint-calibrated springs
interact once assembled, validate the *assembled frame* torsional stiffness
against a target case, and expect the result to drop from the rigid upper bound
by a calibrated amount — not to the untuned under-stiff extreme [De
Gaetano/Mundo 2014, *probable*].

### v2 → v3: condensed full joint stiffness matrix (superelement)

When diagonal springs prove too coarse — specifically when cross-DOF coupling
matters (bending in one plane feeding twist, the tension-bending coupling of an
offset bonded lap) — generalize the member-end block from independent diagonal
springs to a **full coupled 6×6-per-branch condensed stiffness matrix**, either
Guyan-condensed from a detailed joint FE [Mundo et al. 2009, *verified*;
Loureiro et al. 2019, *verified*] or assembled as a Paroissien macro-element
[Paroissien 2007/2017, *verified*]. Our assembler already superposes element
blocks, so this is a new element *type* that reads a condensed matrix, not a
solver rewrite. **Data needed:** a detailed joint FE per type (produced offline);
optionally a meta-model so new joints interpolate without re-running FE.

### Beyond: the warping caveat and fail-safe suite

Two things sit outside the spring ladder. First, if whole-body **torsional
stiffness** becomes a hard target, the missing 7th (warping) DOF in our
Euler-Bernoulli elements will cap fidelity at corners of open sections; the
interim mitigation is a torsional-spring knockdown at junctions, the full fix a
warping-DOF element formulation [Sharman/Beerman via 1985 analysis, *probable*].
Second, the **fail-safe / multiple-load-path** check is free once v1 lands: a
scripted family of solves each releasing one member or joint (spring → 0),
comparing redistributed forces against allowables [14 CFR 25.571 / Swift,
*verified*] — the aerospace redundancy philosophy as a regression suite.

### Only a coupon closes this

Every stage above makes the numbers *better bounded*, not *certified*.
Theory-derived rates (v1) narrow the optimism; calibrated rates (v2) and
condensed matrices (v3) narrow it further — but what would actually settle a
rate is **a physical coupon of the real flange**, correlated the way the
Chalmers spot-weld and GM composite-node programs correlated theirs [Chalmers
Spider thesis 2014, *probable*; Johnson & Kardomateas 1988, *verified*]. Until
such a correlation exists, joint-stiffness outputs are **comparative and
honestly bounded**, and nothing more. This tool informs; it does not certify.

---

## 7. References

DOIs for the entries this repository actually depends on, each resolved against
CrossRef, are in [`references.md`](references.md). The list below is the wider
survey, with the original research passes' confidence flags intact.

Confidence flags are carried through verbatim from the six source research
passes. **`verified`** = checked against a primary or authoritative record.
**`probable`** = method/venue corroborated but not traced to the primary
document, or a detail (exact page, author list, paper number) unconfirmed.
**`uncertain`** = would flag a citation whose existence or attribution is in
doubt; **none of the 42 findings fell to this tier** — but several *`probable`*
entries carry an uncertain sub-detail (author list, SAE paper number, exact
pagination), called out inline below. **Do not rely on any `probable` detail —
especially exact coefficients, paginations, or author lists — without
confirming it against the cited primary source first.**

**Confidence tally across all six research passes: 28 verified · 14 probable ·
0 uncertain (42 findings total).**

### Analytical bonded-joint classics

- **[verified]** Goland, M. & Reissner, E. (1944). *The Stresses in Cemented
  Joints.* J. Applied Mechanics (ASME) 11(1), A17–A27. DOI 10.1115/1.4009336.
- **[verified]** Hart-Smith, L. J. (1973). *Adhesive-Bonded Single-Lap Joints*
  (NASA CR-112236); *…Double-Lap Joints* (CR-112235); *…Scarf and Stepped-Lap
  Joints* (CR-112237); *Analysis and Design of Advanced Composite Bonded Joints*
  (CR-2218). NASA Langley. NTRS.
- **[probable]** Volkersen, O. (1938). *Die Nietkraftverteilung in
  zugbeanspruchten Nietverbindungen mit konstanten Laschenquerschnitten.*
  Luftfahrtforschung 15, 41–47. *(1938 original not directly accessed; role
  corroborated by many secondary citations; page range unconfirmed.)*
- **[probable]** da Silva, L. F. M. et al. (2021). *Analytical Modelling for the
  Single-Lap Joint* (adhesive as smeared linear-elastic shear/peel springs).
  Review chapter, Springer. *(Concept verified; specific pagination probable.)*
- **[probable]** Edge-moment factor `k` lineage (Goland-Reissner 1944; Oplinger;
  Hart-Smith), reviewed in *Comparative Analysis of Adhesive Model
  Representations*, Applied Sciences (MDPI) 15(5):2661, 2025. *(Concept/lineage
  verified; competing `k` formulas probable.)*
- **[probable]** U.S. DOT/FAA, *Analysis of Adhesively Bonded Joints*
  (DOT/FAA/AR-05/12, 2005), adhesive as a pair of shear/peel springs, per Loss &
  Kedward. *(Practice verified via report excerpt; primary Loss & Kedward not
  pulled.)*

### Automotive spaceframe joint modeling (’90s and successors)

- **[verified]** Chang, D. C. (1974). *Effects of Flexible Connections on Body
  Structural Response.* SAE 740041 / SAE Transactions 83.
- **[verified]** Lee, K. & Nikolaidis, E. (1992). *A two-dimensional model for
  joints in vehicle structures.* Computers & Structures 45(4), 775–784. See also
  *Identification of flexible joints in vehicle structures*, AIAA Journal 30(2),
  1992, DOI 10.2514/3.10942.
- **[verified]** Johnson, N. L. & Kardomateas, G. A. (GM) (1988). *Structural
  Adhesive Joints for Application to a Composite Space Frame — Analysis and
  Testing.* SAE 880892.
- **[verified]** Komatsu, K. et al. (1991). *Application of All Aluminum
  Automotive Body for HONDA NSX.* SAE 910548.
  https://doi.org/10.4271/910548 *(Author corrected 2026-07-30: this entry
  previously credited the paper to "Honda R&D" as a corporate author; CrossRef
  returns Komatsu as first author.)*
- **[verified]** Mundo, D., Hadjit, R., Donders, S., Brughmans, M., Mas, P. &
  Desmet, W. (2009). *Simplified modelling of joints and beam-like structures for
  BIW optimization in a concept phase…* Finite Elements in Analysis and Design
  45(6–7), 456–462.
- **[verified]** Audi Space Frame A8/A2 cast-node construction: *Joining
  Technologies for Aluminium Castings — A Review*, Coatings (MDPI) 13(5):958,
  2023, + Audi Technology Portal. *(Construction facts verified; "cast node ≈
  rigid junction in the stiffness model" is the standard implied idealization,
  probable at the modeling-detail level.)*
- **[probable]** Thin-walled open-section joint kinematics with warping
  transmission, Int. J. Mechanical Sciences 27, 1985, citing P. W. Sharman
  (*The effect of joint flexibility on the torsion of a vehicle body*) and
  H. J. Beerman. *(1985 paper verified; exact Sharman page/year uncertain.)*
- **[probable]** Lotus Elise bonded-extrusion chassis — cited only as a
  real-world bonded-joint instance; **no** peer-reviewed FE joint-idealization
  paper located. *(Existence of the construction well documented; the FE
  idealization is a gap.)*

### Transferable aerospace methods

- **[verified]** Huth, H. (1986). *Influence of Fastener Flexibility on the
  Prediction of Load Transfer and Fatigue Life for Multiple-Row Joints.* In
  *Fatigue in Mechanically Fastened Composite and Metallic Joints*, ASTM STP 927,
  221–250. Original dissertation LBF FB-172, TU Munich, 1984. **Known typo in
  the STP 927 printing (`n` should be `2` in the third compliance term) — use
  the 1984 dissertation for coefficients.** Lineage: Tate & Rosenfeld, NACA
  TN 1051 (1946); Swift (1971).
- **[verified]** ESDU International, *ESDU 79016* (inelastic shear stresses/
  strains in adhesive lap joints) and *ESDU 92041* (Stress Analysis of Single Lap
  Bonded Joints). *(Method/scope verified; exact reduction formulae paywalled —
  pull from the sheets.)*
- **[verified]** U.S. DoD / FAA, *MIL-HDBK-5J* (Ch. 8 Structural Joints) ≡
  *MMPDS-01* … MMPDS-2025/26 (maintained by Battelle for FAA). *(In-chapter
  clause numbers for the 4%-diameter yield rule taken from a DTIC coordination
  report, not handbook body text.)*
- **[verified]** U.S. DoD, *MIL-HDBK-17-3F* (Composite Materials Handbook,
  Vol. 3, Ch. 5 Bonded and Bolted Joints); now SAE CMH-17.
- **[verified]** FAA, *14 CFR 25.571* (Damage-tolerance and fatigue evaluation);
  Swift, T., *Damage Tolerance in Pressurized Fuselages* and related. *(Swift
  1971 fastener-stiffness primary not located; verified primary is the 1984 ASTM
  STP 842 damage-tolerance chapter.)*
- **[verified]** Paroissien, E. et al. (2007, 2017). *Analytical two-dimensional
  model of a hybrid (bolted/bonded) single-lap joint*, J. Aircraft 44, 573–582;
  *Simplified Stress Analysis of Hybrid (Bolted/Bonded) Joints* (macro-element
  technique), Int. J. Adhesion and Adhesives 77, 183–197.

### Modern joint-stiffness FE

- **[verified]** Altair Engineering, *CFAST — Bulk Data Entry* (internally
  generated CBUSH connector), OptiStruct Solver Reference, 2023.
- **[verified]** Campilho, R. D. S. G., Banea, M. D., Neto, J. A. B. P. & da
  Silva, L. F. M. (2013). *Modelling adhesive joints with cohesive zone models…*
  Int. J. Adhesion and Adhesives 44, 48–56. DOI 10.1016/j.ijadhadh.2013.02.006.
- **[verified]** Loureiro, A., Lopez, M., Reinosa, J. M., Gutierrez, R. & Bayo,
  E. (2019). *Metamodelling of stiffness matrices for 2D welded asymmetric steel
  joints.* J. Constructional Steel Research 162, 105703.
- **[probable]** Fang, J., Hoff, C., Holman, B., Mueller, F. & Wallerstein, D.
  (2000). *Weld modelling with MSC.Nastran* (CWELD). 2nd MSC Worldwide Automotive
  User Conference. *(User-conference paper, no peer-reviewed DOI; corroborated by
  Palmonella/Friswell FEAD 2005 review + MSC Reference Guide.)*
- **[probable]** *Analysis of stiffness of adhesive joints in car bodies*
  (undercut/substitute-element method). J. Materials Processing Technology, 2001,
  S0924-0136(01)00895-0. *(Method/venue verified; author list uncertain — see
  next entry.)*
- **[probable]** M. Z. Ali Khan, A. R. Thanapati, C. Deshmukh (2025). *A
  reduced-order beam modelling approach of BIW for torsional and bending
  stiffness optimization.* SAE (Feb 2025). *(Seen via ResearchGate secondary;
  exact SAE paper number and pagination unverified.)*

### Compliance / sensitivity (how much rigid over-predicts)

- **[verified]** Mundo et al. (2009), as above — states the pure-geometric
  beam+joint model *over*-estimates global stiffness, requiring correction
  factors.
- **[verified]** Lee & Nikolaidis (1992) and companion AIAA/C&S papers, as above.
- **[verified]** Sika Automotive, *General Guideline — Structural Body-In-White
  Bonding* (continuous bond vs. punctual spot joints). *(Guideline verified; the
  "~+20% torsion" figure via UBC MTRL466 citing Fays 2003 is probable.)*
- **[probable]** Kho, A. C. P., Beevers, A., Steidler, S. & Durodola, J. (2001).
  *Analysis of stiffness of adhesive joints in car bodies.* J. Materials
  Processing Technology. *(30%→22% torsional over-prediction verified from
  abstract; exact author list/order uncertain.)*
- **[probable]** De Gaetano, G., Mundo, D. et al. (2014). *A study on vehicle
  body concept modelling: beam to joint reduction.* ISMA 2014, paper 0670; +
  *Concept Modelling of Vehicle Joints…*, Shock and Vibration 2014. *(−15.19%
  torsion / −10.90% flexure verified from PDF; author list probable.)*
- **[probable]** El-Sayed, M. E. M. (1992). *A 3-D Joint Model for Automotive
  Structures.* SAE 921088 (also Computers & Structures). *(Method verified via
  secondary reviews; SAE number 921088 probable, not confirmed against the SAE
  record.)*
- **[probable]** Chalmers University (2014). *Fatigue Life and Stiffness of the
  Spider Spot Weld Model* (Volvo V70 coupon- and body-level correlation), M.Sc.
  Thesis 2014:22. *(Workflow verified from PDF; author name uncertain.)*
- **[probable]** *Validation of Alternative Beam T-Junction FEM Models for
  Complex Tubular Structures.* Materials (MDPI) 15(18):6468, 2022. DOI
  10.3390/ma15186468. *(Six-spring T-junction method + "crossed influences"
  warning verified; author list uncertain.)*

### Implementation bridge (semi-rigid stiffness-matrix methods)

- **[verified]** Monforton, G. R. & Wu, T. S. (1963). *Matrix Analysis of
  Semi-Rigidly Connected Frames.* J. Structural Division, ASCE 89(ST6), 13–42.
  *(Vol. 89 is the standard citation; one OCR source rendered Vol. 87 — not
  confirmed byte-for-byte against the ASCE page.)*
- **[verified]** Kassimali, A. (2021). *Matrix Analysis of Structures*, 3rd ed.,
  §9.6 "Semirigid Connections", §7.1 "Member Releases", §9.3 "Condensation of
  DOF". Cengage.
- **[verified]** McGuire, W., Gallagher, R. H. & Ziemian, R. D. (2000). *Matrix
  Structural Analysis*, 2nd ed. Wiley. Free PDF + MASTAN2 at mastan2.com.
  *(Release/condensation mechanism confirmed; exact placement of a worked
  finite-spring semi-rigid example probable.)*
- **[verified]** Frye, M. J. & Morris, G. A. (1975). *Analysis of Flexibly
  Connected Steel Frames.* Canadian J. Civil Engineering 2(3), 280–291.
- **[verified]** Hsieh, S.-H. & Deierlein, G. G. (1991). *Nonlinear analysis of
  three-dimensional steel frames with semi-rigid connections.* Computers &
  Structures 41(5), 995–1009. DOI 10.1016/0045-7949(91)90293-U.
- **[verified]** Vendor partial-fixity documentation: RISA-3D (Garner, 2018),
  CSI ETABS/SAP2000, Tekla Structural Designer, STAAD.Pro. *(Dual input
  convention and unstable-release guard verified from vendor docs.)*
- **[probable]** Guyan, R. J. (1965). *Reduction of Stiffness and Mass
  Matrices.* AIAA Journal 3(2), 380. *(Method verified via secondary; original
  note not opened, so page/volume detail probable.)*

---

*Compiled 2026-07-21 from six parallel literature-research passes
(analytical-classics, auto-spaceframe-90s, modern-joint-fe, aerospace-bonded-al,
compliance-sensitivity, implementation-bridge). Confidence flags are the
researchers'; owner-facing glosses and the solver-mapping synthesis are this
document's. `@design 2026-07-21 claude`.*
