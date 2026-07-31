<!-- @design 2026-07-28 — the solver measured against reference answers computed
     by other people. Distinct from docs/validation.md, which is this project's
     own closed-form ledger. Every row here is driven by
     tests/test_validation_reference_cases.cpp; if a number in this file stops
     being true, that test fails. -->

# cynistruct against published reference answers

`docs/validation.md` asserts closed forms this project derived itself. That
shows the solver computes what it claims. It cannot show the claim is right.
This file is the other half: seven cases whose answers were computed by somebody
else — Code_Aster's *Manuel de Validation* V3.01, CSI's SAP2000 *Analysis
Verification Examples*, the Ansys Mechanical APDL *Verification Manual*, and the
SOFiSTiK *VERiFiCATiON Benchmarks* — and published independently.

Run them with `make test ARGS=test_validation_reference_cases`. The test prints
the full results table.

**Read the `Reproducible?` column before you trust any row.** Three of these
seven cases can be checked by a reader with nothing but a browser. The other
four rest on documents this repository is not allowed to redistribute — the
numbers are cited, the sources are named, and you would have to fetch them
yourself. That split is the single most useful thing this page tells you, and
widening the reproducible side is [the clearest thing an outside contributor can
do](TODO.md#1-widen-the-publicly-reproducible-set).

## What "agreement" means here

Declared before any case was run, and applied per class. One global tolerance
would erase the only distinction that matters — whether a difference is
floating-point noise or a difference of physics.

| Class | When it applies | Bar |
|---|---|---|
| **Identical idealisation** | our model is mathematically the same problem the reference solves | **1e-9 relative** |
| **Printed precision** | the reference is a closed form quoted to N significant figures | half a unit in the last printed place |
| **Different idealisation** | the reference solves a problem we cannot pose | CSI `Methodology.pdf` "Acceptable": **5%** on displacement, force and moment — *and* the difference must be explained, not tolerated |

For context on why 5% is the outer bar and not the working one: Ansys publishes
VM217 with its own answer 9.3% off the closed-form rotation and ships it as
passing. CSI's own methodology document independently lands on 5% for
displacements and 25% against experiment.

## Results

Every quantity below is asserted by the test. `rel` is the relative difference.

| Case | Reproducible? | Reference strength | Quantities | Worst rel. diff | Bar | Result |
|---|---|---|---|---|---|---|
| CSI **1-008** partial fixity | **cited** | `EXAC` (Cook & Young 1985 p.244) | tip deflection + all 4 decomposition terms, in both bending planes | **6.9e-16** | identical idealisation | **agrees exactly** |
| Code_Aster **SSLL11** pin-jointed truss | **open** | `EXAC` (Rao prob. 5.1; VPCS SSLL11/89) | 4 displacements, 2 bar stresses | 8.8e-5 | printed precision | agrees; see note below |
| CSI **1-018** rigid bent, 4 models | **cited** | `EXAC` (Cook & Young 1985 p.244) | 4 mid-span displacements x 2 planes | 6.0e-4 | printed precision | agrees |
| Ansys **VM217** portal frame | **cited** | `EXAC` (Hoff 1956) | rotation, max moment | 2.6e-11 | identical idealisation | agrees exactly |
| Code_Aster **SSLL14** gable bent, **5** load cases | **open** | `EXAC` (Voldoire, 31-page derivation) | 24 | 4.6e-6 | 1e-5 (see below) | agrees; one printed reference figure is contradicted by the note's own totals |
| Code_Aster **SSLL110** self weight | **open** | `EXAC` | 2 bar forces, 2 displacements | 1.5e-16 | identical idealisation | agrees exactly |
| SOFiSTiK **BE1** 13-bar truss | **cited** | `REFE` (published example) | node-8 deflection | 3.8e-4 | printed 3 s.f. | agrees |

**open** — the reference document and its input deck carry a licence that lets
anyone fetch, read and redistribute them. You can check the row yourself from
primary sources, end to end. Today that means Code_Aster only.

**cited** — the numbers are facts and are cited here with their primary source,
but the document they were read out of is not ours to redistribute. You can
still check the row; you have to fetch the source yourself, and in SOFiSTiK's
case its manual forbids reproducing any part of it. See
[Provenance and licence](#provenance-and-licence).

SSLL14's bar is **1e-5**, not the 1e-9 of the identical-idealisation class,
because its reference is a hand derivation printed to six significant figures.
The worst difference across its 24 quantities is 4.6e-6, on the superposed load
case 5 — and that is accumulated printed rounding, not solver error: the note's
own load-case-5 figure is exactly the sum of its rounded load-case-1-to-4
figures.

### CSI 1-008 reproduces to floating point, term by term

This is the only published case in the secured set with **finite joint
stiffness**, and joints are 36% of its answer, so it is the case that speaks
directly to this program's largest modelling uncertainty. Its published tip
deflection decomposes exactly, and each term is asserted **separately**, because
matching the total while getting the split wrong would mean two errors
cancelling:

| Term | Closed form | Published | loadpath, one element |
|---|---|---|---|
| beam bending | `w L⁴ / 8EI` | 0.4608 in | 0.460800 |
| beam shear | `w L² / 2 G Av` | 0.0048 in | 0.004800 |
| moment-spring rotation | `(w L² / 2) L / kM` | 0.2880 in | 0.288000 |
| shear-spring translation | `w L / kV` | 0.0500 in | 0.050000 |
| **total** | | **0.8036 in** | **0.803600** |

Worst relative difference across the eight assertions (four terms × two bending
planes): **8.3e-16**. The published 0.8036 is not a rounded figure — the four
closed forms sum to it exactly — so the bar is floating point.

**One element is the exact answer, not a lucky mesh.** 2, 8 and 64 elements
agree with 1 to 1e-11. That is the modified fixed-end forces working: with the
unmodified consistent vector on a semi-rigid member, the one-element answer used
to be 6.4% low on the reduced sub-problem this case could previously be posed as.

The case is run in **both** principal bending planes — once with the joint's
`krz`/`ksy` on the local x-y block, once with `kry`/`ksz` on the sign-flipped x-z
block — and the two agree to 1e-11 against the same published number.

### SSLL14 load case 1: the note contradicts itself on one figure

The deck's first load case distributes −3 kN/m along the inclined rafter DC.
Everything reproduces to ~1e-6 — `u_x(C)`, both support reactions, and the
statics — except the published `u_z(C)`, where loadpath sits 3.4e-5 away.

The note's own numbers say the printed figure is the one that is off, and the
cleanest way to see it uses the quantity nobody disputes. Load case 5 is the
superposition of the other four. For `u_x(C)` the note's printed LC5 is
**exactly** the sum of its printed LC1–LC4, to the last digit:

```
u_x:  0.0110476 + 0 - 0.03000956 + 0.0273532 = 0.00839124   = printed LC5   (2e-18)
```

So the note really does build LC5 by adding its own numbers up. Do the identical
addition on `u_z` and it misses:

```
u_z: -0.0124228 - 0.0149733 - 0.00299466 - 0.001215646 = -0.031606406
     printed LC5                                        = -0.03160598      (4.3e-7 out)
```

Substitute loadpath's LC1 value **−0.01242238** and it closes to 1.3e-9. The
whole discrepancy is in one printed figure, and it is LC1's `u_z`.

Solving for the self-consistent value gives −0.012422374; loadpath is 1.1e-7
from it, inside the ±6.1e-8 rounding envelope of the printed figures it is built
from, while the printed −0.0124228 sits 4.3e-7 away, **7× outside** it. Two
further witnesses: every other LC1 quantity matches the note to ~1e-6, and a
modelling difference would have moved the reactions too; and the axially-flexible
run reproduces Code_Aster's own computed LC1 value to 4e-10.

So the test asserts the note's self-consistent value and **records the printed
figure beside it** in the results table rather than dropping it.

The intensity convention is pinned rather than assumed. Aster's `FORCE_POUTRE`
is force per unit **member** length: rafter DC is 10 m across and √116 = 10.7703
m long, so the two readings differ by 7.7%, and the test asserts the reaction
total is 32310.99 N (= 3000 × √116) and not 30000 N.

### SSLL14 is the strongest result

Twenty-four quantities — horizontal and vertical displacement of the apex, both
support reactions, and (where the note publishes one) the bending moment at the
apex, under five load cases — reproduce F. Voldoire's hand derivation
(V3.90.001, 31 pages). The reference retains bending energy only ("les poutres
sont très élancées"), so the members are posed axially rigid to match it.

Run the same frame with the deck's real `A = 1 m²` and loadpath lands on
Code_Aster's own computed column to ≤4e-5 on every quantity. Both agreements
hold at once, which is what rules out a compensating error.

Load case 1 distributes −3 kN/m along the inclined rafter and load case 5
superposes all four; both were previously unrunnable. See the two notes above.

### SSLL11: the published reference, not the solver, carries the residual

`u_y(D)` differs from the published −5.60084e−3 m by 8.8e−5 relative. Three
independent computations say the published figure is the one that is off:

1. loadpath's direct-stiffness solve: −5.6003458e−3.
2. A from-scratch 2-D truss solver written separately for this check (Python,
   no loadpath code): −5.6003458e−3, agreeing to 10 digits.
3. The **unit-load method** — the method the reference itself used — applied to
   loadpath's recovered member forces: −5.6003458e−3, agreeing to 1.2e−15. This
   is asserted inside the test, so it cannot quietly stop being true.

Code_Aster's own accepted tolerance for this quantity is `PRECISION=3e-4`, and
its computed value sits 2.7e−4 from the reference. loadpath is 8.8e−5 from it.

Welding the pin joints (Aster's modélisation A) moves `u_x(C)` by 0.005% —
confirming the doc's claim that the articulations "modifie peu les résultats" —
and reproduces Aster's `VALE_CALC` to 7e−9.

### VM217: what the 9.3% gap is, and what it is not

Ansys publishes this case with a rotation 9.3% above Hoff's closed form and a
moment 1.9% above it, and states no cause. Two candidates were on the table:
joint-region modelling, and shear flexibility.

| Model | Max rotation [rad] | Ratio | Max moment [in·lb] | Ratio |
|---|---|---|---|---|
| Hoff 1956 closed form | 1.94612e-3 | 1.0000 | 2.814815e7 | 1.0000 |
| loadpath, Euler-Bernoulli, bending only | 1.94612e-3 | 1.0000 | 2.814815e7 | 1.0000 |
| loadpath, + axial flexibility | 1.95113e-3 | 1.0026 | 2.818640e7 | 1.0014 |
| loadpath, + Timoshenko shear, section-integrated I | 2.04113e-3 | 1.0488 | 2.874819e7 | 1.0213 |
| Ansys Mechanical APDL (published) | 2.13e-3 | 1.093 | 2.87e7 | 1.019 |

**Ansys's moment is explained. Ansys's rotation is not, and cannot be.**

Adding the two things the closed form omits but the deck contains — Timoshenko
shear (`BEAM188`/`189`) and the section-integrated `I = 20139 in⁴` rather than
the nominal `20300` — reproduces Ansys's published moment to **0.17%**
(2.87482e7 against 2.87e7). Neither addition gets the rotation past 1.049.

The two published numbers are not independent. For any symmetric portal with a
prismatic span under a symmetric UDL — Euler-Bernoulli or Timoshenko, any column
model, any base fixity — slope-deflection gives

```
M_span_end = 2*(E*I_span/L)*theta - w*L^2/12          hence
M_max      = w*L^2/24 + 2*(E*I_span/L)*theta
```

because the `(4+phi)/(1+phi)` and `(2-phi)/(1+phi)` shear terms sum to exactly 2
when `theta_j = -theta_i`. The test asserts that both loadpath solutions satisfy
this to 1e-9, which is what licenses using it on somebody else's pair. Applied
to Ansys's:

- their rotation 0.213e-2 implies `M_max = 2.9419e7`; they publish `2.87e7`, i.e. **2.5% lower than their own rotation allows**;
- their moment 0.287e8 implies `theta = 2.0348e-3`, i.e. ratio 1.037 — squarely in the shear-flexibility band.

So the 9.3% rotation is not a joint-region effect, not shear, and not any
consistent beam solution of this frame. The deck reads the rotation from a
**hard-coded node number** (`*GET,A,NODE,48,ROT,Z`) and the moment from a
hard-coded element (`*GET,B,ELEM,16,ETAB,B_S`). The moment is the one that
reconciles. We could not confirm what node 48 is without running APDL, and do
not claim to have.

**Carry-over for our own acceptance criteria:** the useful number from VM217 is
not 9.3%. It is **2.1%** — that is how much a defensible beam idealisation of a
stiff-jointed frame moves against an exact answer when you include shear in a
deep section on a short column. Our joint-rate uncertainty lives in the same
class, and this is the honest published magnitude for it.

### CSI 1-018 confirms the mechanism split

The one case that isolates bending, shear and axial deformation with a separate
target for each. All four reproduce:

| Model | loadpath | CSI | rel |
|---|---|---|---|
| A — bending + shear + axial | −2.770764 | −2.77076 | 1.4e-6 |
| B — bending only | −2.723610 | −2.72361 | 1.3e-7 |
| C — shear only | −0.0395427 | −0.03954 | 6.8e-5 |
| D — axial only | −0.00760457 | −0.00760 | 6.0e-4 |

C and D are quoted to 4 and 3 significant figures respectively, which is what
their relative differences reflect.

The problem's support conditions are not stated in its text; they were read off
the published hand-calculation sketch (pin at one base, roller at the other,
reactions 14.4 k, moment carried entirely by the span). That reading is
corroborated by all four targets being reproduced from it, and by models B, C
and D summing to model A — exact superposition, which only holds because the
supports make the frame statically determinate.

## Does this test actually detect a broken solver?

Asserting published numbers is worth nothing if the assertions cannot fail. Seven
deliberate mutations were injected into `include/loadpath/beam_element.hpp`, the
test rebuilt and rerun each time, and the result recorded:

| Mutation | Detected |
|---|---|
| axial `EA/L` off by 1% | yes — 10 assertions fail |
| `Bz` coupling `6EI/L^2` -> `5.9EI/L^2` | yes — 39 assertions fail |
| Timoshenko `(2-phi)` dropped from `Dz` | yes — 1 assertion fails |
| Timoshenko `(4+phi)` dropped from `Cz` | yes — factorisation goes indefinite |
| `Ay` `12EI/L^3` -> `11.9EI/L^3` (x-z block) | yes — factorisation goes indefinite |
| `By` coupling sign flipped on the symmetric pair `k(2,4)`/`k(4,2)` | yes — factorisation goes indefinite |
| all eight `By` signs flipped (a consistent convention change) | yes — 2 assertions fail |
| **one** upper-triangle entry `k(2,4)` alone | **no** |

The last one is invisible on purpose, not by accident: `ldlt` in `linalg.hpp`
reads only `A(j,j)` and `A(i,j)` for `i > j`, so corrupting a single
upper-triangle entry never reaches the factorisation. Matrix symmetry is
asserted directly by the existing `test_beam_element_local`, which is where that
bug class belongs.

The first draft of this test failed the `By`-sign mutations completely: every
case had been posed in the global X-Z plane, which binds in-plane bending to the
local x-y block and never touches the x-z block at all. CSI 1-018 is therefore
run twice, once in each principal plane, against the same four published
targets. That is what makes the sign flip of spec section 2.2 answerable to an
outside reference rather than to our own convention.

### The span-load and joint code, mutated the same way (2026-07-29)

Ten mutations in the four files that carry the new capability, each rebuilt and
the whole 27-test suite rerun. Every one is caught, and none needs a test written
specially for it — the published reference cases catch all ten on their own:

| Mutation | Tests that go red |
|---|---|
| `span_load.hpp` x-z end-1 moment sign flipped | span_loads, reference_cases |
| `span_load.hpp` x-y end-2 moment sign flipped | model_io, span_loads, reference_cases |
| `span_load.hpp` `qL²/12` → `qL²/11` on the x-y pair | span_loads, reference_cases |
| `span_load.hpp` shear split `qL/2` → `qL/2.05` at end 1 | span_loads, reference_cases |
| `span_load.hpp` axial share dropped at end 2 | span_loads, reference_cases |
| `joint_condensation.hpp` LOAD correction dropped (unmodified fixed-end forces) | span_loads, reference_cases |
| `joint_condensation.hpp` STIFFNESS correction dropped | diagnostics, joint_io, joint_payoff, joint_springs, span_loads, reference_cases |
| `joint_condensation.hpp` spring rate applied at half value | joint_springs, span_loads, reference_cases |
| `solver.hpp` span load not subtracted in member-end force recovery | span_loads, reference_cases |
| `assembly.hpp` span load scattered as `T f` instead of `Tᵀ f` | model_io, span_loads, reference_cases |

The two moment-sign rows are the interesting pair. Flipping the x-y sign is
caught by `test_model_io` as well, because that deck's beam runs along +X with
the default orientation so its local y is global +Z; flipping the x-z sign is
invisible there and needs the mirrored-plane runs. That asymmetry is the reason
every transverse case in `test_span_loads.cpp` and CSI 1-008 is run in both
principal planes.

## Capability findings

The 2026-07-28 run of these cases exposed four gaps. All four are closed
(2026-07-29); what each cost, and what replaced it, is below. What is still
missing follows.

### 1. Distributed (span) loads — closed

`Model` now carries `MemberLoad`: a uniform intensity along a member's span, in
global or local components, per unit **member** length. The solver builds the
consistent nodal vector `f = ∫ Nᵀ q dx` itself
(`include/loadpath/span_load.hpp`), condenses it through any joint springs, and
subtracts it back off during member-end force recovery so a loaded member's
reported end forces satisfy its own free-body equilibrium.

Three cases used to hand-compute that vector inside the test; they now state the
load. Their published targets are unchanged, which is the check that the solver
does the arithmetic right. SSLL14's distributed load case, previously skipped
because it needs a global-direction load on an inclined member, now runs.

For a prismatic Euler-Bernoulli **or** Timoshenko element the vector is exact,
not approximate, so one element gives the same nodal answer as sixteen. The
Timoshenko half is the non-obvious part: clamping both ends of a uniformly
loaded shear-flexible beam gives `V = qL/2` and `M = qL²/12` with every shear
term cancelling, so no `φ` appears. `tests/test_span_loads.cpp` asserts that
against the closed-form Timoshenko cantilever rather than asserting it in prose.

Deck syntax is a new optional `member_loads:` block; existing decks are
unaffected.

### 2. Semi-rigid joints on shear-flexible members — closed

`joint_condensation.hpp` used to refuse a rotational joint spring on a member
carrying a Timoshenko shear area, and to refuse a finite shear-translation
spring outright. Both refusals came from the same cause: it applied the
Monforton-Wu **end-fixity-factor** closed form, which is Euler-Bernoulli and has
no translational-spring term.

It now condenses the spring extensions directly:

```
K_eff = k - k[:,P] (k[P,P] + R)^-1 k[P,:]
f_eff = f - k[:,P] (k[P,P] + R)^-1 f[P]
```

with `P` the sprung local DOFs and `R` their rates. That carries whatever the
base element is — Timoshenko included — and treats a translation spring exactly
like a rotation spring, so both refusals are gone with no special cases.

**The published closed form did not disappear; it became the oracle.** The full
Monforton-Wu form is written out in `tests/test_joint_springs.cpp` and swept
against the production condensation over 36 combinations of end-fixity factor
from 0.05 to 0.999: worst entry differs by **1.0e-15** relative. Full releases
(`r = 0`) still produce **exact** zero rows, so a hinge is still an exact
mechanism to the eigensolver rather than a small number.

The rigid limit is still byte-identical. A rigid DOF is the absence of a spring,
never a large rate; an all-rigid joint returns the input matrix unchanged; and a
block with no finite spring couples to nothing in `P`, so its correction is
exactly `0.0`.

Why the spring extension rather than the beam DOF as the unknown: both are the
same algebra, but the extension form's correction **shrinks** as the rate grows,
while carrying the beam DOF recovers a stiff answer by cancelling two nearly
equal large numbers. Measured on a cantilever with `kr/(3EI/L) = 3e9`: 1.3e-9
relative error from the beam-DOF form, round-off from this one.

### 3. Shear-translation joint springs (`ksy`/`ksz`) — closed

Same mechanism as gap 2; a translation spring is just another entry in `P`.
Checked against `δ_tip = PL³/3EI + P/ks` with the rotation left unchanged, in
both bending planes.

### 4. Modified fixed-end forces on a semi-rigid member — closed

`f_eff` above is exactly that quantity. Released end 1 and a uniform span load
gives `[3qL/8, 0, 5qL/8, -qL²/8]`, the published propped-cantilever row, with no
special case for the release anywhere in the code.

### What is still missing

- **Partial-span and trapezoidal loads.** Only the uniform full-span case
  exists; anything else must be posed by splitting the member at the load's ends.
- **Self weight is still lumped, not distributed.** `mass_model.hpp` splits
  `ρAL` half to each end node. For a bar that is the exact consistent vector;
  for a beam it omits the `ρAL²/12` end moments. Converting it to a `MemberLoad`
  would change existing scenario-case numbers and is a separate change.
- **Thermal and prestrain loads**, and prescribed displacement as a load-case
  convenience (`BoundaryCondition::prescribed` is the seam, but there is no
  load-case-level API for it).
- **Off-axis joint compliance.** Joint rates are per local DOF, so a joint that
  couples one local DOF to another cannot be expressed. Nothing in the secured
  reference set needs one.
- **The SVG views draw nodal load arrows only.** A span-loaded model renders with
  no load shown. The numbers are right — `report.hpp` now goes through the
  solver's own `assembleLoads`, so the JSON report's applied total balances the
  reactions, and `test_report` asserts that for a span-loaded model — but the
  picture is incomplete.
- **No end-to-end test of the CLI binary.** Running it by hand is what turned up
  the reporting defect fixed here (the reports were handed the base deck instead
  of the model the load case actually solved, so `applied_total` printed as zero
  on every run beside real reactions). `test_loadcases` now pins the pairing, but
  nothing exercises `src/main.cpp` itself.
- **A real structure that was built, loaded and measured.** See below — this is
  the one that matters.

## What none of this shows

**No case anywhere in the secured set is a real structure that was built, loaded
and measured.** Every exact case here is an idealised textbook frame — which is
exactly what makes its answer exact. This validates the mathematics. It does not
validate the modelling of a car.

The nearest thing to a measured case in the survey, a Formula Student torsion
rig with published stiffness (Padova, Nardin 2015), turned out to publish the
measured stiffness and withhold the frame geometry, so it is not reproducible.

## Provenance and licence

Every licence below was determined by opening the document and reading its own
notice, not by reading a landing page. Where it could not be determined, the
table says so and names what was checked.

| Set | Licence, verbatim where quotable | Reproducible? | Handling here |
|---|---|---|---|
| **Code_Aster** *Manuel de Validation* V3.01 | every page footer reads *"Document diffusé sous licence GNU FDL (http://www.gnu.org/copyleft/fdl.html)"*; the `.comm` decks carry a GPL v3 header | **open** | geometry, materials, loads and reference values all transcribed; the decks themselves are GPL and are deliberately **not** vendored into this repository, which is Apache-2.0 |
| **NASTRAN-95** | NASA Open Source Agreement v1.3 | **open** | secured, and **not used** — see the note below |
| **CSI** SAP2000 *Analysis Verification Examples* | **could not determine.** Problem 1-001 was scanned in full for `copyright\|reserved\|reproduc\|permission\|CSI\|Computers and Structures`: zero hits. `Methodology.pdf` states no terms either. Served without login from CSI's public docs host | **cited** | the numbers are hand calculations from Cook & Young 1985 p.244 and are facts; no PDF or text is redistributed |
| **Ansys** Mechanical APDL *Verification Manual* | **could not determine, and the page argues against reuse.** Footer, verbatim: *"Contains proprietary and confidential information of ANSYS, Inc. … All rights reserved."* Served publicly without login; no reuse grant stated | **cited** | the closed form is Hoff 1956 and is a fact; nothing is redistributed |
| **SOFiSTiK** *VERiFiCATiON Benchmarks* | **determined, and restrictive.** Page 2 of every benchmark, verbatim: *"No part of it may be translated, copied or reproduced, in any form or by any means, without written permission from SOFiSTiK AG."* | **cited** | only the numeric model is transcribed; no text is copied |
| **Cast3M** | *"gratuitement et librement pour l'enseignement et la recherche publique"* — free for teaching and public research, commercial use requires a purchased licence | **not used** | free is not open; only its published `VALID EXAC` / `VALID REFE` / `VERIF` taxonomy is borrowed, and that taxonomy is credited wherever this page uses it |
| SCAD, LIRA | not assessed | **not used** | surveyed and set aside |

### The publicly reproducible set is thin, and that is the honest headline

Of seven cases, **three** are open end to end, and all three are Code_Aster. The
other four are cited corroboration: real, checkable, but not fetchable from here.

NASTRAN-95 is the one that looked like it would double the open set and did not.
All 132 of its `inp`/`out` pairs were classified by solution sequence and element
census. There is **no clean linear-static pure-beam frame benchmark** in the
distribution: the closest candidates need thermal loads, general stiffness
elements, or curved pipe elbows this solver has no element for. More decisively,
its paired `.out` files are NASTRAN's own output — there is no independent
closed-form or bibliographic answer anywhere in the repository, so agreeing with
one is code-to-code agreement (`VERIF`), not evidence of correctness. It is a
scaling exercise, not a validation case, and it is not wired in.

**Our results are ours to publish; other people's problem statements are not.**
That is the whole rule. It follows student-project citation ethics: read it,
run against it, cite it precisely — never redistribute it.

Widening the open set is the most concrete thing an outside contributor can do,
and [`TODO.md`](TODO.md#1-widen-the-publicly-reproducible-set) names the specific
Code_Aster cases to take next.

### What you need in hand to check a row yourself

**Running the suite needs nothing but this repository.** The reference-case test
hard-codes the transcribed numbers, so `make test` passes on a clean clone with
no third-party document present at all. That is deliberate: a check that only
runs if you happen to hold a particular PDF is not a check this project can ship.

**Re-deriving a number is a different question, and the answer differs by row.**

- The three **open** rows — all Code_Aster — need only the public V3.01 *Manuel
  de Validation* and its decks. Fetch them, read the case, run this solver,
  compare. These are the rows to check first, and the reason the
  `Reproducible?` column exists.
- The four **cited** rows cannot be re-derived from anything in this repository,
  because the document they were read out of is not ours to redistribute.
  Checking one means obtaining the source yourself from its publisher, at the
  citation given in the results table and in [`references.md`](references.md).
  For SOFiSTiK **BE1** the manual forbids reproducing any part of it, so that
  row can only ever be checked against a reader's own copy.

Nothing here is hidden behind a door you cannot open — but four of the seven rows
do ask you to go and get the source yourself, and the table says which four
rather than letting you discover it.
