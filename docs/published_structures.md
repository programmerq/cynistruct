<!-- @design 2026-12-24 — published structures as decks, compared with their
     printed results by tests/test_published_structures.cpp. -->

# Published structures

`models/published/` holds decks of thirteen published structures. Eleven are of
things that were **built, loaded and measured**: five NASA trusses, two NACA boxes, a
NACA stiffened panel, and three sets of flat composite or sandwich plates. The other two are frames another research code solved.

```bash
make test ARGS=published_structures            # compare with the printed results
./build/test_published_structures              # the same, with the table
./build/loadpath --solve models/published/nasa_cr4461_section1.yaml --combination torsion
```

The decks are written by `tools/gen_published_decks.py`, and a test fails if the
two drift apart. Each deck's header lists what its source gives, with pages, and
what had to be supplied here. Nothing was adjusted to improve agreement.

## Results

"Model" is the authors' own analysis. "Test" is their measurement.

| Structure | Quantity | Against their model | Against their test |
|---|---|---|---|
| NASA CR-4461, four 10-bay trusses | tip and mid bending deflection | within 0.5% (section 4: 1.7%, see below) | 2 to 12% too stiff, mean 6.2% |
| | tip and mid twist | within 0.5% | mean error 7.5%, 6% too stiff to 12% too soft |
| NASA TM-4371, 8-bay truss | load per unit deflection | 451 to 471 lbf/in, theirs 446 | 445 lbf/in: 1 to 6% too stiff |
| | sideways drift from the lacing | -0.0172 to -0.0180 in, theirs -0.0178 | not reported |
| NACA TN 872 / 953, monocoque box | twist rate in three bays | within 1.1% | torsional stiffness 10% too high |
| the same box, skin as sheet | centre-bay skin shear stress | cover 1% low, web 1% high | torsional stiffness 0.4% high |
| NACA TN 2414, box with posts | buckling moment, extrapolated | 5% above | 7% above |
| NACA TN 856, stringer panels 7 to 9 | strain at which the sheet buckles, extrapolated | 18% below | tests gave 3.3, 2.5 and 2.0e-4; ours 2.05e-4 |
| NASA TP-3007, six graphite-epoxy laminates | buckling load | 0.2% below to 3.3% above | 5% below to 13% above, mean 4% above |
| | the same with a 3 in hole | not printed | 5% below to 9% above, mean 2% above |
| | end stiffness | exact | 4% below to 32% above, mean 10% above |
| NASA TP-1081, one carbon-epoxy sheet at seven angles | stress at first failure | not printed | 18% below to 11% above, mean 5% below |
| NACA TN 2637, eight sandwich plates | buckling load | 0.5 to 4% above | 6% below to 8% above, mean 2% above |
| NACA TN 2581, ten sandwich plates | deflection under pressure | 0.5 to 2.4% less | 11% less to 8% more, mean 1.5% less |
| Vieira & Silva, two frames | all displacements, five nodes | every printed digit | no test exists |

The CR-4461 authors report mean errors of 5.7% and 7.61% for their own model
against the same measurements (p. 5-28), so most of the gap to test belongs to
the idealisation or the test, not to this solver.

## What this does and does not show

It shows that, for these structures and a model built from the printed data, the
answer lands about as close to measurement as the authors' own analysis did.

It does **not** make this a validated solver for vehicle structures:

- The trusses are bolted struts carrying almost pure axial force. TM-4371 puts
  99% of the strain energy in axial deformation; the deck gives 99.8%. They say
  little about frames that work in bending.
- **No welded joint is tested here**, and joint compliance usually dominates a
  welded frame. The shipped joint rates remain uncalibrated.
- Only global stiffness and buckling are compared, and the breaking stress of plain
  strips of one composite. No member force or stress is, nor the strength of a laminate
  with layers at different angles.
- The cases were solved after their answers were known.

## The cases

### NASA CR-4461: ten-bay trusses

Gronet, Davis, Kintis, Brillhart and Atkins, *Design, Analysis, and Testing of
the Phase 1 CSI Evolutionary Model Erectable Truss*, NASA CR-4461, August 1992,
<https://ntrs.nasa.gov/citations/19920022856>. The strongest case: every strut
stiffness was itself measured (Table 3-7, p. 3-25), and the report prints a map
of each truss (pp. B-2 to B-5).

- **Test values are approximate**, in the report's own word: peak force over
  peak deflection (p. 5-28). Only counter-clockwise torsion is used. The authors
  suspect their fixture added bending to the clockwise runs.
- **Section 4 bending** is 1.7% off their model with the measured longeron
  stiffness, 264,236 lb/in. With the nominal 260,300 lb/in from the same table it
  is within 0.5%. Their Section 4 model probably kept the nominal value; the
  report does not say. The deck uses the measured one.
- **A blind spot:** removing the diagonals inside the cross-frames changes none
  of these results, because neither load works them.

### NASA TM-4371: eight-bay truss

Sutter, Wu, Riutort, Laufer and Phelps, *Structural Characterization of a
First-Generation Articulated-Truss Joint for Space Crane Application*, NASA
TM-4371, May 1992, <https://ntrs.nasa.gov/citations/19920015962>. Results are on
p. 9 and in Fig. 14, p. 11. The report does not give the tubes' modulus, so the
test runs 10.0e6 and 10.6e6 psi and reports the band.

The sideways drift is a sharp check on the geometry. With the lacing all running
one way it becomes +0.125 in.

Its natural frequencies were measured too (Table 1, p. 14), and p. 8 gives the
masses: tube 0.1 lbm/in^3, 0.44 lbm for each strut end, 0.8 lbm for each node.

| Mode | Measured, Hz | Their model | Here, 10.0e6 psi | Here, 10.6e6 psi |
|---|---|---|---|---|
| 1, bending | 6.79 | 6.77 | 6.72 | 6.86 |
| 2, bending | 7.00 | 7.02 | 6.97 | 7.12 |
| 3, twist | 24.84 | 24.41 | 24.25 | 24.83 |
| 4, second bending | 31.88 | 31.38 | 31.11 | 31.80 |
| 5, second bending | 33.15 | 32.93 | 32.59 | 33.30 |
| 6, lengthways | 47.18 | 46.60 | 46.27 | 47.21 |

The mode names are the report's; only the frequencies were compared, not the shapes.

### NACA TN 872 and TN 953: a stressed-skin box

Levy, McPherson and Ramberg, *Torsion Test of a Monocoque Box*, NACA TN 872,
November 1942, <https://ntrs.nasa.gov/citations/19930081651>; McPherson,
Goldenberg and Zibritosky, *Torsion Test to Failure of a Monocoque Box*, NACA TN
953, October 1944, <https://ntrs.nasa.gov/citations/19930081727>.

This is the closest thing found to a **unibody** test article: thin sheet on
stringers and bulkheads, carrying torsion in its skin. It is an aircraft box, not
a car body. A search for a car body with published geometry and measured
stiffness found none.

Two decks model it. `naca_tn872_monocoque_box.yaml` came first and has no sheet
in it: it replaces each skin panel with crossed
diagonals of the same shear stiffness, derived in its header.

- The substitution works for overall twist: within 1.1% of the authors' theory
  in every bay, and changing by under 0.3% when the mesh is doubled.
- The simple alternative, one closed tube by Bredt's formula, is worse. The
  printed twist (2.3e-9 rad/in per in-lbf, p. 7) implies 4.35e8 lbf-in², 19%
  below the measured 5.40e8 (TN 953, p. 4), because it lets the ends warp.
- **It cannot follow skin buckling.** Buckles were first seen at 40,800 in-lbf
  (TN 872, p. 5), with little effect at first. Above about 100,000 in-lbf the
  measured stiffness fell to 3.70e8 (TN 953, p. 4).
- Forces in the diagonals are not skin stresses.

`naca_tn872_monocoque_box_sheet.yaml` models the skin, webs and bulkheads as
sheet (`shell_element.hpp`), from the dimensions in TN 872 Figure 1.

- Torsional stiffness between bulkheads 1 and 4 is 5.42e8 lbf-in², against
  5.40e8 measured. **Read that as "within about 7%", not 0.4%:** leaving out the
  extra 1/8 in end covers gives 5.01e8. They are on the drawing, so they are in
  the deck, but one detail moves the answer by more than the error.
- Four times the elements changes it by 0.4%, ten times the bulkhead thickness
  by 1.2%.
- Shear stress in the centre bay is 0.0644 psi per in-lbf in the cover and 0.0332
  in the web. The report's theory gives 0.0651 and 0.0329 (pp. 20, 22) and it
  calls the measured stresses in close agreement.
- It is still linear, so the buckling limit above applies to it too.

The estimate in `panel_buckling.hpp` puts buckling at these torques, in in-lbf:

| | Estimate | Report's theory | Seen in the test |
|---|---|---|---|
| Middle-bay covers | 30,900 to 34,800 | 34,700 with supported edges, 58,200 clamped (TN 872 p. 22) | 40,800, near the middle of the box |
| Webs | 274,000 | 239,000 (TN 953 p. 17) | 250,000 (TN 953 p. 5) |
| Any panel | 22,700, a cover beside the far end | not given | not reported |

- The covers come out low, as they should: rivets and stringers partly clamp the
  edges, and the estimate gives no credit for that.
- **The webs come out 10% high.** The covers have buckled long before and passed
  load to the webs, which a linear solve cannot see. The report's theory allows
  for it. Only the first buckle in an estimate like this can be on the safe side.
- The lowest panel is near the end, not in the middle where buckling was seen.
  The worst stress in a panel is used for all of it, which is harsh where the
  stress changes quickly, as it does beside the end plates.

The buckling solve (`buckling.hpp`) was run on the same box with the middle bay
refined, `tn872_shell(n=4, k=K, middle=4 * K)` in `tools/gen_published_decks.py`.
The first factor is always in the middle bay's outer cover panels:

| Elements across a 4 in cover panel | First buckling torque, in-lbf |
|---|---|
| 4 | 132,000 |
| 6 | 75,000 |
| 8 | 63,800 |
| 12 | 57,400 |
| extrapolated from the last two | about 52,000 |

- That sits inside the report's 34,700 to 58,200, near the clamped end, and 28%
  above the 40,800 seen. A perfect flat sheet should buckle later than a real one.
- The other bays were left coarse, so this speaks only for the middle one.
- **The deck as shipped is far too coarse for this.** It reports 778,000 and
  warns `MESH TOO COARSE`.

### NACA TN 2414: a box beam stiffened by posts

Barrett and Seide, *An Experimental Determination of the Critical Bending Moment of
a Box Beam Stiffened by Posts*, July 1951. Two thick covers, channel webs and 18
posts, bent until the compression cover buckled. Dimensions from p. 2 and Figure 1.

| Elements per post bay | Buckling moment, million in-lbf |
|---|---|
| 4, the deck as shipped | 2.92 |
| 6 | 2.77 |
| 8 | 2.72 |
| extrapolated from the last two | about 2.65 |
| Report's theory (p. 3) | 2.52 |
| Measured (p. 3) | 2.47 |

- The cover's middle bays buckle alternately up and down, as the report found. Its
  theory keeps the cover still at the posts; here it moves there too, by 15 to 40%
  as much.
- Steel plates at the ends stand in for the test's end supports. That is a guess.
- The report saw the covers dish by about their own thickness before buckling. A
  linear solve has none of that.

### NACA TN 856: sheet and stringers in compression

Levy, McPherson and Ramberg, *Effect of Rivet and Spot-Weld Spacing on the Strength
of Axially Loaded Sheet-Stringer Panels of 24S-T Aluminum Alloy*, August 1942.
Panels 7, 8 and 9: 0.025 in sheet with three Z stringers 4 in apart, alike but for
rivet spacing.

| Elements between stringers | Strain at which the sheet buckles |
|---|---|
| 4 | 2.44e-4 |
| 8, the deck as shipped | 2.14e-4 |
| 12 | 2.09e-4 |
| extrapolated from the last two | about 2.05e-4 |
| Report's theory, edges clamped (Table 5) | 2.5e-4 |
| Measured, panels 7, 8 and 9 (Table 5) | 3.3, 2.5 and 2.0e-4 |

- The outer bays buckle first here, their outside edge being simply supported. The
  report's theory clamps every edge, which is most of the difference.
- The stringer's inertias are worked out from its drawing, not given.

### NASA TP-1081: carbon-epoxy strips pulled off the fibre direction

Sinclair & Chamis, *Mechanical Behavior and Fracture Characteristics of Off-Axis Fiber
Composites, 1: Experimental Investigation*, December 1977. Strips 0.5 in wide, all eight
layers one way, cut from one sheet of Modmor I / ERLA-4617 at angles to the fibres. Breaking
stress in ksi (Table II, p. 13):

| Angle, degrees | 5 | 10 | 15 | 30 | 45 | 60 | 75 |
|---|---|---|---|---|---|---|---|
| Ours | 61.4 | 40.9 | 28.2 | 12.1 | 7.2 | 5.1 | 4.2 |
| Test | 55.2 | 49.8 | 28.7 | 12.7 | 7.5 | 5.7 | 4.5 |
| Difference | +11% | -18% | -2% | -5% | -5% | -10% | -6% |

- `tests/test_layer_failure.cpp` builds each strip and solves it; there is no deck. The strips
  at 0 and 90 degrees supply two of the strengths, so they are not compared.
- **One strip was tested at each angle** (p. 3), so the scatter is unknown. The rule cannot
  follow both 5 and 10 degrees: the measured stress barely falls between them.
- The shear strength is the laboratory's 8.0 ksi (Table I). How it was measured: could not
  determine from this report. The maker's 6.52 ksi would put the mean 12% below.
- It says nothing of compression, which was not tested, or of layers at several angles.

### NASA TP-3007: graphite-epoxy plates in compression

Nemeth, *Buckling and Postbuckling Behavior of Square Compression-Loaded
Graphite-Epoxy Plates With Circular Cutouts*, August 1990. Six laminates, 9.5 in
square between supports and about 0.11 in thick, whole and with a central hole. The
two decks list all six; the test swaps them in turn. Loads in lbf (Tables 2 to 8).

| Laminate | Ours | Report's analysis | Test | With 3 in hole: ours / test |
|---|---|---|---|---|
| all at 0 | 9,390 | 9,272 | 9,256 | 1.09 |
| all at 90 | 2,555 | 2,473 | 2,292 | 1.09 |
| 0 and 90 | 6,640 | 6,544 | 6,950 | 0.96 |
| 30 and -30 | 9,937 | 9,898 | 10,105 | 0.95 |
| 45 and -45 | 10,935 | 10,962 | 9,651 | 1.07 |
| 60 and -60 | 5,950 | 5,944 | 5,790 | 0.98 |

- The shipped mesh reads 1 to 3% high; elements half the size close most of the gap to
  the report's analysis.
- **The measured end stiffnesses run low, and the reason lies in the tests.** Whole
  plates come out up to 32% stiffer here than in the test, yet exactly as the report's
  own Table 8. Over all 40 plates, holes of every size, ours is 22% higher on average
  (`python3 experiments/plate_holes.py`). Four things point at the tests:
  - Aluminium, whose stiffness is not in doubt, is 16% soft without a hole.
  - A 1 in hole should cost 2 to 5%, by this solver and by a closed form. The tests lose
    up to 32%, and 12% in aluminium.
  - The plate with every layer at 90 tests 16% stiffer with a 4 in hole than whole. Cutting
    material out of an elastic plate cannot stiffen it.
  - The report took slack in the fixture out of every curve (p. 3), and found the ends of
    one holed plate badly machined (pp. 4 and 12), which it thinks made that one stiffer.
- **Extra movement at the ends would explain most of it, but is not proved.** Letting
  every plate's ends give 0.29 thousandths of an inch per 1000 lbf, fitted, brings the
  average from 22% to 4% high and the scatter from 0.26 to 0.17. What is left varies
  from plate to plate. The report does not say where on the fixture it measured. A bow in the
  sheet was ruled out for aluminium: it would have to be about 0.3 of the thickness, and
  the sideways movement in the report's figure 3 shows a few hundredths.
- The buckling loads do not use that measurement, and agree far better.
- Table 8's aluminium figures fit E = 10.0e6 psi, not the 11.0e6 the text gives
  (inferred by working both back). The aluminium plates were not modelled.
- The report gives no shear moduli through the thickness. Halving the assumed ones
  lowers the loads by 0.5 to 1.2%.

### NACA TN 2637: sandwich plates in compression

Seide, February 1952, Table 3: aluminium faces of about 0.013 in on a 0.25 in cellular
cellulose acetate core. One of each size is compared, eight of the 24. The core is so
soft in shear that it halves the buckling coefficient of the smallest plates.

- The smallest plate is 4% above the report's theory; the rest are within 1.5%. A
  separate energy solution of the same equations, run once, gives 637 lbf/in for it.
  This solver settles at 638 on a fine mesh and the report prints 615, so that entry of
  its table looks wrong. For three other rows all three agree within 1.3%.
- **Not compared: the report's balsa-core plates** (Table 2). Its own theory is 12 to 45%
  above those tests, average 26%, and says no more than that agreement is poor. This
  solver would miss them by about as much.

### NACA TN 2581: sandwich plates under pressure

Yen, Gunturkun and Pohle, December 1951, Table I: square plates with 0.032 in aluminium
faces on balsa, all ten rows. The largest misses are the two smallest plates,
which moved 10 to 11% more in the test. The report puts its own shortfall down
to the edges: both faces held in the theory, one resting on knife edges in the test.
Its Tables II and III, other cores, were not used.

### Vieira & Silva: two frames from another code

Vieira and Silva, *Elastoplastic analysis of reinforced concrete space frames
using the uniaxial and biaxial bending method*, Acta Scientiarum. Technology 45,
e60188, <https://doi.org/10.4025/actascitechnol.v45i1.60188>, CC BY 4.0. Tables
3 to 6, 8 to 11, 13 and 16.

Agreement here is code against code. The paper attributes the frames to Harrison
and to Gere and Weaver; those books were not consulted, so these are not
textbook answers.

- **The shear modulus is inferred.** The stated formula gives 0.4167 E, which
  does not reproduce the paper's tables; 0.40 E does. Agreement in torsion is
  therefore not independent evidence.
- The paper also prints SAP2000 results. Adding shear flexibility with a shear
  area of 5/6 A (inferred) reproduces them, except one deflection that differs by
  0.007%. The cause was not determined.

## Breaking it on purpose

Run 2026-12-24, 2026-12-30 for the plates and 2026-12-31 for TP-1081, one change at a time:

| Change | Result |
|---|---|
| CR-4461: one face of section 1 laced the other way | fails |
| CR-4461: section 2 longerons at nominal stiffness | fails |
| CR-4461: diagonals 5% stiffer | fails |
| CR-4461: cross-frame diagonals removed | **still passes**; see the blind spot above |
| TM-4371: all lacing one way | fails |
| TM-4371: joint hardware ten times stiffer | fails |
| TN 872: far end free to warp | fails |
| TN 872: cover shear stiffness up 5% | fails |
| TN 872: corner flange area halved | fails |
| TP-1081: shear left out of the matrix's failure | fails |
| TP-1081: strengths pulled and pressed across the fibres swapped | fails |
| TP-3007: E2 up 20% | fails |
| TP-3007: one of each pair of skew layers turned the wrong way | fails |
| TP-3007: laminate not mirrored | fails |
| TP-3007: loaded ends not clamped | fails |
| TP-3007, with hole: layers 10% thicker | fails |
| TP-3007, small hole: 2 in where the closed form has 1; layers turned a quarter; G12 three times | fails |
| TN 2637: core 30% stiffer in shear | fails |
| TN 2637: sides not clamped | fails |
| TN 2581: core 30% stiffer in shear | fails |
| TN 2581: pressure up 5% | fails |
| Vieira & Silva: shear modulus as the paper states it | fails |
| Vieira & Silva: one member's section turned 90 degrees | fails |
| Vieira & Silva: strong and weak axes swapped | fails |

## Looked at and not used

- **Formula Student chassis** (Nardin, Padova, 2014/15): measured stiffness, but
  no node coordinates. See [`TODO.md`](TODO.md).
- **Podkowski, 2019**: geometry only in unpublished CAD.
- **NASA TP-3518** and several car-body papers: no usable geometry printed.
