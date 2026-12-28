<!-- @design 2026-12-24 — published structures as decks, compared with their
     printed results by tests/test_published_structures.cpp. -->

# Published structures

`models/published/` holds decks of ten published structures. Eight are of
things that were **built, loaded and measured**: five NASA trusses, two
NACA boxes and a NACA stiffened panel. The other two are frames another research code solved.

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
- Only global stiffness is compared. No member force or stress is.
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

Run 2026-12-24, one change at a time in the generator:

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
| Vieira & Silva: shear modulus as the paper states it | fails |
| Vieira & Silva: one member's section turned 90 degrees | fails |
| Vieira & Silva: strong and weak axes swapped | fails |

## Looked at and not used

- **Formula Student chassis** (Nardin, Padova, 2014/15): measured stiffness, but
  no node coordinates. See [`TODO.md`](TODO.md).
- **Podkowski, 2019**: geometry only in unpublished CAD.
- **NASA TP-3518** and several car-body papers: no usable geometry printed.
