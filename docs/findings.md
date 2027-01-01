# Findings log

What was learned by running things, failures included. Newest first. Each entry
says how to repeat it. The shapes are invented; none is a real structure.

## 2027-01-01: a convertible's windshield frame upside down, with and without glass

**The glass barely helps a windshield frame hold the car up.** It adds 3 to 5% in stiffness and lets the
metal take 4 to 9% more before it yields. Repeat with `python3 experiments/windshield_frame.py`.

The frame is approximate: about the size of a first-generation Mazda Miata, with that car's glass size and
weight, and every steel section guessed. Loads are in car weights, 9709 N.

| Push on the header's ends | Glass | Stiffness, N/mm | Metal first yields | First buckles |
|---|---|---|---|---|
| Straight down, both ends | no | 842 | 0.57 | 46 |
| | yes | 864 | 0.59 | 45 |
| Roof crush angles, one end | no | 427 | 0.31 | 31 |
| | yes | 449 | 0.34 | 24 to 28 |
| Straight sideways, one end | no | 757 | 0.32 | 24 |
| | yes | 1868 | 0.83 | 10 to 11 |

- **Why so little:** the pillars lean back, so weight on the header folds them rearward about their feet, and
  the glass simply tips with them. Pushed sideways, the opening would go out of square. The glass stops that, and
  the frame is 2.5 times as stiff. A closed car's roof stops the folding, so this says nothing about those.
- **Yield comes long before buckling**, at a pillar's foot. Yield is not collapse: the frame would carry more
  while it bends, and nothing here follows it.
- **The comparison holds; the car weights do not.** Over 16 changes to the guesses the glass adds 1 to 10% straight
  down and 3 to 13% at the crush angles. First yield with glass runs from 0.20 to 0.95 car weights, mostly on
  the pillar's section. The top end of both gains needs urethane twelve times as stiff as its data sheets say.
- **The glass and bead are not the limit** in the first two. At first yield the glass is at about a twentieth of its breaking stress,
  and the bead carries less shear than that share of its own. Glass edges, and pull on the bead, were not judged.
- **First answer, wrong:** glass seemed to cut the buckling load from 46 to 8, then to 1.9 on finer meshes.
  One layered sheet over so soft a film ripples at ever shorter waves. With each ply a sheet of its own the
  answer is steady straight down, and still drops from 28 to 24 at the crush angles on a mesh three times finer.
- **Found on the way:** `roofcrush` pushed the roof forward. The standard's plate is low at the front
  (49 CFR 571.216a S7.3), which pushes it back. Fixed; the two-door demo's stiffness there moved by 0.1%.

## 2026-12-31: a published breaking test of a composite, and what it leaves open

NASA TP-1081 pulled strips of one carbon-epoxy sheet at seven angles to its fibres. Hashin's rule,
given the laboratory's strengths, lands 18% below to 11% above, mean 5% below
([`published_structures.md`](published_structures.md)).

- **The two worst angles miss in opposite directions.** At 5 degrees it reads 11% high, at 10
  degrees 18% low, and one strip was tested at each, so scatter cannot be told from error.
- **The shear strength decides it.** With the maker's 6.52 ksi in place of the laboratory's 8.0,
  the mean goes from 5% to 12% low.
- To repeat: `./build/test_layer_failure`.

## 2026-12-31: half a free body among very stiff joints

`--frequencies` gave three near-zero frequencies for a free half body of sheets with thousands of
stiff, weightless joints, and marked them as incomplete.

- **Cause: supports along the centre plane made it look held**, and rounding in the stiff joints hid
  the three free motions.
- **The first fix was not enough.** The search then started from the average element, which the
  joints set, and missed the lowest frequencies.
- **The second was worse:** at one joint stiffness it vouched for frequencies that were rounding.
  A floor set by what rounding can produce closed that.
- To repeat: part (E) of `tests/test_frequencies.cpp`.

## 2026-12-30: where the time goes in a large sheet solve

Nearly all of it is in factoring the stiffness matrix, and most of that was waiting for memory:
every row read the whole finished part again.

- Taking eight rows per pass, with sums the compiler can run in vector registers, cut the
  NACA TN 872 box at three times its mesh (9,162 nodes) from 13.6 s to 4.9 s.
- Movements agree with the old order of summing to 2e-9 of the largest.
- To repeat: multiply every `mesh:` in `models/published/naca_tn872_monocoque_box_sheet.yaml`
  by 3 and time `--solve` before and after this change.
- Memory is now the limit. A sheet structure of 40,000 nodes needs 4.6 GB, which only a
  better ordering will cut.

## 2026-12-30: a sound frame that `--diagnose` called loose

A frame of about 100 nodes was reported with eight mechanisms. It has none: `--frequencies`
finds six rigid motions and then real vibration, checked by count.

- **Cause: mixed units.** The check compared bending stiffness in N/mm with the turning
  stiffness of one short stout member in N.mm. It called a joint with 0.5% of its member's
  stiffness missing.
- **The first fix was not enough.** Scaling the eigenvalues alone still called pivots
  of 10 N/mm zero. The pivots and the dead-direction scan had the same fault.
- **An old test had hidden it.** Its hinge was described as 1e-7 of the member's
  stiffness and was really 5e-5, so it held the false alarm in place.

## 2026-12-30: why the composite plates tested softer than they should

`python3 experiments/plate_holes.py` runs all 40 plates of NASA TP-3007 against their
measured end stiffness. The whole ones had come out up to 32% stiffer here, and one with
a hole 60%.

- **The solver is not the cause.** What a 1 in hole costs matches a closed form to 1% of
  the plate's stiffness, now a test. The measured losses are up to nine times that, and
  five times in aluminium.
- **The tests contradict themselves.** One plate got 16% stiffer when a 4 in hole was cut in it.
- **Likely cause: the ends moved more than the plate did**, by an amount that differs
  from plate to plate. One fitted allowance removes most of the average error and a third
  of the scatter. The report cannot confirm it.
- **First guess, wrong:** a slight bow in each sheet. It fits the size of the error in
  four of the plates, but the report's sideways movement for aluminium is ten times too small.
- **For later:** measured end movement is weak evidence for stiffness. Look for
  strain gauges or a gauge length clear of the ends.

## 2026-12-30: a body's own frequencies, its panels kept from drumming

`--no-drumming` moves each panel's mass to its corners. Same shapes, nothing holding
them; repeat with `python3 experiments/shapes.py`. The bulkhead and thick-sheet rows
need the arguments of its `body()` changed.

| Shape | Lowest of all, Hz | Lowest with no drumming, Hz | Share of mass moving |
|---|---|---|---|
| Crude car body, tube across the roof | 14.0 | 57.7 | 34% |
| Same, no bulkheads | 14.0 | 44.6 | 38% |
| No roof | 14.0 | 31.0 | 51% |
| No roof, sheet four times as thick | 21.5 | 21.8 | 48% |
| Ladder with a flat floor | 14.0 | 40.6 | 40% |

- **The roof nearly doubles the body's first frequency**, 31 to 58 Hz. The plain solve
  gives 14 Hz for both, because it finds the floor drumming.
- **The two solves agree where nothing drums first**: 21.5 and 21.8 Hz.
- **A bare ladder frame is 43.8 Hz and its floor brings it to 40.6.** The floor
  adds mass and no stiffness. The 14 Hz logged before was the floor alone.
- **Not every body mode is the whole body.** Just above 57.7 Hz comes 57.9, with 16% of
  the mass moving, and 62, with 5%: the ends of the sides flapping. The share was added
  to the report because those pairs looked like body modes in the first list.
- **The first try was fooled by the roof.** Its middle joint is held by nothing,
  so it drummed at 15.5 Hz with its mass there. Such corners are now counted
  and reported, and a light tube across the roof was added for the table above.

## 2026-12-30: the same shapes in composite and sandwich skins

Repeat with `python3 experiments/skins.py`. Every panel keeps its mass; what it is made
of changes. A foam core takes a third of that mass. Tubes stay steel. Material figures
are round numbers for each kind, not a supplier's.

| Crude car body, 97 kg | Panel, mm | Twist, N m/deg | Bend, N/mm | Lowest frequency, Hz | First buckle, bend |
|---|---|---|---|---|---|
| Steel sheet | 0.8 | 7,560 | 3,670 | 14 | 0.44 |
| Aluminium sheet | 2.3 | 7,560 | 3,670 | 40 | 3.7 |
| Carbon sheet, four directions | 3.9 | 7,650 | 3,690 | 51 | 6.1 |
| Steel faces on foam | 35 | 9,280 | 3,890 | 66 | 93 |
| Aluminium faces on foam | 36 | 9,280 | 3,900 | 66 | 96 |
| Carbon faces on foam | 38 | 9,790 | 3,980 | 67 | 93 |

| Closed box, 62 kg | Panel, mm | Twist, N m/deg | Bend, N/mm | First buckle, bend |
|---|---|---|---|---|
| Steel sheet | 1.0 | 87,000 | 18,600 | 0.15 |
| Aluminium sheet | 2.9 | 84,700 | 18,300 | 1.3 |
| Carbon sheet, four directions | 4.9 | 104,000 | 22,300 | 2.9 |
| Steel faces on foam | 44 | 60,200 | 13,100 | 103 |
| Carbon faces on foam | 47 | 72,200 | 15,700 | 112 |

1. **At equal mass, a new skin material barely stiffens the car body.** Steel to carbon
   gains 1% in twist and under 1% in bending. The door openings and
   the tubes round them set the stiffness, not the sheet.
2. **What it buys is resistance to buckling and drumming.** Plain aluminium sheet of
   the same mass is nearly three times as thick and buckles at eight times the load.
3. **A sandwich makes the closed box softer.** Its twist stiffness comes from sheet
   working in its own plane, and the core takes a third of the mass and gives none of
   that: 60,000 against 87,000. It was never short of stiffness, only of stability.
4. **Read the factors near 100 as "not by buckling".** Something this solver does not
   check would fail first: the core, a face wrinkling, or a joint.
5. **Rounding was reported as buckling, and is fixed.** The ladder with a layered floor,
   which only bends, "buckled" at 1e17 times its load. The in-plane force there is
   rounding. Force under a billionth of the largest in the structure now counts as none.

## 2026-12-30: published laminate and sandwich plates

Details in [`published_structures.md`](published_structures.md). Mean of ours over test:

| Plates | Ours / test, mean | Range |
|---|---|---|
| Graphite-epoxy, buckling, six laminates | 1.04 | 0.96 to 1.13 |
| Same with a 3 in hole | 1.02 | 0.95 to 1.09 |
| Foam-core sandwich, buckling, eight sizes | 1.02 | 0.94 to 1.08 |
| Balsa-core sandwich, deflection, ten plates | 0.99 | 0.89 to 1.08 |

- **The layered element needed no change.** It was written to take any 6 x 6
  stiffness, and the first run matched every closed form.
- **Two of the tests' own numbers look wrong or incomplete.** End stiffness in the
  graphite-epoxy tests falls short of the material's own by up to a quarter, for
  aluminium too, and its aluminium tables use a different modulus from its text.
- **Balsa cores in compression are not predicted**, by the report's theory or, going
  by how close the two are, by this solver.

## 2026-12-27: invented shapes and sheet metal

Repeat with `python3 experiments/shapes.py` and `python3 experiments/box_sweep.py`
after `make`. Every shape is steel, 2400 x 1200 mm. "First buckle" is the factor on
the load: 1000 N m of twist, or 5000 N at mid-span.

| Shape | kg | Twist, N m/deg | Bend, N/mm | First buckle, twist | First buckle, bend |
|---|---|---|---|---|---|
| Ladder frame | 49.5 | 1,500 | 1,100 | none | none |
| Ladder with crossed tubes | 67.7 | 1,690 | 1,140 | none | none |
| Ladder with a flat floor | 67.6 | 1,500 | 1,100 | none | none |
| Ladder with a pleated floor | 70.6 | 1,510 | 1,440 | 49 | 17 |
| Slotted upright sheets, no skin | 26.8 | 1 | 890 | 0.11 | 0.10 |
| Open tray, 1 mm sheet | 39.6 | 0.4 | 7,380 | 0.56 | 0.06 |
| Closed box, 1 mm sheet | 62.2 | 87,000 | 18,600 | 0.85 | 0.15 |
| Closed box, both ends open | 56.5 | 5 | 17,600 | 0.30 | 0.15 |
| Closed box with 25 mm tubes at the joints | 84.3 | 94,500 | 23,300 | 4.9 | 1.1 |
| Crude car body, door openings open | 97.1 | 7,560 | 3,670 | 0.97 | 0.44 |
| Same, no roof | 82.8 | 1,560 | 1,890 | 3.8 | 0.61 |
| Same, no bulkheads | 88.8 | 3,860 | 3,660 | 1.3 | 0.44 |
| Same, sheet filling both screens | 106.4 | 38,000 | 3,680 | 0.83 | 0.44 |

Buckling factors come from 75 mm elements. On half that size the body's fall by
about 12% and the ribbed box's by 7 to 11%. The stiffnesses move by under 4%.

**What the shapes say**

1. **Closing the box is everything in twist.** The lid adds 57% to the tray's mass
   and multiplies its twist stiffness by about 200,000. Bredt's formula
   gives 99,000 for the closed box; the solver gives 87,000, lower because its end
   sheets give a little.
2. **A closed box with no ends is almost as floppy as the open tray.** Its cross-section leans
   into a lozenge. Two thin end sheets, 5.7 kg, take it from 5 to 87,000.
3. **A flat floor adds nothing to a ladder frame in twist or bending.** It lies in
   the plane both motions leave alone. Sheet works in its own plane or not at all.
4. **On the car body, the screens are worth more than the roof.** The roof takes
   twist from 1,560 to 7,560. Filling both screens takes it to 38,000. Sheet at
   0.8 mm stands in for bonded glass here, and glass is about a third as stiff.
5. **Stiffer is not later to buckle.** The body without its roof buckles later in
   twist than the body with one, because the stiffer path draws the load.
6. **Several shapes buckle under modest loads.** The plain 1 mm box folds at 15% of
   the bending load. Its stiffness figure is an upper bound that never applies.

**Stiffness per kilogram** (`box_sweep.py`)

- Without a buckling check, the plain box gives 1,399 N m/deg per kg at every sheet
  thickness from 0.5 to 2 mm. A sweep on that number would pick foil.
- Of the 20 combinations, 9 carry both loads. The lightest is 84 kg, 1 mm sheet
  with 25 mm tubes, and it only just holds: at 37.5 mm elements its factor drops
  from 1.06 to 0.98. **Treat it as failing.** The next lightest, 98 kg with 40 mm
  tubes, reads 1.2 on the 75 mm mesh and was not refined.
- Tubes along the joints add 4 to 19% to twist stiffness and multiply both buckling
  loads by at least 3.5.

**What went wrong, or nearly did**

- **The panel estimate is unsafe where a panel's edge is free.** On the slotted
  sheets it says 0.99 in twist; the solve says 0.11. Reports do name the loose edge,
  but the number still looks usable. The same happens on the plain box, 1.67
  against 0.85, where flat sheets meet with no stiffener between them.
- **It is far too safe in the other direction on the ribbed box in bending:** 0.28
  against 1.06. It applies the worst stress in a panel to all of it, and the load
  goes in at points. The estimate is a prompt to run `--buckling`, not a substitute.
- **A coarse mesh can hide buckling completely.** The first solve of the NACA box
  covers gave 778,000 in-lbf where a fine mesh gives 57,000. That is why
  `MESH TOO COARSE` exists.
- **A beam that ends at one node of a sheet has no real stiffness there.** It
  softens without limit as the mesh is refined, if it carries a moment in the
  sheet's plane. Two of the shapes load a sheet at a point, so their bending
  figures drift down slowly for a related reason.
- **Neighbouring panels must agree on their shared edge.** The first car body was
  refused for this. The error named the edge, and the script now works the counts out.

A band with one side and one edge (`mobius`) also runs without trouble: 1.5 times
the bending load to buckle it. Nothing in the element needs a sheet to have an
inside and an outside.

## 2026-12-27: natural frequencies of the same shapes

The last column of `experiments/shapes.py`, nothing holding the structure. Halving
the element size moves these by 4% at most.

| Shape | Lowest frequency, Hz |
|---|---|
| Ladder frame | 43.8 |
| Ladder with a flat floor | 14.0 |
| Ladder with a pleated floor | 9.7 |
| Closed box, 1 mm sheet | 3.2 |
| Closed box with 25 mm tubes at the joints | 22.9 |
| Open tray | 0.9 |
| Crude car body, with or without its roof or bulkheads | 14.0 |
| Same, sheet filling both screens | 11.8 |

- **The lowest frequency says little about a body with flat panels.** The floor drums
  at 14 Hz long before the car body bends or twists, so taking the roof off leaves
  the figure alone while twist stiffness falls to a fifth. With sheet
  four times as thick the floor stops drumming first, and the roof does matter:
  39 Hz with it, 22 without. The solver cannot yet pick those modes out of the
  body as built.
- **A flat floor makes a ladder frame worse here**, 44 to 14 Hz, having added nothing
  to its stiffness.
- **The pleated floor drums lower than the flat one.** Its pleats are free to
  move at each crossmember, where only the middle one is joined. That is an oversight
  in the shape, and the frequency solve is what showed it. With every other fold
  joined to the crossmembers it goes from 9.7 to 40.5 Hz.
- **A wrong answer was called trustworthy, and is fixed.** The first version started
  every search slightly below zero so that a free body could be solved. For a very
  thin sheet that offset swamped the answer: 35 to 40 times too high, with every
  check passing. Held structures now start at zero, and a free one is flagged when
  its frequency is too close to the offset.

## 2026-12-27: published sheet structures

Details in [`published_structures.md`](published_structures.md).

| Structure | Ours | Test |
|---|---|---|
| NACA riveted box, twist stiffness | 5.42e8 lbf-in² | 5.40e8 |
| NACA riveted box, first buckle | about 52,000 in-lbf, extrapolated | 40,800 |
| NACA post-stiffened box, first buckle | about 2.65e6 in-lbf, extrapolated | 2.47e6 |
| NACA stringer panels, sheet buckles | about 2.05e-4 strain, extrapolated | 3.3, 2.5 and 2.0e-4 |

- The first of these was within 0.4%, but leaving off one detail on the drawing
  moves it by 7%.
- A perfect-structure answer should be above the test. Both boxes are, by 28% for
  the thin one and 7% for the thick one. The stringer panel is not: three
  near-identical panels differed by 65% among themselves.
