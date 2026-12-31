<!-- Every source this code depends on, with an identifier that resolves.
     Written 2026-07-30. Rule: a citation that a reader cannot follow is not a
     citation. DOIs were checked against the CrossRef API (author + year +
     title returned), not against a search-result snippet. Paywalls are stated
     rather than hidden. -->

# References

Every formula in this repository traces to something here. Where a DOI exists it
is given and was **resolved against CrossRef** — the entry below matched on
author, year and title. Where a source is behind a paywall, the entry says so;
where no DOI exists, the entry says that too and gives an identifier that does
resolve (publisher page, ISBN, NTRS record, or a specific archive).

**Access key:** `open` = readable without payment or login · `paywalled` =
publisher charges · `library` = book, get it from a library or buy it.

---

## 1. The beam element

Implemented verbatim in `include/loadpath/beam_element.hpp`; the derivation
record with the section anchors the code uses is
[`formulation.md`](formulation.md).

| Source | Where it is used | Access |
|---|---|---|
| **Przemieniecki, J. S.** *Theory of Matrix Structural Analysis.* McGraw-Hill 1968; Dover reprint 1985, ISBN 0-486-64948-2, 468 pp. Space-beam element §5.6–5.8, **Eq. (5.34)**; transformations §11. [Dover product page](https://store.doverpublications.com/0486649482.html) | The 12×12 local stiffness matrix, term for term; the `T` block structure | library |
| **McGuire, W., Gallagher, R. H. & Ziemian, R. D.** *Matrix Structural Analysis*, 2nd ed., Wiley 2000 (printing ISBN 0-471-37651-5). Space-frame element §4.5–4.6, **Eq. (4.34)**; transformation §5.1–5.2, **Eq. (5.4)–(5.7)**; recovery §13 | The `By` sign convention in the x–z bending block; the `k_g = Tᵀ k T` congruence; member-end force recovery. The companion program MASTAN2 and a free PDF of the text are distributed from mastan2.com | library (free PDF from the authors' site) |
| **Cook, R. D., Malkus, D. S., Plesha, M. E. & Witt, R. J.** *Concepts and Applications of Finite Element Analysis*, 4th ed., Wiley 2002. Beam element §2.3–2.4; Timoshenko/shear §2.10 and Ch. 14; member orientation §7 | The Timoshenko `φ` shear parameter and the `(4+φ)/(1+φ)`, `(2−φ)/(1+φ)` scaled bending block | library |
| **Logan, D. L.** *A First Course in the Finite Element Method.* 2-D frame Ch. 5.1; grid/torsion Ch. 5.3; 3-D frame Ch. 5.5 | Cross-check on the axial and torsion blocks and the cantilever closed forms | library |
| **Timoshenko, S. P.** (1921). *On the correction for shear of the differential equation for transverse vibrations of prismatic bars.* Philosophical Magazine 41(245), 744–746. https://doi.org/10.1080/14786442108636264 | The origin of the shear-flexible beam the `φ` correction implements | paywalled |
| **Roark's Formulas for Stress and Strain** (Young & Budynas eds.), Table 8.1 (beams), Table 10.1 (torsion) | The closed forms `δ = PL³/3EI`, `φ = TL/GJ` asserted in `test_cantilever_bending` and `test_torsion` | library |

*Edition note carried from `formulation.md`: section and chapter anchors are
stable across editions; specific numbered equations should be confirmed against
the printing on your desk. The matrix content stands regardless of the label.*

## 2. Semi-rigid joints and static condensation

Implemented in `include/loadpath/joint_condensation.hpp`; contract in
[`joint_springs.md`](joint_springs.md).

| Source | Where it is used | Access |
|---|---|---|
| **Monforton, G. R. & Wu, T. S.** (1963). *Matrix Analysis of Semi-Rigidly Connected Frames.* J. Structural Division, ASCE **89**(ST6), 13–42. https://doi.org/10.1061/JSDEAG.0000997 | The end-fixity closed form used as the **test oracle** in `tests/test_joint_springs.cpp`; the condensed element agrees with it to 1e-12 wherever it applies | paywalled (ASCE) |
| **Guyan, R. J.** (1965). *Reduction of Stiffness and Mass Matrices.* AIAA Journal **3**(2), 380. https://doi.org/10.2514/3.2874 | Static condensation — the one-page note the `K_eff = k − k[:,P](k[P,P]+R)⁻¹k[P,:]` form is an instance of | paywalled (AIAA) |
| **Kassimali, A.** *Matrix Analysis of Structures*, 3rd ed., Cengage 2021. §7.1 "Member Releases", §9.3 "Condensation of DOF", §9.6 "Semirigid Connections" | The member-release and semi-rigid treatment this implementation follows | library |
| **Frye, M. J. & Morris, G. A.** (1975). *Analysis of Flexibly Connected Steel Frames.* Canadian J. Civil Engineering **2**(3), 280–291. https://doi.org/10.1139/l75-026 | Named in `joint_modeling_literature.md` as the route to a nonlinear moment-rotation curve; **not implemented** | paywalled |
| **Hsieh, S.-H. & Deierlein, G. G.** (1991). *Nonlinear analysis of three-dimensional steel frames with semi-rigid connections.* Computers & Structures **41**(5), 995–1009. https://doi.org/10.1016/0045-7949(91)90293-U | Background for the 3-D semi-rigid case; **not implemented** | paywalled |

## 3. Adhesive and fastener joint models

Used to populate the `weld_bond` rates in `include/loadpath/joint.hpp`. **None of
these produces a measured rate** — see [`joint_springs.md`](joint_springs.md)
§2.5.

| Source | Where it is used | Access |
|---|---|---|
| **Volkersen, O.** (1938). *Die Nietkraftverteilung in zugbeanspruchten Nietverbindungen mit konstanten Laschenquerschnitten.* Luftfahrtforschung **15**, 41–47 | The shear-lag parameter `ω = √(2Ga/(ta·E·t))` and the adhesive axial rate | **no DOI**; pre-war German journal, held in aeronautical library collections. The 1938 original was **not** directly consulted for this repository; its role is corroborated through many secondary citations. Treat the page range as unconfirmed |
| **Goland, M. & Reissner, E.** (1944). *The Stresses in Cemented Joints.* J. Applied Mechanics **11**(1), A17–A27. https://doi.org/10.1115/1.4009336 | The peel spring and the eccentric-load bending that make a lap joint rotationally compliant; the `βLo ≈ 11` edge-dominated caveat on the peel bound | paywalled (ASME) |
| **Winkler, E.** (1867). *Die Lehre von der Elasticität und Festigkeit.* Prague: H. Dominicus | The elastic-foundation modulus `Ea/ta` integrated over the bond patch to give the rotational rate | **no DOI**; 19th-century monograph, scanned copies in the Internet Archive and Google Books |
| **Huth, H.** (1986). *Influence of Fastener Flexibility on the Prediction of Load Transfer and Fatigue Life for Multiple-Row Joints.* In *Fatigue in Mechanically Fastened Composite and Metallic Joints*, ASTM STP 927, 221–250. https://doi.org/10.1520/STP29062S | The fastener compliance `C` and rate `k = 1/C` for the spot-weld and rivet components | paywalled (ASTM). **Known typo in the STP 927 printing**: an `n` appears where a `2` belongs in the third compliance term — take coefficients from Huth's 1984 LBF dissertation (FB-172, TU München) instead |
| **Hart-Smith, L. J.** (1973). *Adhesive-Bonded Single-Lap Joints*, NASA CR-112236; *…Double-Lap Joints*, CR-112235; *…Scarf and Stepped-Lap Joints*, CR-112237. NASA Langley | Elastic-plastic shear-lag; the load-dependent secant knockdown. **Not implemented** — this solver is linear | open (NASA NTRS) |
| **Campilho, R. D. S. G., Banea, M. D., Neto, J. A. B. P. & da Silva, L. F. M.** (2013). *Modelling adhesive joints with cohesive zone models: effect of the cohesive law shape…* Int. J. Adhesion and Adhesives **44**, 48–56. https://doi.org/10.1016/j.ijadhadh.2013.02.006 | The `E/t`, `G/t` elastic penalty stiffnesses that justify the area-integrated lumped rates. Damage and `Gc` are out of scope | paywalled |
| **Paroissien, E. et al.** (2007). *Analytical Two-Dimensional Model of a Hybrid (Bolted/Bonded) Single-Lap Joint.* J. Aircraft **44**(2), 573–582. https://doi.org/10.2514/1.24452 · (2017) *Simplified stress analysis of hybrid (bolted/bonded) joints.* Int. J. Adhesion and Adhesives **77**, 183–197. https://doi.org/10.1016/j.ijadhadh.2017.05.003 | The "joint as a macro-element assembled like any other element" architecture. **Not implemented**; named as the v3 route | paywalled |

## 4. Consistent nodal loads (distributed span loads)

Implemented in `include/loadpath/span_load.hpp`.

The element-consistent load vector for a uniform intensity `q` over a prismatic
two-node beam is

```
f = ∫ Nᵀ q dx = [ qL/2,  qL²/12,  qL/2,  −qL²/12 ]
```

work-conjugate to `[w, dw/dx, w, dw/dx]`; the moment terms change sign entering
this code's DOF ordering because `θ_y = −dw/dx` (`formulation.md` §2.2). For a
prismatic Euler-Bernoulli **or** Timoshenko element this makes the **nodal**
displacements exact rather than approximate, which is why the reference-case
results are trustworthy rather than mesh-dependent.

| Source | Where it is used | Access |
|---|---|---|
| **Cook, Malkus, Plesha & Witt**, 4th ed., §3.8 (consistent element nodal loads) and §2.4 | The `∫NᵀN` derivation and the fixed-end-force interpretation | library |
| **Zienkiewicz, O. C. & Taylor, R. L.** *The Finite Element Method*, 6th ed., Elsevier 2005, Vol. 1 Ch. 3 | The general work-equivalent-load statement the above is an instance of | library |
| Standard fixed-end-force tables (e.g. **Kassimali** 3rd ed., Appendix; **Roark's** Table 8.1) | The propped-cantilever row `[3qL/8, 0, 5qL/8, −qL²/8]` asserted in `tests/test_joint_springs.cpp` for a member with one end released | library |

## 5. The verification problems

Full licence analysis and the open/cited split:
[`validation_reference_cases.md`](validation_reference_cases.md). The problem
statements are **not** reproduced here.

| Reference set | The underlying published answer | Access |
|---|---|---|
| **Code_Aster** *Manuel de Validation* V3.01 (SSLL11, SSLL14, SSLL110) and V3.90.001 (F. Voldoire's 31-page hand derivation for SSLL14) | Analytical, printed in the note. SSLL11 also traces to **Rao, S. S.**, *The Finite Element Method in Engineering*, problem 5.1, and to AFNOR/VPCS fiche SSLL11/89 | **open** — documents GNU FDL, decks GPL v3; distributed from the Code_Aster GitLab and the EDF documentation site |
| **CSI** SAP2000 *Analysis Verification Examples* 1-008, 1-018 | Hand calculations by the unit-load method, **Cook, R. D. & Young, W. C.**, *Advanced Mechanics of Materials*, Macmillan 1985, **p. 244**. Acceptance bands from CSI's own `Methodology.pdf` (Exact / Acceptable ≤5 % on force, moment and displacement / ≤25 % against experiment) | served publicly by CSI without login; **licence could not be determined** — see the provenance table |
| **Ansys** Mechanical APDL *Verification Manual* VM217 | **Hoff, N. J.**, *The Analysis of Structures*, Wiley, New York, 1956, **pp. 115–119**: `β = (1/27)·ω·a³/(E·I_col)`, `M_max = (19/54)·ω·a²` | served publicly; footer states "proprietary and confidential" |
| **SOFiSTiK** *VERiFiCATiON Benchmarks* BE1 | A published truss example; SOFiSTiK's own reference deflection `δ₈ = 69.09 mm` | free to download; **reproduction forbidden** without written permission |
| **NASTRAN-95** demonstration problems | None — the paired `.out` is NASTRAN's own output, so agreement would be code-to-code | **open** (NASA Open Source Agreement v1.3); **not used** for exactly that reason |
| **Cast3M** case classification | The `VALID EXAC` / `VALID REFE` / `VERIF` reference-strength taxonomy used throughout this repository is Cast3M's, from its published classification document | free for teaching and public research only; the taxonomy is credited wherever used |

### Sheet element

| Source | Where it is used | Access |
|---|---|---|
| **Dvorkin, E. N. & Bathe, K. J.** (1984). *A continuum mechanics based four-node shell element for general non-linear analysis.* Engineering Computations **1**(1), 77-88. https://doi.org/10.1108/eb023562 | Transverse shear in `shell_element.hpp`. Not opened: implemented from the method as widely restated, so no equation numbers | paywalled |
| **Taylor, R. L., Beresford, P. J. & Wilson, E. L.** (1976). *A non-conforming element for stress analysis.* Int. J. Numer. Methods Eng. **10**, 1211-1219. https://doi.org/10.1002/nme.1620100602 | In-plane bending modes. Not opened, as above | paywalled |
| **Hughes, T. J. R. & Brezzi, F.** (1989). *On drilling degrees of freedom.* Comput. Methods Appl. Mech. Eng. **72**, 105-121. https://doi.org/10.1016/0045-7825(89)90124-2 | The drilling penalty. Not opened, as above | paywalled |
| **MacNeal, R. H. & Harder, R. L.** (1985). *A proposed standard set of problems to test finite element accuracy.* Finite Elements in Analysis and Design **1**(1), 3-20. https://doi.org/10.1016/0168-874X(85)90003-4 | Every problem in `tests/test_shell_element.cpp` (C) and its patch tests (Table 2). Read from excerpts of a third-party copy, with the answers checked against a second document that restates them | paywalled |

### Plate buckling

| Source | Where it is used | Access |
|---|---|---|
| **Gerard, G. & Becker, H.** (1957). *Handbook of Structural Stability, Part I: Buckling of Flat Plates.* NACA TN 3781. https://ntrs.nasa.gov/citations/19930084505 | Compression with shear, eq. (55), p. 38 | **open** |

The single-stress coefficients in `panel_buckling.hpp` (4, 5.34 + 4(b/a)², 23.9)
are the standard textbook ones. They are checked by the energy solution in
`tests/test_panel_buckling.cpp` rather than taken on a page reference: **could not
determine** the page each first appears on. The same goes for the coefficients in
`tests/test_buckling.cpp`: 9.32 and 14.64 for a square plate in shear, 2.0457 for a
fixed and pinned column, and 7.837 for a column under its own weight. The first
agrees with the energy solution; the rest were not checked against an opened source.

### Laminates

| Source | Where it is used | Access |
|---|---|---|
| **Nettles, A. T.** (1994). *Basic Mechanics of Laminated Composite Plates.* NASA RP-1351. https://ntrs.nasa.gov/citations/19950009349 | The 6 x 6 stiffness in `laminate.hpp`: eqs. (43) to (48), pp. 19 and 20 | **open** |
| **Whitney, J. M.** (1973). *Shear Correction Factors for Orthotropic Laminates Under Static Load.* J. Appl. Mech. **40**(1), 302-304. https://doi.org/10.1115/1.3422950 | The idea of shear stiffness from equilibrium. Not opened: derived here and checked by summing thin slices, so no equation number | paywalled |
| **Hashin, Z.** (1980). *Failure Criteria for Unidirectional Fiber Composites.* J. Appl. Mech. **47**(2), 329-334. https://doi.org/10.1115/1.3153664 | `layer_failure.hpp`: eqs. (24) to (27), p. 332. Seen in part only; checked against Table 1 of the next row | paywalled |
| **Dávila, C. G. & Camanho, P. P.** (2003). *Failure Criteria for FRP Laminates in Plane Stress.* NASA/TM-2003-212663. https://ntrs.nasa.gov/citations/20040001363 | The same four rules in one place, Table 1, and what they miss under pressure across the fibres | **open** |
| **Sinclair, J. H. & Chamis, C. C.** (1977). *Mechanical Behavior and Fracture Characteristics of Off-Axis Fiber Composites, 1: Experimental Investigation.* NASA TP-1081. https://ntrs.nasa.gov/citations/19780005195 | Strengths and breaking stresses in `tests/test_layer_failure.cpp`: Tables I and II, p. 13 | **open** |

Navier's plate solution in `tests/test_laminate.cpp` is derived in the test, not taken
from a page.

### Section properties

| Source | Where it is used | Access |
|---|---|---|
| **EN 10210-2:2006** *Hot finished structural hollow sections*, Annex A (formulas) and Table B.3 (p. 27) | Closed-cell `J` and torsion modulus in `section_shape.hpp`; the tube rows in `tests/test_section_shape.cpp`. Read from third-party copies, not a purchased one. The 2019 edition keeps the formulas (§A.3) | paywalled (CEN) |
| **Chen, G. & Howell, L. L.** (2018). *Symmetric Equations for Evaluating Maximum Torsion Stress of Rectangular Beams in Compliant Mechanisms.* Chinese Journal of Mechanical Engineering **31**, 14. Eqs. (1), (2) and (4). https://doi.org/10.1186/s10033-018-0214-9 | The solid-rectangle torsion series, which it credits to earlier texts | **open**, CC BY 4.0 |
| Solid-rectangle torsion coefficients k1, k2 | `tests/test_section_shape.cpp`. The standard table, usually credited to Timoshenko; read from *The Civil Engineering Handbook*, CRC Press 2003, Table 46.2. The original's page could not be determined; it was not opened | library |

### Published structures

Used by [`published_structures.md`](published_structures.md), with page and table
numbers there. NTRS marks the NASA and NACA reports "public use permitted".

| Source | Access |
|---|---|
| **Gronet, M. J., Davis, D. A., Kintis, D. H., Brillhart, R. D. & Atkins, E. M.** *Design, Analysis, and Testing of the Phase 1 CSI Evolutionary Model Erectable Truss.* NASA CR-4461 (LMSC/P024859), August 1992. https://ntrs.nasa.gov/citations/19920022856 | **open** |
| **Sutter, T. R., Wu, K. C., Riutort, K. T., Laufer, J. B. & Phelps, J. E.** *Structural Characterization of a First-Generation Articulated-Truss Joint for Space Crane Application.* NASA TM-4371, May 1992. https://ntrs.nasa.gov/citations/19920015962 | **open** |
| **Levy, S., McPherson, A. E. & Ramberg, W.** *Torsion Test of a Monocoque Box.* NACA TN 872, November 1942. https://ntrs.nasa.gov/citations/19930081651 | **open** |
| **Barrett, P. F. & Seide, P.** *An Experimental Determination of the Critical Bending Moment of a Box Beam Stiffened by Posts.* NACA TN 2414, July 1951. https://ntrs.nasa.gov/citations/19930082994 | **open** |
| **Levy, S., McPherson, A. E. & Ramberg, W.** *Effect of Rivet and Spot-Weld Spacing on the Strength of Axially Loaded Sheet-Stringer Panels of 24S-T Aluminum Alloy.* NACA TN 856, August 1942. https://ntrs.nasa.gov/citations/19930081577 | **open** |
| **Nemeth, M. P.** *Buckling and Postbuckling Behavior of Square Compression-Loaded Graphite-Epoxy Plates With Circular Cutouts.* NASA TP-3007, August 1990. https://ntrs.nasa.gov/citations/19900016761 | **open** |
| **Seide, P.** *Compressive Buckling of Flat Rectangular Metalite Type Sandwich Plates With Simply Supported Loaded Edges and Clamped Unloaded Edges.* NACA TN 2637, February 1952. https://ntrs.nasa.gov/citations/19930083504. Its tests are the Forest Products Laboratory's Report 1525-B, not consulted | **open** |
| **Yen, K. T., Gunturkun, S. & Pohle, F. V.** *Deflections of a Simply Supported Rectangular Sandwich Plate Subjected to Transverse Loads.* NACA TN 2581, December 1951. https://ntrs.nasa.gov/citations/19930083347. Its tests are the Forest Products Laboratory's Report 1583-A, not consulted | **open** |
| **McPherson, A. E., Goldenberg, D. & Zibritosky, G.** *Torsion Test to Failure of a Monocoque Box.* NACA TN 953, October 1944. https://ntrs.nasa.gov/citations/19930081727 | **open** |
| **Vieira & Silva.** *Elastoplastic analysis of reinforced concrete space frames using the uniaxial and biaxial bending method.* Acta Scientiarum. Technology **45**, e60188. https://doi.org/10.4025/actascitechnol.v45i1.60188. It attributes its frames to Harrison and to Gere & Weaver; neither original was consulted | **open**, CC BY 4.0 |

## 6. The independent oracle

| Source | Where it is used | Access |
|---|---|---|
| **PyNite** (PyNiteFEA) 3.0.0, D. Craig Brinck, MIT licence. https://pypi.org/project/PyNiteFEA/ · https://github.com/JWock82/Pynite | The cross-check in [`validation.md`](validation.md): the production solver driven two ways against an independently-authored 3-D frame library, worst relative difference 7.27e-12 | **open**, `pip install PyNiteFEA` |

**Read the independence caveat in `validation.md` before quoting that number.**
PyNite's local element matrix is the *same* 12×12 Euler-Bernoulli beam-column —
for a linear-elastic prismatic beam there is essentially one correct element. The
cross-check independently corroborates assembly, the direction-cosine transform,
DOF mapping, boundary-condition partitioning, force recovery and sign handling.
It does **not** independently corroborate the beam theory.

## 7. Numerical methods

| Source | Where it is used | Access |
|---|---|---|
| **Golub, G. H. & Van Loan, C. F.** *Matrix Computations*, 4th ed., Johns Hopkins 2013. §4.1 (LDLᵀ), §8.5.2 (cyclic Jacobi) | `linalg.hpp`'s factorisation; `eigensolver.hpp`'s Jacobi sweep, and the reason Jacobi is used rather than tridiagonalise-then-QR — it keeps *relative* accuracy on the smallest eigenvalues, which are precisely the null-space modes the diagnostics hunt | library |
| **Bathe, K.-J.** *Finite Element Procedures*, Prentice-Hall 1996. §11.3.3 | Same choice, from the finite-element side | library |
| MSC Nastran / Femap practice: MAXRATIO ≈ 1e7, strain-energy residual ε ≈ 1e-6 | The two dimensionless anchors in `diagnostics.hpp`; every other threshold is a multiple of the computed `max|Kᵢᵢ|`, never an absolute literal | vendor documentation, free to read |

## 8. Automotive joint-stiffness context

These inform [`joint_modeling_literature.md`](joint_modeling_literature.md) and
the 60–70 % band quoted in
[`joint_stiffness_payoff.md`](joint_stiffness_payoff.md). **None is implemented.**

| Source | Access |
|---|---|
| **Chang, D. C.** (1974). *Effects of Flexible Connections on Body Structural Response.* SAE 740041. https://doi.org/10.4271/740041 — the origin of the ~60–70 % rigid-joint over-stiffness figure | paywalled (SAE) |
| **Lee, K. & Nikolaidis, E.** (1992). *A two-dimensional model for joints in vehicle structures.* Computers & Structures **45**(4), 775–784. https://doi.org/10.1016/0045-7949(92)90495-l · *Identification of flexible joints in vehicle structures.* AIAA J. **30**(2). https://doi.org/10.2514/3.10942 — the identify-a-spring-from-the-static-response recipe | paywalled |
| **Johnson, N. L. & Kardomateas, G. A.** (1988). *Structural Adhesive Joints for Application to a Composite Space Frame — Analysis and Testing.* SAE 880892. https://doi.org/10.4271/880892 — bonded joints reduced to a single direction-dependent rotational stiffness, obtained three consistent ways; reported 2–5× anisotropy | paywalled (SAE) |
| **Komatsu, K. et al.** (1991). *Application of All Aluminum Automotive Body for HONDA NSX.* SAE 910548. https://doi.org/10.4271/910548 — the contrasting "stiffen the junction directly in detailed shell FE" idiom | paywalled (SAE) |
| **Mundo, D., Hadjit, R., Donders, S., Brughmans, M., Mas, P. & Desmet, W.** (2009). *Simplified modelling of joints and beam-like structures for BIW optimization in a concept phase of the vehicle design process.* Finite Elements in Analysis and Design **45**(6–7), 456–462. https://doi.org/10.1016/j.finel.2008.12.003 — condensing a detailed joint FE into a reduced joint stiffness matrix | paywalled |
| **Loureiro, A., Lopez, M., Reinosa, J. M., Gutierrez, R. & Bayo, E.** (2019). *Metamodelling of stiffness matrices for 2D welded asymmetric steel joints.* J. Constructional Steel Research **162**, 105703. https://doi.org/10.1016/j.jcsr.2019.105703 — the full coupled condensed joint block that §1.4's `block` form takes as input | paywalled |

## 9. Other solvers named in this repository

| Project | Licence | Note |
|---|---|---|
| **Frame3DD** (H. P. Gavin, Duke) — https://github.com/hpgavin/frame3dd | GNU GPL v3 or later | Its `examples/` directory holds **62 files**, of which **17 are `.3dd` input decks** with matching CSV variants and 10 reference `.out` outputs. A count of "62 examples" would be wrong: 62 is the file count. `tools/frame3dd_compare.py` runs against a local build (checked at commit `58d66510c120785dcf0ea1ffe67d2eccd545c348`); see `validation.md` |
| **PyNite** — https://github.com/JWock82/Pynite | MIT | Already this repository's oracle; see §6 and `tools/pynite_compare.py` |
| **CalculiX** via **FreeCAD** | GPL | FreeCAD's own solver documentation, listing what its internal fcFEM solver was written to overcome, says verbatim: *"Improved beam and shell elements, as CalculiX's beam elements seem to give wrong results"* ([FreeCAD wiki, FEM Solver, fcFEM section](https://wiki.freecad.org/FEM_Solver)). FreeCAD's meshing guidance adds that CalculiX's beam, shell, plane and axisymmetric elements *"are not true elements of this kind (they don't use the classic element formulations known from literature and other software) — they are internally expanded to solids."* **The obvious hobbyist route to a second opinion on 1-D beam work is therefore questionable**, and this is published here so nobody spends a weekend finding it out |

---

## What could not be determined

Stated rather than quietly omitted:

- **Volkersen 1938** — the original was not consulted. The formula's role is
  corroborated by many secondary sources; the page range 41–47 is repeated
  across those sources but was not verified against the journal.
- **CSI's licence terms** — Problem 1-001 was scanned in full for
  `copyright|reserved|reproduc|permission|CSI|Computers and Structures` with
  zero hits, and `Methodology.pdf` states no terms. The documents are served
  publicly without login. That is the whole evidence; it does not amount to a
  grant, and nothing is redistributed.
- **Ansys's VM217 rotation discrepancy** — the published rotation is 9.3 % above
  Hoff's closed form and cannot be reconciled with Ansys's own published moment
  by any consistent beam solution of that frame (the argument is in
  `validation_reference_cases.md`). The deck reads the rotation from a
  hard-coded node number. **What node 48 is could not be confirmed without
  running APDL, and is not claimed.**
- **Roark's and Logan's editions** — the closed forms asserted in the tests are
  stable across editions, and the table/chapter anchors given above were taken
  from the derivation record rather than re-checked against a specific printing.
