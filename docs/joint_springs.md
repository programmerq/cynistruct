<!-- The member-end joint-spring contract: what the six rates mean, how the
     shipped `weld_bond` example is computed, and which parts of it are
     engineering defaults rather than measurements. Written 2026-07-30 because
     joint.hpp, joints.yaml and test_joint_springs.cpp all cited a spec file
     that was never committed; this document is that spec, reconstructed from
     the code it governs and re-cited. Section anchors §1-§4 are the ones the
     source comments use. -->

# Member-end joint springs

A member end may carry six linear springs, one per local degree of freedom,
between the node and the beam. This document defines what they mean (§1), how
the one shipped worked example populates them (§2), the units and sign contract
(§3), and the checks that pin it (§4).

**None of the rates below is a measured joint property.** They are engineering
defaults of the right order and the right degree of freedom, computed from
published formulas for an ordinary weld-bonded sheet flange. Read §2.5 before
quoting a number.

## §1 The model

### §1.1 The six rates

At each end, per local DOF: `ka` axial, `ksy`/`ksz` shear translation,
`krx` torsion, `kry`/`krz` bending rotation. Ends are independent.

### §1.2 Condensation

A sprung end is `node — spring — beam`. Taking the spring extension `D` (beam
DOF minus node DOF) as the extra unknown and eliminating it by making the
element's potential energy stationary:

```
K_eff = k - k[:,P] (k[P,P] + R)^-1 k[P,:]
f_eff = f - k[:,P] (k[P,P] + R)^-1 f[P]
```

`P` are the sprung local DOFs and `R = diag(rates)`. This is exact algebra — the
same element in different unknowns, not an approximation. `f_eff` is the
**modified fixed-end force vector**: what a distributed load on a semi-rigid
member actually delivers to its nodes. Static condensation in this sense is
Guyan's [Guyan 1965]; the semi-rigid frame element it produces is Monforton &
Wu's [Monforton & Wu 1963]. Implementation:
`include/loadpath/joint_condensation.hpp`.

Choosing the spring extension rather than the beam DOF as the unknown matters
numerically: the spring correction is a term that shrinks toward zero as the
rate grows, so a very stiff spring costs a small *relative* error. Carrying the
beam DOF instead puts the large rate on the diagonal being inverted and recovers
the stiff answer by cancelling two nearly equal large numbers — measured at
`kr/(3EI/L) = 3.2e9`, that form returned a deflection 1.3e-9 *below* rigid, four
times the true residual with the sign of the physical effect reversed.

### §1.3 Rigid is the absence of a spring, never a large number

A rigid DOF is `std::nullopt` and contributes no unknown. An all-rigid joint
returns the base 12×12 element and the base load vector **byte for byte**. A
rate of exactly `0` is a full release (a hinge) and needs no special case. The
same DOF released at both ends makes `k[P,P]` singular and throws from the
`LDL^T` pivot guard rather than returning a number.

### §1.4 Coupled joint compliance

The six scalar rates are diagonal in the **element local frame**: the spring
principal axes coincide with the beam principal axes, so they never couple one
local DOF to another. A joint whose compliance does — the dense 6×6 block a
condensed detailed joint model produces — is written per end as `block`, six
rows of six over `[ux uy uz rx ry rz]` in the same local frame and units:

```yaml
joint: {end1: {block: [[...], [...], [...], [...], [...], [...]]}}
```

A block springs all six DOFs of its end, so it cannot sit beside the scalar
rates, and it must be symmetric and positive semi-definite (judged on the block
scaled to a unit diagonal, since its entries mix N/mm and N·mm/rad); anything
else is refused. The condensation of §1.2 needs no change for it: the energy
argument holds for any symmetric spring matrix, and `tests/test_joint_block.cpp`
checks the result against the other choice of unknown (the beam's own end DOFs
in an augmented system) to 1e-9. Where the block's numbers come from is the
caller's problem: no shipped joint class carries one, and the `weld_bond` rates
of §2 stay diagonal.

### §1.7 (historical) The two refusals that are gone

The first implementation applied the Monforton–Wu end-fixity factor block by
block. That form is Euler-Bernoulli and has no translational-spring term, so it
had to refuse a rotational spring on a shear-flexible member, and any finite
shear-translation spring. The condensation of §1.2 carries whatever the base
element is, Timoshenko included, and treats a translation spring exactly like a
rotation spring. Both refusals were lifted on 2026-07-29. Monforton–Wu survives
as the **oracle** in `tests/test_joint_springs.cpp`: the two agree to 1e-12
across a sweep of end-fixity factors wherever the closed form applies.

## §2 Populating the rates: the `weld_bond` worked example

Weld-bonding is a standard sheet-metal joining process — a structural epoxy
bondline laid down **in parallel with** resistance spot welds across the same
flange. It is the shipped example because it exercises the parallel
decomposition: the adhesive dominates the rotational rates, the fasteners
contribute a visible minority of the axial rate, and the two are separable.

Springs in parallel add:

```
k_joint,DOF = k_adhesive,DOF + k_fastener,DOF          (§2.3)
```

### §2.1a Adhesive shear (drives `ka`)

Volkersen's shear-lag idealisation treats the adhesive as a continuous bed of
shear springs of stiffness `Ga/ta` per unit bond area, each adherend a 1-D bar
[Volkersen 1938]. The shear-lag parameter is

```
omega = sqrt( 2*Ga / (ta*E*t) )                        [1/mm]
```

and the rate used is an engineering **secant**:

```
k_adhesive,axial = (Ga*b/ta) * (2/omega) * tanh(omega*Lo/2)
```

This reproduces the uniform-shear bound as `omega*Lo -> 0` and saturates as
`omega*Lo -> inf`. **It is not a derived Volkersen closed form** — it is a
smooth interpolation between the two limits with the right decay length, and it
is tagged `[COUPON-TEST-REQUIRED]` for that reason.

### §2.1b Adhesive peel/rotation (drives `kry`, `krz`)

Treat the bondline as a Winkler foundation of modulus `Ea/ta` over the bond
patch and integrate the second moment of the patch about the bending axis
[Winkler 1867; the peel spring and the eccentric-load bending it carries are
Goland & Reissner 1944]:

```
k_adhesive,rot = (Ea/ta) * I_bond
I_bond = b*Lo^3/12   about the axis perpendicular to the load  (-> krz)
I_bond = Lo*b^3/12   about the other bending axis              (-> kry)
```

**This is a rigid-flange upper bound.** At the shipped parameters
`beta*Lo ~= 11`, so the joint is edge-dominated in the Goland–Reissner sense and
the `L^3/12` form overstates the true rate. Tagged `[COUPON-TEST-REQUIRED]`.

### §2.1c Adhesive torsion (drives `krx`)

The patch resists twist about the member axis as a distributed shear field:

```
k_adhesive,torsion = (Ga/ta) * J_bond,  J_bond = b*Lo*(b^2 + Lo^2)/12
```

### §2.2 Fastener shear (the weld/rivet share of `ka`)

Huth's semi-empirical fastener compliance combines plate bearing, fastener shear
and fastener bending into one experimentally-anchored number
[Huth 1986]; the spring rate is `k = 1/C`:

```
C = ((t1+t2)/(2d))^a * (b_H/n) * [ 1/(t1*E1) + 1/(n*t2*E2)
                                 + 1/(2*t1*Ef) + 1/(2*n*t2*Ef) ]
```

with the riveted metallic constants `a = 2/5`, `b_H = 2.2`, `n` shear planes.

Two caveats, both load-bearing:

1. **Model form, not just constants.** Huth models a discrete pin bearing
   against a clearance hole. A resistance spot weld is a *fused nugget* — no
   pin, no hole. Whether the Huth form applies at all to a fused nugget is
   exactly what a coupon must answer. (For a true rivet it does apply, which is
   why `rivet_only` in `data/joints.yaml` carries higher confidence on `ka` than
   `spot_weld_only` does.)
2. **A single fastener contributes exactly zero rotational stiffness.** The
   fastener rotational term is `sum_i k_i * x_i^2` over the pattern; at the
   one-weld representative cell `x_1 = 0`, so the term vanishes. The rotational
   rates of `weld_bond` are therefore the adhesive's alone. A nonzero fastener
   rotational rate needs a **multi-fastener pattern with lever arms**, and
   `data/joints.yaml` leaves those entries `null` rather than inventing one.
   Known typo warning: the ASTM STP 927 printing of Huth's third compliance term
   has an `n` where a `2` belongs — take coefficients from the 1984 LBF
   dissertation, not the STP summary.

### §2.4 The representative flange and the resulting rates

2 mm 5754-O aluminium sheet, structural-epoxy bondline, resistance spot welds at
35 mm pitch (one weld per cell). Square flange, so `b == Lo` and `kry == krz`.

| Parameter | Value |
|---|---|
| adherend modulus `E` | 70 000 MPa |
| sheet thickness `t` | 2.0 mm |
| adhesive shear modulus `Ga` | 900 MPa |
| adhesive peel modulus `Ea` | 2500 MPa |
| bondline thickness `ta` | 0.25 mm |
| flange width `b` / overlap `Lo` | 25 mm / 25 mm |
| nugget diameter `d` | 5.5 mm (`d ~ 4*sqrt(t)`) |

| Class | `ka` [N/mm] | `krx` [N·mm/rad] | `kry` = `krz` [N·mm/rad] |
|---|---|---|---|
| `adhesive_only` | 788 268 | 2.34375e8 | 3.25521e8 |
| `spot_weld_only` | 31 792 | `null` (pattern needed) | `null` (pattern needed) |
| `rivet_only` (d = 4.8 mm) | 30 107 | `null` | `null` |
| **`weld_bond`** (parallel sum) | **820 060** | **2.34375e8** | **3.25521e8** |

The fastener share of `ka` is ~4 %: the bondline carries the load, the welds add
a discrete redundant path.

`ksy`/`ksz` are left **rigid** for this class, not because the solver cannot
carry a shear spring — it can, and CSI 1-008 uses one — but because comparing an
adhesive shear rate of this magnitude against the demo frame's own member
stiffness `12EI/L^3` puts the joint about **600× stiffer than the member**, i.e.
effectively rigid. There is no sourced rate for a finite one, so the class does
not invent one.

### §2.5 What these numbers are worth

`[source-derived]` means the formula and its inputs are traceable to the cited
reference. `[COUPON-TEST-REQUIRED]` means the value is a defensible default of
the right order and DOF **and nothing more**. In `weld_bond`, every rate is
`[COUPON-TEST-REQUIRED]`. The honest use of this class is comparative — how much
softer than rigid, in which direction, by what mechanism — not absolute.

`docs/joint_stiffness_payoff.md` reports what that comparison produces and why
the ~20 % softening it yields sits below the 60–70 % that the automotive
literature reports for rigid-joint idealisation error [Chang 1974].

## §3 Units and signs

| Quantity | Unit |
|---|---|
| `ka`, `ksy`, `ksz` | N/mm |
| `krx`, `kry`, `krz` | N·mm/rad |
| rotations | radian |

Local DOF order is the beam contract's: `[ux uy uz tx ty tz]` per node
(`docs/formulation.md` §1.3). End 1 is the member's `from` node, end 2 its `to`
node.

## §4 What pins this

`tests/test_joint_springs.cpp`:

- **Rigid-limit byte-identity** — an all-rigid joint returns the input matrix
  and load vector unchanged.
- **Monforton–Wu oracle** — the condensed element agrees with the published
  end-fixity closed form to 1e-12 across a sweep of fixity factors, wherever
  that form applies (Euler-Bernoulli, rotational springs only).
- **The stiff-spring residual law** — a finite spring must deflect *more* than
  rigid by exactly `3EI/(L*kr)`. Asserted across three decades of rate: 3.15e-10
  at `kr/(3EI/L) = 3.2e9`, tracking to 3.15e-13 at 3.2e12. This is the assertion
  that caught the beam-DOF formulation returning the wrong sign.
- **Modified fixed-end forces** — release the rotation at end 1 and apply a
  uniform `q`: `f_eff` comes out `[3qL/8, 0, 5qL/8, -qL^2/8]`, the textbook
  propped-cantilever row, with no special case for the release in the code.
- **Against an outside reference** — CSI verification example 1-008 puts a
  moment spring, a shear spring and shear deformation in one model and publishes
  each of the four contributions separately. All four reproduce
  (`docs/validation_reference_cases.md`).

`tests/test_joint_library.cpp` checks that the rates in `data/joints.yaml` and
the built-in formulas in `joint.hpp` agree, so the table in §2.4 cannot drift
from the code.

## References

Full entries, with DOIs where they exist, in [`references.md`](references.md).

- Volkersen, O. (1938). *Die Nietkraftverteilung in zugbeanspruchten
  Nietverbindungen mit konstanten Laschenquerschnitten.* Luftfahrtforschung 15,
  41–47.
- Goland, M. & Reissner, E. (1944). *The Stresses in Cemented Joints.* J. Appl.
  Mech. 11(1), A17–A27. https://doi.org/10.1115/1.4009336
- Winkler, E. (1867). *Die Lehre von der Elasticität und Festigkeit.* Prague:
  Dominicus.
- Huth, H. (1986). *Influence of Fastener Flexibility on the Prediction of Load
  Transfer and Fatigue Life for Multiple-Row Joints.* ASTM STP 927, 221–250.
- Monforton, G. R. & Wu, T. S. (1963). *Matrix Analysis of Semi-Rigidly
  Connected Frames.* J. Struct. Div. ASCE 89(ST6), 13–42.
  https://doi.org/10.1061/JSDEAG.0000997
- Guyan, R. J. (1965). *Reduction of Stiffness and Mass Matrices.* AIAA J. 3(2),
  380. https://doi.org/10.2514/3.2874
- Chang, D. C. (1974). *Effects of Flexible Connections on Body Structural
  Response.* SAE 740041. https://doi.org/10.4271/740041
