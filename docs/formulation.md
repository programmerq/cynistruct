<!-- @design 2026-07-20 — the LOCKED formulation contract the beam element
     (loadpath/include/loadpath/beam_element.hpp) implements verbatim, imported
     into the repo as the citable derivation record. Section anchors (§1-§7) in
     the source code refer to this document. Do not edit the math; a correction
     is a reviewed change to both this spec and the code + the closed-form test
     that pins it (see docs/validation.md). -->

# LOCKED SPEC: 3D 2-Node Euler-Bernoulli / Timoshenko Beam Element for a Direct-Stiffness C++ Solver

**Status:** Implementation contract — the C++ implementer follows this verbatim. Every load-bearing sign and index is stated explicitly and cross-checked against a primary reference. The 12x12 stiffness matrix is provided as an explicit, copy-pasteable list of 0-indexed `(row,col)=value` assignments.

**Reviewer-forced corrections applied (see change log at end):** §4.2 false-equivalence removed and replaced with the Gram-Schmidt projection form (Review 1); §5 member-end-force interpretation sign corrected — `f_local = k*d` is forces the joints exert **on** the element (Review 2); §5 equilibrium-scope wording fixed; §6 `6EI/L^2` dimensional prose de-garbled; §7 vertical-member test redesigned around the true threshold; §2.4 moment-sign prose softened to "consistent with the chosen convention" (both reviews). The 12x12 matrix itself was confirmed correct term-for-term by Review 1 and is unchanged.

**Primary references (abbreviations used throughout):**
- **[P]** Przemieniecki, *Theory of Matrix Structural Analysis*, McGraw-Hill 1968 (Dover 1985). Space-beam element §5.6-5.8, Eq. (5.34); transformations §11.
- **[MGZ]** McGuire, Gallagher & Ziemian, *Matrix Structural Analysis*, 2nd ed., Wiley 2000. Space-frame element §4.5-4.6, Eq. (4.34); transformation §5.1-5.2, Eq. (5.4)-(5.7); recovery §13.
- **[Cook]** Cook, Malkus, Plesha & Witt, *Concepts and Applications of Finite Element Analysis*, 4th ed., Wiley 2002. Beam element §2.3-2.4; Timoshenko/shear §2.10, §14; member orientation §7.
- **[Logan]** Logan, *A First Course in the Finite Element Method*. 2D frame Ch. 5.1; grid/torsion Ch. 5.3; 3D frame Ch. 5.5.

*Equation-number note:* section/chapter anchors are stable across editions; specific numbered equations (P 5.34, MGZ 4.34, Cook 2.10-x) should be confirmed against the on-hand printing during implementation — the matrix content stands regardless of the label.

---

## 1. DOF ordering, axis convention, section-property association

### 1.1 Local axis triad
- **Local x** — the member axis, directed **from node i to node j**: `e_x = (X_j - X_i)/L`, `L = ||X_j - X_i||`. [MGZ §5.1; P §11]
- **Local y, local z** — the two cross-section principal bending axes; with `e_x` they form a **right-handed orthonormal triad**: `e_x x e_y = e_z`, `e_y = e_z x e_x`, `e_z = e_x x e_y`. Orientation about the axis is fixed by the roll/reference vector of §4.

### 1.2 Per-node DOF (6 per node, local coordinates)
```
[ u_x , u_y , u_z , theta_x , theta_y , theta_z ]
```
- `u_x` axial; `u_y`/`u_z` transverse along local y/z.
- `theta_x` twist about the beam axis (torsion); `theta_y` rotation about local y; `theta_z` rotation about local z.

### 1.3 The 12-DOF local element vector — THE canonical order (0-indexed)
```
d_local = [ u1x, u1y, u1z, t1x, t1y, t1z,   u2x, u2y, u2z, t2x, t2y, t2z ]^T
   index:    0    1    2    3    4    5       6    7    8    9   10   11
```
Node i = indices 0-5, node j = indices 6-11. `f_local` uses the identical ordering (work-conjugate: `f_local . d_local` = work). [P Eq. (5.34); MGZ Eq. (4.34)]

### 1.4 Section-property -> DOF association (the #1 error source)

| Property | Physical role | Local DOFs it drives |
|---|---|---|
| `A` | axial stiffness `EA/L` | `u_x` (idx 0, 6) |
| `J` | St-Venant torsion, `GJ/L` about local x | `theta_x` (idx 3, 9) |
| **`Iz`** | 2nd moment about **local z**; governs bending in the **x-y plane** -> `u_y`, `theta_z` | idx 1,5 / 7,11 |
| **`Iy`** | 2nd moment about **local y**; governs bending in the **x-z plane** -> `u_z`, `theta_y` | idx 2,4 / 8,10 |

**Rule to burn in:** *the transverse deflection axis and the bending-inertia axis are perpendicular.* Deflection in **y** bends the section about **z**, so it uses **`Iz`**. Deflection in **z** bends about **y**, so it uses **`Iy`**. This is `Iz <-> (u_y, theta_z)` and `Iy <-> (u_z, theta_y)`. [MGZ §4.5; Cook §2.3] Getting this backwards is the classic Iy/Iz swap (§7 test 2). *Confirmed correct by both reviews via first principles.*

---

## 2. The 12x12 local elastic stiffness matrix `k_local`

Symmetric (`k = k^T`), built from four uncoupled mechanisms in the local frame: axial, torsion, bending in x-y, bending in x-z. All other entries are exactly 0 (prismatic member, principal axes, coincident shear-center/centroid). [P Eq. (5.34); MGZ Eq. (4.34)]

Recurring bending groups (Euler-Bernoulli; Timoshenko-scaled forms in §3):
```
Az = 12*E*Iz / L^3    Bz = 6*E*Iz / L^2    Cz = 4*E*Iz / L    Dz = 2*E*Iz / L    (x-y plane, Iz)
Ay = 12*E*Iy / L^3    By = 6*E*Iy / L^2    Cy = 4*E*Iy / L    Dy = 2*E*Iy / L    (x-z plane, Iy)
```

### 2.1 EXPLICIT 12x12 ASSIGNMENT LIST (0-indexed, copy-pasteable)

Initialize `k_local` to all zeros, then assign exactly these 40 nonzero entries. Both the upper entry and its symmetric mirror are written out so there is no ambiguity — do NOT rely on an implicit "fill lower from upper" unless you also verify symmetry (§7 test 1).

```
// --- Axial (idx 0, 6) ---  [P §5.6; Logan §3]
k(0,0)   =  EA_L;    k(0,6)   = -EA_L;
k(6,0)   = -EA_L;    k(6,6)   =  EA_L;

// --- Torsion (idx 3, 9) ---  [Logan §5.3; P §5.7]
k(3,3)   =  GJ_L;    k(3,9)   = -GJ_L;
k(9,3)   = -GJ_L;    k(9,9)   =  GJ_L;

// --- Bending in x-y plane, Iz, DOFs u_y(1,7)/theta_z(5,11) ---  [Logan §5.1; Cook §2.3]
k(1,1)   =  Az;      k(1,5)   =  Bz;      k(1,7)   = -Az;      k(1,11)  =  Bz;
k(5,1)   =  Bz;      k(5,5)   =  Cz;      k(5,7)   = -Bz;      k(5,11)  =  Dz;
k(7,1)   = -Az;      k(7,5)   = -Bz;      k(7,7)   =  Az;      k(7,11)  = -Bz;
k(11,1)  =  Bz;      k(11,5)  =  Dz;      k(11,7)  = -Bz;      k(11,11) =  Cz;

// --- Bending in x-z plane, Iy, DOFs u_z(2,8)/theta_y(4,10) ---  SIGN FLIP on all By terms
//     [MGZ Eq. (4.34); P Eq. (5.34); Cook §2.4]
k(2,2)   =  Ay;      k(2,4)   = -By;      k(2,8)   = -Ay;      k(2,10)  = -By;
k(4,2)   = -By;      k(4,4)   =  Cy;      k(4,8)   =  By;      k(4,10)  =  Dy;
k(8,2)   = -Ay;      k(8,4)   =  By;      k(8,8)   =  Ay;      k(8,10)  =  By;
k(10,2)  = -By;      k(10,4)  =  Dy;      k(10,8)  =  By;      k(10,10) =  Cy;
```

where `EA_L = E*A/L` and `GJ_L = G*J/L`.

### 2.2 Why the x-z coupling sign is opposite (the `By` flip)
Every `6*E*Iy/L^2` (`By`) coupling term carries the **opposite** sign to its `6*E*Iz/L^2` (`Bz`) counterpart, while the `12*E*Iy/L^3` (`Ay`), `4*E*Iy/L` (`Cy`), and `2*E*Iy/L` (`Dy`) terms keep the **same** signs as the x-y plane. This is forced by the right-handed triad and the small-rotation kinematics:
```
theta_z = + du_y/dx      (x-y plane)
theta_y = - du_z/dx      (x-z plane)   <- the sign source
```
The minus in `theta_y = -du_z/dx` flips exactly the terms that couple a **translation** (`u_z`) to a **rotation** (`theta_y`) — i.e. all `By` entries — and nothing else. The associated moment relations `M_y = -E*Iy*u_z''` and `M_z = +E*Iz*u_y''` are stated **relative to this chosen right-handed convention** (they are convention-relative, not absolute; the convention here is fixed and self-consistent, and reproduces the published matrix). [MGZ §4.5-4.6; P Eq. (5.34); Cook §2.4]

**This flip is not optional.** Verify the assembled x-z 4x4 (rows/cols 2,4,8,10) entry-by-entry against the reference, not against intuition. Review 1 confirmed every `By` sign term-for-term against the canonical space-frame matrix (Przemieniecki §5.6-5.8 / Weaver-Gere / MGZ Ch. 4): CONFIRMED CORRECT.

### 2.3 Nonzero count / uncoupling
40 nonzeros total (4 axial + 4 torsion + 16 x-y + 16 x-z). Axial, torsion, and the two bending planes are mutually uncoupled: axial/torsion rows must be exactly zero in all bending columns and vice-versa (§7 bonus guard).

---

## 3. Optional Timoshenko shear correction

Scale **only the bending blocks** by per-plane shear parameters. Axial and torsion blocks are **never** scaled. [Cook §2.10; MGZ §4.6; P §5.9]
```
phi_y = 12*E*Iz / (G * As_y * L^2)     (x-y bending block, the Iz block)
phi_z = 12*E*Iy / (G * As_z * L^2)     (x-z bending block, the Iy block)
```
- `As_y` = effective shear area for shear **along local y** = `A * kappa_y` (kappa_y = shear coefficient, e.g. 5/6 rectangle, ~A_web/A for I-sections).
- `As_z` = effective shear area for shear along local z, analogously.

**Index pairing (mirrors §1.4):** `phi_y` uses `Iz` and `As_y` (x-y plane); `phi_z` uses `Iy` and `As_z` (x-z plane). Keep the `phi` subscript tied to the **shear direction**, consistent with `As_y`/`As_z`. *Confirmed correctly bound by Review 1.*

The four groups become (x-y plane shown; x-z is identical with `Iz->Iy`, `phi_y->phi_z`, and the §2.2 `By` sign flip preserved):
```
Az -> 12*E*Iz / [ (1+phi_y) * L^3 ]
Bz ->  6*E*Iz / [ (1+phi_y) * L^2 ]
Cz -> (4+phi_y)*E*Iz / [ (1+phi_y) * L ]
Dz -> (2-phi_y)*E*Iz / [ (1+phi_y) * L ]
```
Full x-y bending submatrix, sub-order `[u_y, theta_z]` per node:
```
k_bend_xy = (E*Iz) / ((1+phi_y)*L^3) *
  [  12          6L            -12           6L         ]
  [  6L      (4+phi_y)L^2      -6L       (2-phi_y)L^2   ]
  [ -12         -6L             12          -6L         ]
  [  6L      (2-phi_y)L^2      -6L       (4+phi_y)L^2   ]
```

**Euler-Bernoulli recovery:** set `phi_y = phi_z = 0` (equivalently `As -> infinity`). Then `(4+phi)->4`, `(2-phi)->2`, `(1+phi)->1`, and §2.1 is recovered exactly. The solver treats `As_y = As_z = 0` (or a "shear off" flag) as the sentinel for `phi = 0`. [Cook §2.10; P §5.9]

---

## 4. Direction cosines: 3x3 `R`, roll vector, vertical handling, 12x12 `T`

### 4.1 `R` maps global -> local
`R` is the 3x3 matrix whose **rows** are the local basis unit vectors in global coordinates [MGZ §5.1 Eq. (5.4); P §11]:
```
      | e_x^T |     | l_x  m_x  n_x |
R  =  | e_y^T |  =  | l_y  m_y  n_y |
      | e_z^T |     | l_z  m_z  n_z |
```
so `v_local = R * v_global`, and (R orthonormal) `v_global = R^T * v_local`. *Confirmed correct by Review 2.*

### 4.2 Building the triad from end coords + roll reference (CORRECTED)
1. `e_x = (X_j - X_i)/L`, `L = ||X_j - X_i||`. Guard `L > 0` (zero-length member -> error).
2. Choose a **reference vector** `v_ref` not parallel to `e_x`:
   - If the user supplies a roll/orientation vector (a vector whose projection onto the plane perpendicular to `e_x` defines local +y) or a third orientation node, use it. [MGZ §5.1]
   - **Default:** `v_ref = global +Z = (0,0,1)` ("vertical up"), so a horizontal member gets local-y pointing up. This contract uses **global +Z as the default up-reference** (documented choice).
3. **Construct local-y by Gram-Schmidt projection of `v_ref` onto the plane perpendicular to `e_x`, then close the triad:**
   ```
   y_tmp = v_ref - (v_ref . e_x) * e_x      // remove the component along e_x
   e_y   = y_tmp / ||y_tmp||
   e_z   = e_x x e_y
   ```
   This is the "least-rotation" triad: local-y lies in the plane of (`e_x`, `v_ref`) on the `v_ref` side, so for the default `v_ref=+Z` a horizontal member has local-y up. It is right-handed by construction (`e_x x e_y = e_z`, and `e_z x e_x = e_y`). [MGZ §5.1; Cook §7]

   > **DO NOT** use the alternative `e_z = normalize(e_x x v_ref); e_y = e_z x e_x` and assume it is interchangeable with the projection form — **it is NOT.** Although BOTH are right-handed (so the `e_x x e_y = e_z` check passes for both, which is why the trap is dangerous), the cross-product-first construction yields a triad rotated **90 degrees** about the axis relative to the projection form, silently swapping which physical plane `Iy` and `Iz` land on whenever `Iy != Iz`. Worked counterexample (Review 1): horizontal member `e_x=+X`, `v_ref=+Z` — the projection form gives local-y = +Z (up); the cross-product-first form gives local-y = +Y (horizontal). Pick the **projection form above** and test it (§7 test 2 + test 5). *[Review 1 genuine defect; corrected here.]*

4. **Optional roll angle beta about the beam axis:** if a scalar roll `beta` (radians) is given in addition to the up-reference, post-rotate `e_y, e_z` about `e_x`:
   ```
   e_y' =  cos(beta)*e_y + sin(beta)*e_z
   e_z' = -sin(beta)*e_y + cos(beta)*e_z
   ```

### 4.3 Vertical-member degeneracy (guard)
When `e_x` is (near-)parallel to `v_ref = +/-Z`, `y_tmp -> 0` and the triad is ill-defined. **Guard:** if `|e_x . v_ref| > 1 - eps` (`eps = 1e-6`, i.e. within ~0.081 deg of vertical), switch the reference to the fallback axis, conventionally **global +X**: `v_ref = (1,0,0)`, then rerun step 3. The fallback axis is never itself degenerate near vertical, so there is no double-degeneracy. Document the fallback so vertical columns get a deterministic, repeatable local-y. Never divide by a ~0 norm. [MGZ §5.1 vertical-member note; standard frame-code practice] *Confirmed correct by Review 2.*

### 4.4 The 12x12 transformation and congruence
Block-diagonal, four copies of `R` (one per translational triad and per rotational triad, at each node), block order matching §1.3 `(u_i, theta_i, u_j, theta_j)` [P §11; MGZ Eq. (5.6)]:
```
T = diag(R, R, R, R)      (12x12)
```
Then:
```
d_local  = T * d_global
k_global = T^T * k_local * T          <- congruence transform
f_global = T^T * f_local
```
`T` is orthogonal (`T^T = T^-1`). **It is `T^T * k_local * T`, NOT `T * k_local * T^T`** (§7 test 4). Derivation: `d_local = T*d_global` with `T` orthogonal => `d_global = T^T*d_local`; work invariance `f_global^T d_global = f_local^T d_local` => `f_global = T^T f_local` => `k_global = T^T k_local T`. [MGZ Eq. (5.7); P §11] *Confirmed correct by both reviews.*

---

## 5. Member-end force recovery (interpretation CORRECTED)

After the global solve yields nodal displacements, extract this element's 12 global DOFs `d_global` via the element->global DOF map and compute **local** end forces directly [MGZ §5.2, §13; Logan Ch. 5 post-proc; Cook §2.x]:
```
d_local = T * d_global
f_local = k_local * d_local        ( = k_local * T * d_global )
```
`f_local` is a 12-vector in local coordinates, ordered exactly as §1.3. The computation is standard and correct.

**Interpretation (CORRECTED — do not invert):** `f_local = k*d` yields the **nodal forces the joints exert ON the element** — i.e. the applied member-end forces. The forces the **element exerts on the joints** are the **negative**: `f_element_on_joints = -f_local`. (Joint equilibrium: `F_ext + sum(force_element_on_joint) = 0` with `[K]{D}={F_ext}`, so `[k]{d}` sums to the forces the joints apply to the element.) [Cook §2.x — `{r}=[k]{d}` are loads applied *to* the element; MGZ §5.2 member-end-force convention] *[Review 2 genuine finding; the draft's original sentence was sign-inverted and contradicted its own table below.]*

**Reporting sign convention (local components of `f_local`) — tension-positive:**

| Component | Index | Reported quantity | Convention |
|---|---|---|---|
| node-i axial | 0 | Axial force | Internal axial **N = -f_local[0]** (member in **tension** -> **N > 0**). |
| node-j axial | 6 | Axial at j | `+f_local[6]` = tension. Element equilibrium (no span load): `f_local[0] = -f_local[6]`. |
| shear y | 1, 7 | Shear V_y | per local-y direction. |
| shear z | 2, 8 | Shear V_z | per local-z direction. |
| torque | 3, 9 | Torque about local x | `T = f_local[9] = -f_local[3]`, positive = right-hand about +x. |
| moment y | 4, 10 | Bending moment M_y at i, j | end moments about local y. |
| moment z | 5, 11 | Bending moment M_z at i, j | end moments about local z. |

Sanity: bar in tension `P` gives `f_local[0] = -P`, `f_local[6] = +P`, so `N = -f_local[0] = +P = +f_local[6]`. The table is self-consistent with the corrected interpretation above (the joints pull the element's end-i node in +x and end-j node in -x under tension).

**Equilibrium self-check (CORRECTED scope):** for a 2-node element with **no member (span) load**, `f_local[0] = -f_local[6]` holds **always** by element equilibrium (not only for a special "no axial load" case). More generally `sum(forces) = 0` and `sum(moments) = 0` about either node. *[Review 2 minor: scope reworded from "for no axial load".]*

**Beam-diagram vs nodal convention:** raw `f_local` follows the stiffness/nodal-force convention. For the beam-diagram convention (sagging-positive, etc.), apply the standard end-sign flip — negate the i-end internal actions, keep j-end as is. Pick ONE and document it project-wide.

---

## 6. Sign & units contract, dimensional consistency

Consistent unit system for this contract:

| Quantity | Unit |
|---|---|
| Force | N |
| Length | mm |
| Modulus `E`, `G`, stress | MPa = N/mm^2 |
| Area `A` | mm^2 |
| Second moments `Iy, Iz`, torsion `J` | mm^4 |
| Translation | mm |
| Rotation / twist / angle | radian (dimensionless) |
| Moment / torque | N.mm |
| Roll angle beta | radian |

**Dimensional consistency of each stiffness block** (row of `k` = force or moment per unit translation or rotation):
- Axial `EA/L`: (N/mm^2)(mm^2)/(mm) = **N/mm** — force per translation.
- Torsion `GJ/L`: (N/mm^2)(mm^4)/(mm) = **N.mm/rad** — moment per twist.
- Bending `12EI/L^3`: (N/mm^2)(mm^4)/(mm^3) = **N/mm** — transverse force per transverse translation.
- Bending `6EI/L^2`: (N/mm^2)(mm^4)/(mm^2) = **N**. This is a translation<->moment / rotation<->force coupling term. Both readings are dimensionally correct: as (moment per translation) it is N.mm/mm = N; as (force per rotation) it is N/rad = N (rad is dimensionless). *[Review 2 / Review 1 cosmetic: this replaces the draft's garbled "N.mm/rad.(1/mm)..." sentence.]*
- Bending `4EI/L`, `2EI/L`: (N/mm^2)(mm^4)/(mm) = **N.mm/rad** — moment per rotation.

All blocks are dimensionally homogeneous within the force/moment vs translation/rotation partition. **`G` from `E` and Poisson `nu`:** `G = E / (2*(1+nu))` (MPa). Angles are radians everywhere — no degree conversion inside the element. *Confirmed correct by Review 2.*

---

## 7. Verification hooks — the closed-form unit test that catches each classic bug

Each test drives the real assembled element (real symbol, real matrix), asserts a closed-form value, and is keyed to a specific bug.

### Test 1 — DOF transposition / mis-order in the element->global map
- **Bug:** forces land on wrong DOFs; asymmetric/wrong results even with a correct `k_local`.
- **Guard:** assert symmetry `|k(i,j) - k(j,i)| < tol` for all i,j; AND assert the **rigid-body null space** — `k_local * d = 0` (to tol) for all six rigid-body vectors (3 translations + 3 rotations sampled at both nodes with `theta`-consistent lever arms, e.g. a unit rotation about z gives `u_y = +theta*x` at each node's x-station). A wrong DOF order breaks the rigid-body test.
- **Expected:** `||k_local * d_rb|| < tol` for each of the 6 rigid-body modes; `k` symmetric. [Cook §2 rigid-body check]

### Test 2 — Iy / Iz swap (property<->DOF mis-association) AND §4.2 axis-90deg trap
- **Bug:** bending stiffness on the wrong plane when `Iy != Iz`; also silently triggered by the wrong §4.2 axis construction.
- **Test:** cantilever, length `L`, **deliberately unequal `Iy != Iz`**, tip point load `P`.
  - Load along **local y**: tip deflection **`delta_y = P*L^3 / (3*E*Iz)`** (uses **Iz**, because deflection in y bends about z). Tip slope **`theta_z_tip = P*L^2 / (2*E*Iz)`**.
  - Load along **local z**: tip deflection **`delta_z = P*L^3 / (3*E*Iy)`** (uses **Iy**). Tip slope **`theta_y_tip = P*L^2 / (2*E*Iy)`** (correct sign per §2.2).
- A swap fails exactly one of the two. Run it once with the member horizontal along global +X (default `v_ref=+Z`) so the §4.2 projection triad is exercised: local-y must be global +Z (up); if the wrong cross-product-first construction were used, `delta_y`/`delta_z` swap. [Logan Ch. 5 cantilever]

### Test 3 — Wrong sign of the `6EI/L^2` coupling in the x-z plane (the `By` flip)
- **Bug:** x-y plane correct but x-z gives wrong rotations/moments; hides on `Iy==Iz` symmetric structures.
- **Test:** cantilever loaded along **+local z**, check BOTH:
  - tip deflection **`delta_z = P*L^3 / (3*E*Iy)`**,
  - tip slope **`theta_y_tip = P*L^2 / (2*E*Iy)`** with correct sign, and the end-moment sign at the fixed node.
- Only the §2.1/§2.2 `By` sign flip reproduces both magnitude AND sign. Also cross-check the assembled x-z 4x4 (rows/cols 2,4,8,10) entry-by-entry against §2.1. [MGZ Eq. (4.34)]

### Test 4 — `T*k*T^T` instead of `T^T*k*T`
- **Bug:** results fine when `R = I` (member on a global axis) so the bug hides; a rotated member gives wrong global stiffness.
- **Test:** single member at 45 deg in 3D. Assert `T^T*T = I` (orthogonality). Then assert the **rotation-invariant** strain energy: `0.5 * d_global^T * k_global * d_global == 0.5 * d_local^T * k_local * d_local` for `d_global = T^T * d_local`. Only `k_global = T^T*k*T` preserves it. [P §11; MGZ §5]
- **Expected:** the two strain energies equal to tol; `k_global = T^T*k*T` reproduces the free-tip cantilever deflections of Test 2 regardless of member orientation.

### Test 5 — Degenerate local axis for a vertical member (CORRECTED test design)
- **Bug:** NaN/Inf (divide by ~0 norm) or a random local-y for columns; run-to-run flips.
- **Test:**
  - **Exactly vertical** member (`e_x = +/-Z`): assert no NaN/Inf; assert the triad is orthonormal (`R*R^T = I`) and right-handed (`det R = +1`); assert the §4.3 fallback (`v_ref=+X`) produced the documented deterministic local-y.
  - **Threshold behavior:** the switch at `|e_x . v_ref| = 1 - eps` (eps=1e-6 => ~0.081 deg from vertical) is an inherently near-discontinuous ~90 deg reorientation of local y-z — it is deterministic, NOT continuous. Test with one case **just below** ~0.081 deg (uses +Z reference) and one **just above** (uses +X fallback); assert each triad is orthonormal, right-handed, and deterministic, and that the reorientation between them is **bounded and repeatable** (do not assert "clean"/continuous switching). Note: a naive "0.01 deg" case sits at `|e_x.v_ref| ~ 1 - 1.5e-8 > 1 - 1e-6`, i.e. already inside the fallback band — it does NOT exercise the boundary. Straddle ~0.081 deg. [MGZ §5.1] *[Review 2 test-design correction.]*

### Bonus structural guards (wire into the suite)
- `det R = +1` and `R*R^T = I` for every element (right-handedness + orthonormality).
- `k_local` positive semidefinite with **exactly 6 zero eigenvalues** (the rigid-body modes): more than 6 -> a mechanism/bug; fewer -> an over-stiff coupling bug.
- Timoshenko `phi -> 0` recovers the Euler-Bernoulli block exactly (regression test comparing the two code paths with `As -> infinity`).
- Axial/torsion rows exactly zero in all bending columns and vice-versa (uncoupling assertion — catches stray cross-writes into the 12x12).

---

## Reference cross-map (per block -> citation)
| Block | Primary | Secondary |
|---|---|---|
| 12-DOF ordering | P Eq. (5.34) | MGZ Eq. (4.34) |
| Axial EA/L | P §5.6 | Logan §3 |
| Torsion GJ/L | Logan §5.3 | P §5.7 |
| Bending x-y (Iz) | Logan §5.1 | Cook §2.3 |
| Bending x-z (Iy) + By sign flip | MGZ Eq. (4.34) | P Eq. (5.34), Cook §2.4 |
| Timoshenko phi | Cook §2.10 | P §5.9, MGZ §4.6 |
| R, roll (Gram-Schmidt), vertical guard | MGZ §5.1 Eq. (5.4) | Cook §7, P §11 |
| T, congruence T^T k T | MGZ Eq. (5.6)-(5.7) | P §11 |
| End-force recovery (nodes-on-element) | MGZ §5.2, §13 | Cook §2.x |

---

## Change log — reviewer-forced corrections
1. **§4.2 (Review 1, cited MGZ §5.1):** removed the false "equivalent, equally valid ordering" parenthetical (the cross-product-first construction differs by a 90 deg roll and silently swaps Iy/Iz). Replaced with the Gram-Schmidt projection triad, which genuinely reproduces the intended local-y-up triad; added an explicit DO-NOT warning with the worked counterexample.
2. **§5 (Review 2, cited Cook §2.x / MGZ §5.2):** corrected the inverted interpretation — `f_local = k*d` are the forces the joints exert ON the element (applied member-end forces); element-on-joint forces are `-f_local`. The numeric table (N = -f_local[0], tension-positive) was already correct and is retained.
3. **§5 equilibrium scope (Review 2):** "for no axial load" -> "for an element with no member (span) load" (`f_local[0] = -f_local[6]` holds always by element equilibrium).
4. **§6 (both reviews, cosmetic):** de-garbled the `6EI/L^2` dimensional-consistency prose.
5. **§7 Test 5 (Review 2 test-design):** replaced the "near-vertical 0.01 deg / clean switch" test — 0.01 deg sits inside the fallback band; test now straddles the true ~0.081 deg threshold and asserts bounded/deterministic (not continuous) reorientation.
6. **§2.2 (both reviews):** softened the moment-sign prose to "consistent with the chosen right-handed convention" rather than an absolute truth. The matrix itself was confirmed correct term-for-term by Review 1 and is unchanged.
