#!/usr/bin/env python3
"""Cross-solver comparison: loadpath against Frame3DD.

What this does: runs the same linear static problem through the real loadpath
CLI (`loadpath --solve`) and through a Frame3DD binary (H. P. Gavin,
https://frame3dd.sourceforge.net, GPL), and compares every node displacement and
every support reaction, load case by load case. Two sources of problems:

  * random mode (default): seeded random 3D frames, each with three load cases
    so every feature is checked on its own scale: (1) node loads plus full-span
    uniform and partial trapezoidal member-local loads, (2) gravity self-weight,
    (3) temperature gradients plus a prescribed support settlement. Members are
    shear-deformable (Asy, Asz) and half carry a roll angle; one base node is a
    pin, the rest are fixed.
  * deck mode (`--deck file.3dd ...`): any Frame3DD input deck, for example the
    examples shipped with Frame3DD's source. Each static load case becomes one
    loadpath model. Frame3DD is run with geometric stiffness off (`-g Off`),
    since loadpath is linear.

What it deliberately does NOT do:
  * Run in CI. Frame3DD is a separately built binary; the CTest entries skip
    (exit 77) when none is found.
  * Copy any Frame3DD deck or output into this repository. Its examples are GPL
    material; point --deck at a local checkout.
  * Translate what loadpath has no counterpart for. A deck with a nonzero node
    radius (Frame3DD's rigid end zones), internal concentrated loads, a zero
    shear area with shear deformation on, or no reactions at all (a deck meant
    for modal analysis of a free body) is reported as not comparable and
    skipped, never approximated.
  * Compare member end forces, modal results or geometric stiffness.

Matching the inputs. Frame3DD reads section properties, E, G, roll, density,
loads and prescribed displacements as 32-bit floats, and node coordinates as
doubles. Random mode rounds every float input to float32 before writing either
side, so both solvers see bit-identical numbers. Frame3DD's member triad (its
coord_trans with Z vertical: local y horizontal, local z up, then the roll) is
not loadpath's (local y from global +Z by Gram-Schmidt), so for every member
this script computes both and sets loadpath's `roll_deg` so that loadpath's
triad equals Frame3DD's, checked to 1e-12. Frame3DD's loads map one to one:
  uniform (local)        -> member_loads, frame: local, whole span
  trapezoidal (local)    -> member_loads, frame: local, a/b, one per axis
  gravity g, density d   -> member_loads, frame: global, w = d A g
  temperature a,hy,hz,T  -> member_strains: eps = a (Ty+ + Ty- + Tz+ + Tz-)/4,
                            kappa_z = a (Ty- - Ty+)/hy, kappa_y = a (Tz+ - Tz-)/hz
  prescribed displacement -> supports, prescribed
The curvature signs follow from Frame3DD's fixed-end moments (frame3dd_io.c,
thermal loads: Mz1 = (a/hy)(Ty+ - Ty-) E Iz, My1 = (a/hz)(Tz- - Tz+) E Iy).

Agreement: each quantity class (translations, rotations, reaction forces,
reaction moments) must agree to TOL times the largest magnitude of that class
in the load case. Frame3DD's .CSV output prints six significant digits
(%12.5e), which sets the floor; TOL = 2e-5 is four half-units of that.

Usage:
  frame3dd_compare.py --loadpath build/loadpath [--frame3dd PATH] [--frames 10]
  frame3dd_compare.py --loadpath build/loadpath --deck exB.3dd [exC.3dd ...]
  frame3dd_compare.py --loadpath build/loadpath --self-test

--self-test runs random mode with one deliberate defect on the Frame3DD side
(element 1's E scaled by 1.001 in the deck) and exits 0 only if every frame
reports DISAGREE. Exit codes: 0 agree (or self-test caught the defect),
1 disagree (or self-test missed it), 77 no Frame3DD binary.

Run against: Frame3DD built from https://github.com/hpgavin/frame3dd at commit
58d66510c120785dcf0ea1ffe67d2eccd545c348. Random mode, 25 frames, seed 1: all
75 load cases agree, worst class difference 4.3e-6. Deck mode over the 17
.3dd files in that commit's examples/: 11 decks agree in every load case;
exB (internal concentrated loads), exD, exF and monitor (node radius) and exJ
(no reactions) are skipped as not comparable, SVP10's results (density
1e-16) are all below the print floor, and template.3dd is not a deck.

DEMONSTRATED FAILING. Each mapping above was broken in turn on the loadpath
side and the 10-frame run went from 10/10 to 0/10 agreeing: kappa_z sign
flipped; kappa_y sign flipped; shear areas left out; roll_deg forced to 0;
trapezoid end intensities swapped; the prescribed settlement dropped; the
gravity load halved. --self-test (E x 1.001 on one Frame3DD element) reports
DISAGREE in 3/3 frames, worst class differences 1.8e-5 to 6.5e-4.

@design 2026-10-18 - docs/TODO.md section 4, "Frame3DD comparison".
"""

import argparse
import glob
import json
import math
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile

SKIP = 77
TOL = 2e-5
# Print floors. Frame3DD's .CSV writes a displacement below 1e-8 as 0.0, and
# loadpath's report leaves out a reaction whose six components are all below
# 1e-9; a value under its floor is read as zero on both sides, so roundoff on
# an unloaded degree of freedom (1e-17 against an exact 0) is not a mismatch.
FLOOR = {"translation": 1e-8, "rotation": 1e-8,
         "reaction_force": 1e-9, "reaction_moment": 1e-9}


def f32(x):
    return struct.unpack("f", struct.pack("f", float(x)))[0]


def g17(x):
    return repr(float(x))


# --- vectors and triads ---------------------------------------------------

def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def scale(a, s):
    return [a[0] * s, a[1] * s, a[2] * s]


def unit(a):
    return scale(a, 1.0 / math.sqrt(dot(a, a)))


def loadpath_triad(pi, pj):
    """beam_element.hpp directionCosines with no refVector and no roll."""
    ex = unit(sub(pj, pi))
    ref = [0.0, 0.0, 1.0]
    if abs(dot(ex, ref)) > 1.0 - 1e-6:
        ax, ay, az = abs(ex[0]), abs(ex[1]), abs(ex[2])
        if ax <= ay and ax <= az:
            ref = [1.0, 0.0, 0.0]
        elif ay <= az:
            ref = [0.0, 1.0, 0.0]
        else:
            ref = [0.0, 0.0, 1.0]
    ey = unit(sub(ref, scale(ex, dot(ref, ex))))
    return ex, ey, cross(ex, ey)


def frame3dd_triad(pi, pj, roll_deg):
    """Frame3DD coord_trans (coordtrans.c, Zvert) with its float32 roll."""
    p = f32(f32(roll_deg) * math.pi / 180.0)
    L = math.dist(pi, pj)
    cx, cy, cz = (pj[0] - pi[0]) / L, (pj[1] - pi[1]) / L, (pj[2] - pi[2]) / L
    cp, sp = math.cos(p), math.sin(p)
    if abs(cz) == 1.0:
        return ([0.0, 0.0, cz], [-cz * sp, cp, 0.0], [-cz * cp, -sp, 0.0])
    den = math.sqrt(1.0 - cz * cz)
    return ([cx, cy, cz],
            [(-cx * cz * sp - cy * cp) / den, (-cy * cz * sp + cx * cp) / den, sp * den],
            [(-cx * cz * cp + cy * sp) / den, (-cy * cz * cp - cx * sp) / den, cp * den])


def matching_roll_deg(pi, pj, roll_deg):
    """loadpath roll_deg whose triad equals Frame3DD's for this member."""
    fx, fy, fz = frame3dd_triad(pi, pj, roll_deg)
    lx, ly, lz = loadpath_triad(pi, pj)
    beta = math.atan2(dot(fy, lz), dot(fy, ly))
    c, s = math.cos(beta), math.sin(beta)
    ry = [c * ly[k] + s * lz[k] for k in range(3)]
    rz = [-s * ly[k] + c * lz[k] for k in range(3)]
    for got, want in ((lx, fx), (ry, fy), (rz, fz)):
        if max(abs(got[k] - want[k]) for k in range(3)) > 1e-12:
            raise RuntimeError("triad alignment failed for member %s-%s" % (pi, pj))
    return math.degrees(beta)


# --- the common problem ---------------------------------------------------
#
# A problem is plain data in Frame3DD's own terms: nodes [(x, y, z)], reactions
# {node: [six 0/1]}, elements [{n1, n2, Ax, Asy, Asz, J, Iy, Iz, E, G, roll,
# d}], shear (0/1), and cases [{g, F, U, W, T, D}] where F rows are
# (node, Fx..Mz), U rows (elem, Ux, Uy, Uz), W rows (elem, 12 numbers), T rows
# (elem, a, hy, hz, Ty+, Ty-, Tz+, Tz-), D rows (node, Dx..Dzz). Node and
# element numbers are 1-based, as in a deck.

def make_problem(rng):
    nx, ny, nz = rng.randint(2, 3), rng.randint(1, 2), rng.randint(1, 2)
    bay = [rng.uniform(800, 1600), rng.uniform(700, 1400), rng.uniform(600, 1200)]
    index, nodes = {}, []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                jit = 0.0 if k == 0 else 0.15
                nodes.append((i * bay[0] + rng.uniform(-jit, jit) * bay[0],
                              j * bay[1] + rng.uniform(-jit, jit) * bay[1],
                              k * bay[2] + (0.0 if k == 0 else
                                            rng.uniform(-jit, jit) * bay[2])))
                index[(i, j, k)] = len(nodes)
    pairs = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                if i < nx and k > 0:
                    pairs.append(((i, j, k), (i + 1, j, k)))
                if j < ny and k > 0:
                    pairs.append(((i, j, k), (i, j + 1, k)))
                if k < nz:
                    pairs.append(((i, j, k), (i, j, k + 1)))
                if i < nx and k < nz and rng.random() < 0.4:
                    pairs.append(((i, j, k), (i + 1, j, k + 1)))
                if j < ny and k < nz and rng.random() < 0.3:
                    pairs.append(((i, j + 1, k), (i, j, k + 1)))
    elements = []
    for a, b in pairs:
        if rng.random() < 0.5:
            a, b = b, a
        A = rng.uniform(400, 2500)
        Iy = rng.uniform(1e5, 2e6)
        steel = rng.random() < 0.5
        elements.append({
            "n1": index[a], "n2": index[b], "Ax": f32(A),
            "Asy": f32(A * rng.uniform(0.3, 0.9)), "Asz": f32(A * rng.uniform(0.3, 0.9)),
            "J": f32(rng.uniform(5e4, 2e6)), "Iy": f32(Iy),
            "Iz": f32(Iy if rng.random() < 0.3 else rng.uniform(1e5, 2e6)),
            "E": f32(200000.0 if steel else 70000.0),
            "G": f32(77000.0 if steel else 26000.0),
            "roll": f32(rng.uniform(0.0, 360.0)) if rng.random() < 0.5 else 0.0,
            "d": f32(7.85e-9 if steel else 2.7e-9)})
    base = [index[(i, j, 0)] for j in range(ny + 1) for i in range(nx + 1)]
    reactions = {n: [1] * 6 for n in base}
    reactions[base[-1]] = [1, 1, 1, 0, 0, 0]
    free = [n for n in range(1, len(nodes) + 1) if n not in reactions]

    def length(e):
        return math.dist(nodes[e["n1"] - 1], nodes[e["n2"] - 1])

    mech = {"g": [0.0, 0.0, 0.0], "F": [], "U": [], "W": [], "T": [], "D": []}
    for n in rng.sample(free, min(len(free), 4)):
        mech["F"].append([n] + [f32(rng.uniform(-3000, 3000)) for _ in range(3)]
                         + [f32(rng.uniform(-2e5, 2e5)) for _ in range(3)])
    for k in rng.sample(range(len(elements)), min(len(elements), 6)):
        e, L = k + 1, length(elements[k])
        if rng.random() < 0.4:
            mech["U"].append([e] + [f32(rng.uniform(-3.0, 3.0)) for _ in range(3)])
            continue
        row = [e]
        for _ in range(3):
            x1 = f32(rng.uniform(0.0, 0.4) * L)
            x2 = f32(rng.uniform(0.6, 0.99) * L)
            row += [x1, x2, f32(rng.uniform(-3.0, 3.0)), f32(rng.uniform(-3.0, 3.0))]
        mech["W"].append(row)
    grav = {"g": [f32(rng.uniform(-2000, 2000)), f32(rng.uniform(-2000, 2000)),
                  f32(-9806.65)], "F": [], "U": [], "W": [], "T": [], "D": []}
    therm = {"g": [0.0, 0.0, 0.0], "F": [], "U": [], "W": [], "T": [], "D": []}
    for k in rng.sample(range(len(elements)), min(len(elements), 5)):
        therm["T"].append([k + 1, f32(1.2e-5), f32(rng.uniform(50, 150)),
                           f32(rng.uniform(50, 150))]
                          + [f32(rng.uniform(-30, 30)) for _ in range(4)])
    settle = base[0]
    therm["D"].append([settle, 0.0, f32(rng.uniform(-0.5, 0.5)), f32(-0.5),
                       f32(rng.uniform(-1e-4, 1e-4)), 0.0, 0.0])
    return {"title": "loadpath frame3dd_compare random frame", "nodes": nodes,
            "radius": [0.0] * len(nodes), "reactions": reactions,
            "elements": elements, "shear": 1, "geom": 0,
            "cases": [mech, grav, therm]}


# --- Frame3DD deck: write and read ----------------------------------------

def write_deck(pb, path, inject_defect=False):
    o = [pb["title"], "", "%d" % len(pb["nodes"])]
    for n, (x, y, z) in enumerate(pb["nodes"], 1):
        o.append("%d %s %s %s %s" % (n, g17(x), g17(y), g17(z), g17(pb["radius"][n - 1])))
    o += ["", "%d" % len(pb["reactions"])]
    for n in sorted(pb["reactions"]):
        o.append("%d %s" % (n, " ".join(str(int(v)) for v in pb["reactions"][n])))
    o += ["", "%d" % len(pb["elements"])]
    for k, e in enumerate(pb["elements"], 1):
        E = e["E"] * 1.001 if (inject_defect and k == 1) else e["E"]
        o.append("%d %d %d %s" % (k, e["n1"], e["n2"], " ".join(
            g17(v) for v in (e["Ax"], e["Asy"], e["Asz"], e["J"], e["Iy"], e["Iz"],
                             f32(E), e["G"], e["roll"], e["d"]))))
    o += ["", "%d" % pb["shear"], "%d" % pb["geom"], "10.0", "1.0", "-1", "",
          "%d" % len(pb["cases"])]
    for c in pb["cases"]:
        o.append(" ".join(g17(v) for v in c["g"]))
        for key in ("F", "U", "W"):
            o.append("%d" % len(c[key]))
            o += ["%d %s" % (r[0], " ".join(g17(v) for v in r[1:])) for r in c[key]]
        o.append("0")  # internal concentrated loads
        for key in ("T", "D"):
            o.append("%d" % len(c[key]))
            o += ["%d %s" % (r[0], " ".join(g17(v) for v in r[1:])) for r in c[key]]
    o += ["0", ""]  # no dynamic modes
    with open(path, "w") as f:
        f.write("\n".join(o))


class NotComparable(Exception):
    pass


def read_deck(path):
    """Parse a Frame3DD deck the way Frame3DD does: the first line is the title;
    after it '#', '%' and '?' start a comment, and ',', '"' and ';' separate."""
    with open(path) as f:
        lines = f.read().split("\n")
    toks = []
    for line in lines[1:]:
        if line.startswith("_"):
            break
        for ch in "#%?":
            line = line.split(ch, 1)[0]
        for ch in ',";':
            line = line.replace(ch, " ")
        toks += line.split()
    it = iter(toks)

    def num():
        return float(next(it))

    def cnt():
        return int(float(next(it)))

    pb = {"title": lines[0].strip(), "nodes": [None] * cnt(), "reactions": {}}
    pb["radius"] = [0.0] * len(pb["nodes"])
    for _ in range(len(pb["nodes"])):
        n = cnt()
        pb["nodes"][n - 1] = (num(), num(), num())
        pb["radius"][n - 1] = f32(num())
    for _ in range(cnt()):
        n = cnt()
        pb["reactions"][n] = [cnt() for _ in range(6)]
    pb["elements"] = [None] * cnt()
    for _ in range(len(pb["elements"])):
        k = cnt()
        e = {"n1": cnt(), "n2": cnt()}
        for key in ("Ax", "Asy", "Asz", "J", "Iy", "Iz", "E", "G", "roll", "d"):
            e[key] = f32(num())
        pb["elements"][k - 1] = e
    pb["shear"], pb["geom"] = cnt(), cnt()
    num(), num(), num()  # exaggeration, plot scale, internal-force increment
    pb["cases"] = []
    for _ in range(cnt()):
        c = {"g": [f32(num()) for _ in range(3)]}
        c["F"] = [[cnt()] + [f32(num()) for _ in range(6)] for _ in range(cnt())]
        c["U"] = [[cnt()] + [f32(num()) for _ in range(3)] for _ in range(cnt())]
        c["W"] = [[cnt()] + [f32(num()) for _ in range(12)] for _ in range(cnt())]
        c["P"] = [[cnt()] + [f32(num()) for _ in range(4)] for _ in range(cnt())]
        c["T"] = [[cnt()] + [f32(num()) for _ in range(7)] for _ in range(cnt())]
        c["D"] = [[cnt()] + [f32(num()) for _ in range(6)] for _ in range(cnt())]
        pb["cases"].append(c)
    why = []
    if not any(any(v) for v in pb["reactions"].values()):
        why.append("no reactions, so the static problem is singular")
    if any(r != 0.0 for r in pb["radius"]):
        why.append("nonzero node radius (rigid end zones)")
    if any(c["P"] for c in pb["cases"]):
        why.append("internal concentrated loads")
    if pb["shear"] and any(e["Asy"] <= 0.0 or e["Asz"] <= 0.0 for e in pb["elements"]):
        why.append("zero shear area with shear deformation on")
    if why:
        raise NotComparable("; ".join(why))
    return pb


def run_frame3dd(exe, deck_path, workdir):
    """Run Frame3DD on a copy of the deck named *.csv, which makes it write its
    .CSV results file; returns [(displacements, reactions)] per load case, each
    {node: [6]}."""
    src = os.path.join(workdir, "f3dd_in.csv")
    if os.path.abspath(deck_path) != os.path.abspath(src):
        shutil.copyfile(deck_path, src)
    for old in glob.glob(os.path.join(workdir, "*out.CSV")):
        os.remove(old)
    out = os.path.join(workdir, "f3dd.out")
    p = subprocess.run([exe, "-i", src, "-o", out, "-q", "-g", "Off"],
                       capture_output=True, text=True, cwd=workdir)
    csvs = glob.glob(os.path.join(workdir, "*out.CSV"))
    # 182 is Frame3DD's large-axial-strain warning, a note on the input, not a
    # failed solve; 181 and 183 (stiffness not positive definite) are failures.
    if p.returncode not in (0, 182) or len(csvs) != 1:
        raise RuntimeError("frame3dd failed (exit %d): %s%s" % (
            p.returncode, p.stdout.strip()[-400:], p.stderr.strip()[-400:]))
    with open(csvs[0]) as f:
        lines = f.read().split("\n")
    cases, k = [], 0
    while k < len(lines):
        if "N O D E   D I S P L A C E M E N T S" in lines[k]:
            disp, k = read_table(lines, k + 2)
            cases.append([disp, None])
        elif "R E A C T I O N S" in lines[k]:
            cases[-1][1], k = read_table(lines, k + 2)
        else:
            k += 1
    return cases


def read_table(lines, k):
    rows = {}
    while k < len(lines):
        f = [x for x in lines[k].replace(",", " ").split()]
        if len(f) < 7 or not f[0].isdigit():
            break
        rows[int(f[0])] = [float(x) for x in f[1:7]]
        k += 1
    return rows, k


# --- loadpath side --------------------------------------------------------

def to_yaml(pb, c):
    o = ["units: {force: N, length: mm, stress: MPa}", "materials:"]
    for k, e in enumerate(pb["elements"], 1):
        nu = e["E"] / (2.0 * e["G"]) - 1.0
        o.append("  - {id: M%d, E_MPa: %s, poisson: %s, G_MPa: %s}"
                 % (k, g17(e["E"]), g17(nu), g17(e["G"])))
    o.append("sections:")
    for k, e in enumerate(pb["elements"], 1):
        shear = (", Asy_mm2: %s, Asz_mm2: %s" % (g17(e["Asy"]), g17(e["Asz"]))
                 if pb["shear"] else "")
        o.append("  - {id: S%d, A_mm2: %s, Iy_mm4: %s, Iz_mm4: %s, J_mm4: %s%s}"
                 % (k, g17(e["Ax"]), g17(e["Iy"]), g17(e["Iz"]), g17(e["J"]), shear))
    o.append("nodes:")
    for n, p in enumerate(pb["nodes"], 1):
        o.append("  - {id: N%d, x: %s, y: %s, z: %s}" % (n, g17(p[0]), g17(p[1]), g17(p[2])))
    o.append("members:")
    for k, e in enumerate(pb["elements"], 1):
        roll = matching_roll_deg(pb["nodes"][e["n1"] - 1], pb["nodes"][e["n2"] - 1], e["roll"])
        o.append("  - {id: E%d, from: N%d, to: N%d, section: S%d, material: M%d, roll_deg: %s}"
                 % (k, e["n1"], e["n2"], k, k, g17(roll)))
    dofs = ("ux", "uy", "uz", "rx", "ry", "rz")
    settle = {r[0]: r[1:] for r in c["D"]}
    o.append("supports:")
    for n in sorted(pb["reactions"]):
        fix = pb["reactions"][n]
        if not any(fix):
            continue
        pres = ", ".join("%s: %s" % (dofs[d], g17(settle[n][d]))
                         for d in range(6) if n in settle and fix[d] and settle[n][d] != 0.0)
        o.append("  - {node: N%d, fix: [%s]%s}" % (
            n, ", ".join("true" if v else "false" for v in fix),
            ", prescribed: {%s}" % pres if pres else ""))
    o.append("loads:")
    for r in c["F"]:
        o.append("  - {node: N%d, Fx: %s, Fy: %s, Fz: %s, Mx: %s, My: %s, Mz: %s}"
                 % ((r[0],) + tuple(g17(v) for v in r[1:])))
    o.append("member_loads:")
    for r in c["U"]:
        o.append("  - {member: E%d, frame: local, wx: %s, wy: %s, wz: %s}"
                 % (r[0], g17(r[1]), g17(r[2]), g17(r[3])))
    for r in c["W"]:
        for axis in range(3):
            x1, x2, w1, w2 = r[1 + 4 * axis: 5 + 4 * axis]
            if w1 == 0.0 and w2 == 0.0:
                continue
            comp = "xyz"[axis]
            o.append("  - {member: E%d, frame: local, a: %s, b: %s, w%s: %s, w%s2: %s}"
                     % (r[0], g17(x1), g17(x2), comp, g17(w1), comp, g17(w2)))
    if any(c["g"]):
        for k, e in enumerate(pb["elements"], 1):
            w = [e["d"] * e["Ax"] * g for g in c["g"]]
            o.append("  - {member: E%d, frame: global, wx: %s, wy: %s, wz: %s}"
                     % (k, g17(w[0]), g17(w[1]), g17(w[2])))
    o.append("member_strains:")
    for r in c["T"]:
        a, hy, hz, typ, tym, tzp, tzm = r[1:]
        o.append("  - {member: E%d, eps: %s, kappa_y: %s, kappa_z: %s}"
                 % (r[0], g17(a * (typ + tym + tzp + tzm) / 4.0),
                    g17(a * (tzp - tzm) / hz), g17(a * (tym - typ) / hy)))
    return "\n".join(o) + "\n"


def run_loadpath(exe, pb, c, workdir, tag):
    path = os.path.join(workdir, "case_%s.yaml" % tag)
    with open(path, "w") as f:
        f.write(to_yaml(pb, c))
    out = subprocess.run([exe, "--solve", path], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError("loadpath --solve failed on %s: %s" % (path, out.stderr.strip()))
    rep = json.loads(out.stdout)
    u = {int(n["id"][1:]): n["u"] for n in rep["nodes"]}
    r = {int(n["id"][1:]): n["r"] for n in rep["reactions"]}
    return u, r


# --- comparison -----------------------------------------------------------

def compare(pb, lp, fd):
    """Worst scaled difference per quantity class, and the classes over TOL."""
    lu, lr = lp
    fu, fr = fd
    nodes = range(1, len(pb["nodes"]) + 1)
    sup = [(n, d) for n in sorted(pb["reactions"]) for d in range(6) if pb["reactions"][n][d]]
    classes = {
        "translation": [(lu[n][c], fu[n][c]) for n in nodes for c in range(3)],
        "rotation": [(lu[n][c], fu[n][c]) for n in nodes for c in range(3, 6)],
        "reaction_force": [(lr.get(n, [0.0] * 6)[d], fr[n][d]) for n, d in sup if d < 3],
        "reaction_moment": [(lr.get(n, [0.0] * 6)[d], fr[n][d]) for n, d in sup if d >= 3],
    }
    worst, bad = {}, []
    for name, pairs in classes.items():
        if not all(math.isfinite(a) and math.isfinite(b) for a, b in pairs):
            worst[name] = float("nan")
            bad.append(name)
            continue
        floor = FLOOR[name]
        pairs = [(a if abs(a) >= floor else 0.0, b if abs(b) >= floor else 0.0)
                 for a, b in pairs]
        ref = max([max(abs(a), abs(b)) for a, b in pairs] or [0.0])
        if ref == 0.0:
            worst[name] = None  # nothing above the print floor on either side
            continue
        w = max(abs(a - b) for a, b in pairs) / ref
        worst[name] = w
        if w > TOL:
            bad.append(name)
    return worst, bad


def check_problem(lp_exe, f3_exe, pb, deck, wd, label, verbose):
    """Solve every load case both ways. Returns (disagreeing, compared): a case
    with nothing above the print floor on either side is not counted as
    compared."""
    fd = run_frame3dd(f3_exe, deck, wd)
    if len(fd) != len(pb["cases"]):
        raise RuntimeError("%s: Frame3DD reported %d load cases, the deck has %d"
                           % (label, len(fd), len(pb["cases"])))
    nbad = compared = 0
    for i, c in enumerate(pb["cases"]):
        lp = run_loadpath(lp_exe, pb, c, wd, "%d" % (i + 1))
        worst, bad = compare(pb, lp, fd[i])
        empty = all(w is None for w in worst.values())
        nbad += bool(bad)
        compared += not empty
        if verbose or bad:
            print("%s case %d: %2d nodes %3d members  %s  %s" % (
                label, i + 1, len(pb["nodes"]), len(pb["elements"]),
                "DISAGREE" if bad else ("no data " if empty else "agree   "),
                "  ".join("%s %s" % (k, "-" if w is None else "%.2e" % w)
                          for k, w in worst.items())))
    return nbad, compared


def run_random(lp_exe, f3_exe, frames, seed, inject_defect, verbose):
    disagree = 0
    with tempfile.TemporaryDirectory() as wd:
        for k in range(frames):
            pb = make_problem(random.Random(seed * 100003 + k))
            deck = os.path.join(wd, "f3dd_in.csv")
            write_deck(pb, deck, inject_defect)
            nbad, compared = check_problem(lp_exe, f3_exe, pb, deck, wd,
                                           "frame %2d" % k, verbose)
            if nbad or compared != len(pb["cases"]):
                disagree += 1
    return disagree


def find_frame3dd(given):
    if given:
        return given if os.access(given, os.X_OK) else None
    return shutil.which("frame3dd")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--loadpath", required=True, help="path to the loadpath CLI")
    ap.add_argument("--frame3dd", help="path to the frame3dd binary (default: PATH)")
    ap.add_argument("--deck", nargs="+", help="Frame3DD input decks to compare")
    ap.add_argument("--frames", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    f3 = find_frame3dd(a.frame3dd)
    if f3 is None:
        print("SKIP: no frame3dd binary (--frame3dd PATH, or put it on PATH)")
        return SKIP
    if a.self_test:
        n = run_random(a.loadpath, f3, 3, a.seed, True, a.verbose)
        if n == 3:
            print("self-test: injected E defect detected in 3/3 frames")
            return 0
        print("self-test FAILED: injected defect detected in only %d/3 frames" % n)
        return 1
    if a.deck:
        bad = 0
        for path in a.deck:
            name = os.path.basename(path)
            try:
                pb = read_deck(path)
            except NotComparable as why:
                print("%s: not comparable, skipped (%s)" % (name, why))
                continue
            except (ValueError, StopIteration, IndexError, TypeError):
                print("%s: not a readable Frame3DD deck, skipped" % name)
                continue
            with tempfile.TemporaryDirectory() as wd:
                try:
                    nbad, compared = check_problem(a.loadpath, f3, pb, path, wd, name,
                                                   a.verbose)
                except RuntimeError as err:
                    print("%s: ERROR %s" % (name, err))
                    bad += 1
                    continue
            if nbad:
                bad += 1
            elif compared == 0:
                print("%s: not compared, every result is below the print floor" % name)
            else:
                print("%s: %d of %d load cases agree to %.0e%s%s" % (
                    name, compared, len(pb["cases"]), TOL,
                    "" if compared == len(pb["cases"]) else
                    " (the rest are below the print floor)",
                    " (geometric stiffness switched off)" if pb["geom"] else ""))
        return 1 if bad else 0
    n = run_random(a.loadpath, f3, a.frames, a.seed, False, a.verbose)
    print("%d/%d frames agree to %.0e in all three load cases (seed %d)"
          % (a.frames - n, a.frames, TOL, a.seed))
    return 1 if n else 0


if __name__ == "__main__":
    sys.exit(main())
