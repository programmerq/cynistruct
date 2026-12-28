#!/usr/bin/env python3
"""Cross-solver comparison: loadpath against PyNite on a family of random frames.

What this does: generates seeded random 3D space frames (jittered grid nodes,
grid-line members plus bracing diagonals, fixed base, mixed isotropic and
non-isotropic sections, node loads, and uniform, partial and trapezoidal member
loads in both global and member-local directions), writes each as a loadpath
model YAML, solves it with the real loadpath CLI (`loadpath --solve`) and with
PyNite, and compares every node displacement and every support reaction.

What it deliberately does NOT do:
  * Run in CI. PyNite is a pip dependency and this repository's CI installs
    nothing; the CTest entry skips (exit 77) when PyNite is missing.
  * Compare shear-deformable members, joint springs, member strains or skew
    supports. PyNite's member is Euler-Bernoulli with no thermal or skew-support
    input, so those features have no counterpart there. They are checked
    against closed forms and Code_Aster in the C++ suite instead.
  * Establish the beam theory. PyNite's local stiffness is the same 12x12
    Euler-Bernoulli element (docs/validation.md, "Independence caveat"); what
    this corroborates is assembly, the member triad, DOF mapping, support
    partitioning, consistent span-load vectors and reaction recovery.

Local axes. The two codes build different default member triads, so for every
member this script computes loadpath's default triad (beam_element.hpp
directionCosines: Gram-Schmidt on reference +Z, least-aligned-axis fallback)
and sets PyNite's member `rotation` so that PyNite's triad equals it. The
alignment is then read back from PyNite's own Member3D.T() and checked to
1e-12; a mismatch aborts the run rather than comparing unlike sections.

Agreement: each quantity class (translations, rotations, reaction forces,
reaction moments) must agree to TOL times the largest magnitude of that class
in the frame. The loadpath JSON report prints 12 significant digits, which sets
the floor; TOL = 1e-8 leaves two decades above it.

Usage:
  pynite_compare.py --loadpath build/loadpath [--frames 25] [--seed 1]
  pynite_compare.py --loadpath build/loadpath --self-test

--self-test runs the same comparison with one deliberate defect injected on the
PyNite side (one member's E scaled by 1.001) and exits 0 only if the comparison
reports DISAGREE for it. Exit codes: 0 agree (or self-test caught the defect),
1 disagree (or self-test missed it), 77 PyNite not installed.

@design 2026-10-13 - scripted replacement for the hand-run PyNite transcript
(docs/TODO.md sections 4 and 5).
"""

import argparse
import json
import math
import os
import random
import subprocess
import sys
import tempfile

SKIP = 77
TOL = 1e-8


# --- small vector helpers -------------------------------------------------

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
    n = math.sqrt(dot(a, a))
    return scale(a, 1.0 / n)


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
    ez = cross(ex, ey)
    return ex, ey, ez


# --- random frame generator -----------------------------------------------

def make_frame(rng):
    """A seeded random frame as plain data (no solver specifics)."""
    nx, ny, nz = rng.randint(2, 3), rng.randint(1, 2), rng.randint(1, 3)
    bay = [rng.uniform(800, 1600), rng.uniform(700, 1400), rng.uniform(600, 1200)]
    nodes = {}
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                jit = 0.0 if k == 0 else 0.15
                p = [i * bay[0] + rng.uniform(-jit, jit) * bay[0],
                     j * bay[1] + rng.uniform(-jit, jit) * bay[1],
                     k * bay[2] + (0.0 if k == 0 else rng.uniform(-jit, jit) * bay[2])]
                nodes["N%d_%d_%d" % (i, j, k)] = p
    sections = []
    for s in range(3):
        a = rng.uniform(400, 2500)
        iy = rng.uniform(1e5, 2e6)
        iz = iy if s == 0 else rng.uniform(1e5, 2e6)  # s0 isotropic, others not
        sections.append({"id": "S%d" % s, "A": a, "Iy": iy, "Iz": iz,
                         "J": rng.uniform(5e4, 2e6)})
    materials = [{"id": "M0", "E": 70000.0, "G": 26000.0},
                 {"id": "M1", "E": 200000.0, "G": 77000.0}]

    def nm(i, j, k):
        return "N%d_%d_%d" % (i, j, k)

    pairs = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                if i < nx and k > 0:
                    pairs.append((nm(i, j, k), nm(i + 1, j, k)))
                if j < ny and k > 0:
                    pairs.append((nm(i, j, k), nm(i, j + 1, k)))
                if k < nz:
                    pairs.append((nm(i, j, k), nm(i, j, k + 1)))
                if i < nx and k < nz and rng.random() < 0.4:
                    pairs.append((nm(i, j, k), nm(i + 1, j, k + 1)))
                if j < ny and k < nz and rng.random() < 0.3:
                    pairs.append((nm(i, j + 1, k), nm(i, j, k + 1)))
    members = []
    for n, (a, b) in enumerate(pairs):
        if rng.random() < 0.5:
            a, b = b, a  # both member senses, so triads point both ways
        members.append({"id": "E%d" % n, "i": a, "j": b,
                        "section": rng.choice(sections)["id"],
                        "material": rng.choice(materials)["id"]})
    supports = [n for n in nodes if n.endswith("_0")]
    free = [n for n in nodes if not n.endswith("_0")]
    loads = []
    for n in rng.sample(free, min(len(free), 4)):
        loads.append({"node": n,
                      "F": [rng.uniform(-3000, 3000) for _ in range(3)],
                      "M": [rng.uniform(-2e5, 2e5) for _ in range(3)]})
    mloads = []
    length = {m["id"]: math.dist(nodes[m["i"]], nodes[m["j"]]) for m in members}
    for m in rng.sample(members, min(len(members), 6)):
        L = length[m["id"]]
        kind = rng.choice(["uniform", "partial", "trapezoid"])
        a, b = 0.0, L
        if kind != "uniform":
            a = rng.uniform(0.0, 0.4) * L
            b = rng.uniform(0.6, 1.0) * L
        w1 = [rng.uniform(-3.0, 3.0) for _ in range(3)]
        w2 = [rng.uniform(-3.0, 3.0) for _ in range(3)] if kind == "trapezoid" else list(w1)
        mloads.append({"member": m["id"], "local": rng.random() < 0.5,
                       "a": a, "b": b, "w1": w1, "w2": w2})
    return {"nodes": nodes, "sections": sections, "materials": materials,
            "members": members, "supports": supports, "loads": loads,
            "member_loads": mloads}


# --- loadpath side --------------------------------------------------------

def g17(x):
    return repr(float(x))


def to_yaml(fr):
    o = ["units: {force: N, length: mm, stress: MPa}", "materials:"]
    for m in fr["materials"]:
        nu = m["E"] / (2.0 * m["G"]) - 1.0
        o.append("  - {id: %s, E_MPa: %s, poisson: %s, G_MPa: %s}"
                 % (m["id"], g17(m["E"]), g17(nu), g17(m["G"])))
    o.append("sections:")
    for s in fr["sections"]:
        o.append("  - {id: %s, A_mm2: %s, Iy_mm4: %s, Iz_mm4: %s, J_mm4: %s}"
                 % (s["id"], g17(s["A"]), g17(s["Iy"]), g17(s["Iz"]), g17(s["J"])))
    o.append("nodes:")
    for n, p in fr["nodes"].items():
        o.append("  - {id: %s, x: %s, y: %s, z: %s}" % (n, g17(p[0]), g17(p[1]), g17(p[2])))
    o.append("members:")
    for m in fr["members"]:
        o.append("  - {id: %s, from: %s, to: %s, section: %s, material: %s}"
                 % (m["id"], m["i"], m["j"], m["section"], m["material"]))
    o.append("supports:")
    for n in fr["supports"]:
        o.append("  - {node: %s, fix: [true, true, true, true, true, true]}" % n)
    o.append("loads:")
    for ld in fr["loads"]:
        F, M = ld["F"], ld["M"]
        o.append("  - {node: %s, Fx: %s, Fy: %s, Fz: %s, Mx: %s, My: %s, Mz: %s}"
                 % (ld["node"], g17(F[0]), g17(F[1]), g17(F[2]),
                    g17(M[0]), g17(M[1]), g17(M[2])))
    o.append("member_loads:")
    for ml in fr["member_loads"]:
        w1, w2 = ml["w1"], ml["w2"]
        o.append("  - {member: %s, frame: %s, a: %s, b: %s, wx: %s, wy: %s, wz: %s, "
                 "wx2: %s, wy2: %s, wz2: %s}"
                 % (ml["member"], "local" if ml["local"] else "global",
                    g17(ml["a"]), g17(ml["b"]), g17(w1[0]), g17(w1[1]), g17(w1[2]),
                    g17(w2[0]), g17(w2[1]), g17(w2[2])))
    return "\n".join(o) + "\n"


def run_loadpath(exe, fr, workdir, tag):
    path = os.path.join(workdir, "frame_%s.yaml" % tag)
    with open(path, "w") as f:
        f.write(to_yaml(fr))
    out = subprocess.run([exe, "--solve", path], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError("loadpath --solve failed on %s: %s" % (path, out.stderr.strip()))
    rep = json.loads(out.stdout)
    u = {n["id"]: n["u"] for n in rep["nodes"]}
    r = {n["id"]: n["r"] for n in rep["reactions"]}
    return u, r


# --- PyNite side ----------------------------------------------------------

def run_pynite(fr, inject_defect=False):
    from Pynite import FEModel3D

    m = FEModel3D()
    for mat in fr["materials"]:
        nu = mat["E"] / (2.0 * mat["G"]) - 1.0
        m.add_material(mat["id"], mat["E"], mat["G"], nu, 0.0)
    if inject_defect:
        bad = fr["members"][0]
        mat = next(x for x in fr["materials"] if x["id"] == bad["material"])
        nu = mat["E"] / (2.0 * mat["G"]) - 1.0
        m.add_material("DEFECT", mat["E"] * 1.001, mat["G"], nu, 0.0)
    for s in fr["sections"]:
        m.add_section(s["id"], s["A"], s["Iy"], s["Iz"], s["J"])
    for n, p in fr["nodes"].items():
        m.add_node(n, p[0], p[1], p[2])
    for k, mem in enumerate(fr["members"]):
        matname = "DEFECT" if (inject_defect and k == 0) else mem["material"]
        m.add_member(mem["id"], mem["i"], mem["j"], matname, mem["section"])
        pm = m.members[mem["id"]]
        pi, pj = fr["nodes"][mem["i"]], fr["nodes"][mem["j"]]
        ex, ey, ez = loadpath_triad(pi, pj)
        T0 = pm.T()
        y0, z0 = list(T0[1, 0:3]), list(T0[2, 0:3])
        pm.rotation = math.degrees(math.atan2(dot(ey, z0), dot(ey, y0)))
        T = pm.T()
        for row, want in ((0, ex), (1, ey), (2, ez)):
            if max(abs(T[row, c] - want[c]) for c in range(3)) > 1e-12:
                raise RuntimeError("triad alignment failed on member %s" % mem["id"])
    for n in fr["supports"]:
        m.def_support(n, True, True, True, True, True, True)
    for ld in fr["loads"]:
        for d, v in zip(("FX", "FY", "FZ", "MX", "MY", "MZ"), ld["F"] + ld["M"]):
            m.add_node_load(ld["node"], d, v)
    for ml in fr["member_loads"]:
        dirs = ("Fx", "Fy", "Fz") if ml["local"] else ("FX", "FY", "FZ")
        for c in range(3):
            if ml["w1"][c] == 0.0 and ml["w2"][c] == 0.0:
                continue
            m.add_member_dist_load(ml["member"], dirs[c], ml["w1"][c], ml["w2"][c],
                                   ml["a"], ml["b"])
    m.analyze_linear(check_statics=False)
    u, r = {}, {}
    for n, node in m.nodes.items():
        u[n] = [node.DX["Combo 1"], node.DY["Combo 1"], node.DZ["Combo 1"],
                node.RX["Combo 1"], node.RY["Combo 1"], node.RZ["Combo 1"]]
        r[n] = [node.RxnFX["Combo 1"], node.RxnFY["Combo 1"], node.RxnFZ["Combo 1"],
                node.RxnMX["Combo 1"], node.RxnMY["Combo 1"], node.RxnMZ["Combo 1"]]
    return u, r


# --- comparison -----------------------------------------------------------

def compare(fr, lp, pn):
    """Worst scaled difference per quantity class, and the classes over TOL."""
    lu, lr = lp
    pu, pr = pn
    classes = {
        "translation": [(lu[n][c], pu[n][c]) for n in fr["nodes"] for c in range(3)],
        "rotation": [(lu[n][c], pu[n][c]) for n in fr["nodes"] for c in range(3, 6)],
        "reaction_force": [(lr.get(n, [0.0] * 6)[c], pr[n][c])
                           for n in fr["supports"] for c in range(3)],
        "reaction_moment": [(lr.get(n, [0.0] * 6)[c], pr[n][c])
                            for n in fr["supports"] for c in range(3, 6)],
    }
    worst, bad = {}, []
    for name, pairs in classes.items():
        # A NaN or infinity from either solver is a failure in its own right;
        # it would otherwise vanish inside max() or compare false against TOL.
        if not all(math.isfinite(a) and math.isfinite(b) for a, b in pairs):
            worst[name] = float("nan")
            bad.append(name)
            continue
        ref = max(max(abs(a), abs(b)) for a, b in pairs)
        if ref == 0.0:
            worst[name] = 0.0
            continue
        w = max(abs(a - b) for a, b in pairs) / ref
        worst[name] = w
        if w > TOL:
            bad.append(name)
    return worst, bad


def run(exe, frames, seed, inject_defect, verbose):
    """Returns the number of frames that disagree."""
    disagree = 0
    with tempfile.TemporaryDirectory() as wd:
        for k in range(frames):
            rng = random.Random(seed * 100003 + k)
            fr = make_frame(rng)
            lp = run_loadpath(exe, fr, wd, str(k))
            pn = run_pynite(fr, inject_defect)
            worst, bad = compare(fr, lp, pn)
            if bad:
                disagree += 1
            if verbose or bad:
                print("frame %2d: %2d nodes %3d members  %s  %s" % (
                    k, len(fr["nodes"]), len(fr["members"]),
                    "DISAGREE" if bad else "agree   ",
                    "  ".join("%s %.2e" % (c, w) for c, w in worst.items())))
    return disagree


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--loadpath", required=True, help="path to the loadpath CLI")
    ap.add_argument("--frames", type=int, default=25)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    try:
        import Pynite  # noqa: F401
    except ImportError:
        print("SKIP: PyNite not installed (pip install PyNiteFEA==3.0.0)")
        return SKIP
    if a.self_test:
        n = run(a.loadpath, 3, a.seed, True, a.verbose)
        if n == 3:
            print("self-test: injected E defect detected in 3/3 frames")
            return 0
        print("self-test FAILED: injected defect detected in only %d/3 frames" % n)
        return 1
    n = run(a.loadpath, a.frames, a.seed, False, a.verbose)
    print("%d/%d frames agree to %.0e (seed %d)" % (a.frames - n, a.frames, TOL, a.seed))
    return 1 if n else 0


if __name__ == "__main__":
    sys.exit(main())
