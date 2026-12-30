#!/usr/bin/env python3
"""Invented structures, run to see what the solver makes of them.

    python3 experiments/shapes.py [--out DIR] [name ...]

Builds each shape as a deck, twists it, bends it, and prints one table: mass,
torsional stiffness, bending stiffness, the factor on each load at which it first
buckles, and its lowest natural frequency with nothing holding it, then the same with its
panels riding along instead of drumming. Needs only build/loadpath. What was learned is in
docs/findings.md.

None of these is a real structure or a copy of one. Every one is steel, 2400 mm
long and 1200 mm wide unless its name says otherwise, with perfect joints.

  twist  the rear corners held, the front corners pushed up and down with a
         1000 N m couple; stiffness from the turn between the ends
In the table, `~` marks a frequency where a panel corner that nothing holds can
still drum, `loose` marks an estimate resting on an edge nothing holds, and
`coarse` a mesh too rough to trust the solve.

  bend   the four corners held up, 5000 N shared by the middle of the two sides;
         stiffness from the mean drop there
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
LOADPATH = os.path.join(HERE, "..", "build", "loadpath")
RHO = 7.85e-6  # kg/mm^3
L, W = 2400.0, 1200.0
COUPLE, PUSH = 1.0e6, 5000.0
SIZE = 75.0  # element size, mm


class Shape:
    def __init__(self):
        self.at, self.panels, self.members, self.shells, self.mass = {}, [], [], [], 0.0

    def node(self, name, *xyz):
        self.at[name] = tuple(float(v) for v in xyz)
        return name

    def panel(self, corners, t, size=SIZE):
        a, b, c, d = (self.at[k] for k in corners)
        self.panels.append((corners, size, t))
        u, v = [c[i] - a[i] for i in range(3)], [d[i] - b[i] for i in range(3)]
        cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        self.mass += 0.5 * math.hypot(*cross) * t * RHO

    def tube(self, a, b, h, w, t):
        self.members.append((a, b, h, w, t))
        self.mass += math.dist(self.at[a], self.at[b]) * 2 * t * (h + w - 2 * t) * RHO

    def meshes(self):
        """Divisions of each panel, raised until panels sharing an edge agree."""
        edge = lambda c, k: frozenset((c[k], c[(k + 1) % 4]))
        n, out = {}, [[1, 1] for _ in self.panels]
        changed = True
        while changed:
            changed = False
            for (c, size, _), m in zip(self.panels, out):
                for way in (0, 1):
                    pair = (edge(c, way), edge(c, way + 2))
                    want = max([m[way]] + [n.get(e, 1) for e in pair]
                               + [round(math.dist(*(self.at[k] for k in e)) / size) for e in pair])
                    if want != m[way] or any(n.get(e) != want for e in pair):
                        changed = True
                        m[way] = want
                        n.update({e: want for e in pair})
        return out

    def deck(self, supports, loads):
        o = ["units: {force: N, length: mm, stress: MPa}", "materials:",
             "  - {id: steel, E_MPa: 205000, poisson: 0.3, density_kg_m3: 7850}", "sections:"]
        tubes = sorted({m[2:] for m in self.members}) or [(10, 10, 1)]
        o += ["  - {id: s%d, shape: rect_tube, h_mm: %g, b_mm: %g, t_mm: %g}" % (i, *s) for i, s in enumerate(tubes)]
        o += ["nodes:"] + ["  - {id: %s, x: %.6f, y: %.6f, z: %.6f}" % (k, *p) for k, p in self.at.items()]
        if self.panels:
            o += ["panels:"] + ["  - {id: p%d, corners: [%s], mesh: [%d, %d], t_mm: %g, material: steel}"
                                % (i, ", ".join(c), *m, t) for i, ((c, _, t), m) in enumerate(zip(self.panels, self.meshes()))]
        if self.shells:
            o += ["shells:"] + ["  - {id: e%d, nodes: [%s], t_mm: %g, material: steel}" % (i, ", ".join(c), t)
                                for i, (c, t) in enumerate(self.shells)]
        o += ["members:"] if self.members else ["members: []"]
        o += ["  - {id: m%d, from: %s, to: %s, section: s%d, material: steel}" % (i, m[0], m[1], tubes.index(m[2:]))
              for i, m in enumerate(self.members)]
        o += (["supports:"] if supports else []) + ["  - {node: %s, fix: [%s]}" % (n, ", ".join("true" if c in f else "false" for c in "xyzXYZ"))
                              for n, f in supports]
        o += (["loads:"] if loads else []) + ["  - {node: %s, Fz: %.9g}" % l for l in loads]
        return "\n".join(o) + "\n"


# ---- the shapes. Corner nodes are RL RR FL FR, mid-side ML MR, mid-front FM.
def base(s, xs=(0, 600, 1200, 1800, 2400), z=0.0, tag=""):
    """Floor-level nodes: left, middle and right at each station."""
    for i, x in enumerate(xs):
        for side, y in (("L", -W / 2), ("C", 0), ("R", W / 2)):
            s.node("%s%s%d" % (tag, side, i), x, y, z)


def rails(s, h=100, w=50, t=2.0, n=4):
    for i in range(n):
        for side in "LR":
            s.tube("%s%d" % (side, i), "%s%d" % (side, i + 1), h, w, t)


def crosses(s, at=(0, 1, 2, 3, 4), h=100, w=50, t=2.0):
    for i in at:
        s.tube("L%d" % i, "C%d" % i, h, w, t)
        s.tube("C%d" % i, "R%d" % i, h, w, t)


def floor(s, t=0.8, a="", n=4):
    for i in range(n):
        for p, q in (("L", "C"), ("C", "R")):
            s.panel(["%s%s%d" % (a, p, i), "%s%s%d" % (a, p, i + 1), "%s%s%d" % (a, q, i + 1), "%s%s%d" % (a, q, i)], t)


def ladder():
    s = Shape(); base(s); rails(s); crosses(s)
    return s


def ladder_x():
    s = ladder()
    for i in range(4):
        for a, b in (("L%d" % i, "C%d" % (i + 1)), ("C%d" % i, "L%d" % (i + 1)), ("R%d" % i, "C%d" % (i + 1)), ("C%d" % i, "R%d" % (i + 1))):
            s.tube(a, b, 30, 30, 1.5)
    return s


def ladder_floor():
    s = ladder(); floor(s)
    return s


def walls(s, t, h, ends=True):
    base(s, z=h, tag="u")
    for i in range(4):
        for side in "LR":
            s.panel([side + str(i), side + str(i + 1), "u" + side + str(i + 1), "u" + side + str(i)], t)
    for i in (0, 4) if ends else ():
        for p, q in (("L", "C"), ("C", "R")):
            s.panel([p + str(i), q + str(i), "u" + q + str(i), "u" + p + str(i)], t)


def tidy(s):
    """Drop nodes nothing uses."""
    used = {n for p in s.panels for n in p[0]} | {n for m in s.members for n in m[:2]} | {n for e in s.shells for n in e[0]}
    s.at = {k: v for k, v in s.at.items() if k in used}
    return s


def tray():
    s = Shape(); base(s); floor(s, 1.0); walls(s, 1.0, 300)
    return tidy(s)


def closed_box(t=1.0):
    s = Shape(); base(s); floor(s, t); walls(s, t, 300); floor(s, t, "u")
    return s


def closed_box_no_ends():
    s = Shape(); base(s); floor(s, 1.0); walls(s, 1.0, 300, ends=False); floor(s, 1.0, "u")
    return s


def ribbed_box(t=1.0, rib=25):
    """The closed box with square tubes along every joint line."""
    s = closed_box(t)
    if not rib:
        return s
    for u in ("", "u"):
        for i in range(5):
            for p, q in (("L", "C"), ("C", "R")):
                s.tube("%s%s%d" % (u, p, i), "%s%s%d" % (u, q, i), rib, rib, 1.0)
            for p in "LCR":
                if i < 4:
                    s.tube("%s%s%d" % (u, p, i), "%s%s%d" % (u, p, i + 1), rib, rib, 1.0)
    for i in range(5):
        for p in "LR":
            s.tube("%s%d" % (p, i), "u%s%d" % (p, i), rib, rib, 1.0)
    return s


def body(roof=True, bulkheads=True, shear=0.8, glass=0.0, bow=False):
    """Floor, sills, waist, pillars, roof. Door openings are left open."""
    s = Shape(); base(s)
    rails(s, 120, 80, 1.5); crosses(s, h=60, w=60, t=1.2); floor(s, shear)
    waist, top = 550.0, 1150.0
    for i in (0, 1, 3, 4):
        for side, y in (("L", -W / 2), ("C", 0), ("R", W / 2)):
            s.node("w%s%d" % (side, i), 600 * i, y, waist)
    for i in (0, 3):                       # sides front and rear of the doors
        for side in "LR":
            s.panel([side + str(i), side + str(i + 1), "w%s%d" % (side, i + 1), "w%s%d" % (side, i)], shear)
            s.tube("w%s%d" % (side, i), "w%s%d" % (side, i + 1), 40, 40, 1.2)
    for i in (1, 3):                       # pillars up to the waist
        for side in "LR":
            s.tube("%s%d" % (side, i), "w%s%d" % (side, i), 60, 50, 1.5)
        for p, q in (("L", "C"), ("C", "R")):
            s.tube("w%s%d" % (p, i), "w%s%d" % (q, i), 40, 40, 1.2)
            if bulkheads:
                s.panel([p + str(i), q + str(i), "w%s%d" % (q, i), "w%s%d" % (p, i)], shear)
    if roof:
        for i, x in ((1, 900.0), (2, 1200.0), (3, 1500.0)):
            for side, y in (("L", -500.0), ("C", 0), ("R", 500.0)):
                s.node("t%s%d" % (side, i), x, y, top)
        for side in "LR":
            for i in (1, 3):
                s.tube("w%s%d" % (side, i), "t%s%d" % (side, i), 50, 40, 1.5)
            for i in (1, 2):
                s.tube("t%s%d" % (side, i), "t%s%d" % (side, i + 1), 50, 40, 1.5)
        for i in (1, 2):
            for p, q in (("L", "C"), ("C", "R")):
                s.panel(["t%s%d" % (p, i), "t%s%d" % (p, i + 1), "t%s%d" % (q, i + 1), "t%s%d" % (q, i)], shear)
        for i in (1, 2, 3) if bow else (1, 3):
            for p, q in (("L", "C"), ("C", "R")):
                s.tube("t%s%d" % (p, i), "t%s%d" % (q, i), *((40, 30, 1.2) if i != 2 else (20, 20, 1.0)))
                if glass and i != 2:
                    s.panel(["w%s%d" % (p, i), "w%s%d" % (q, i), "t%s%d" % (q, i), "t%s%d" % (p, i)], glass)
    return tidy(s)


def folded_floor(depth=60.0, folds=6):
    """The ladder's floor pleated along its length, same sheet thickness."""
    s = ladder()
    for i in range(4):
        n = 2 * folds
        for e in (i, i + 1):
            for k in range(1, n):
                if "f%d_%d" % (e, k) not in s.at:
                    s.node("f%d_%d" % (e, k), 600 * e, -W / 2 + W * k / n, -depth if k % 2 else 0)
        at = lambda e, k: "L%d" % e if k == 0 else "R%d" % e if k == n else "C%d" % e if k == n // 2 and n // 2 % 2 == 0 else "f%d_%d" % (e, k)
        for k in range(n):
            s.panel([at(i, k), at(i + 1, k), at(i + 1, k + 1), at(i, k + 1)], 0.8)
    return tidy(s)


def egg_crate(h=150.0):
    """No skin at all: upright sheets slotted together, 300 mm apart."""
    s = Shape()
    X, Y = range(9), range(5)
    for i in X:
        for j in Y:
            for k in (0, 1):
                s.node("g%d_%d_%d" % (i, j, k), 300 * i, -W / 2 + 300 * j, h * k)
    for i in X:
        for j in Y:
            for di, dj in ((1, 0), (0, 1)):
                if i + di < 9 and j + dj < 5:
                    a, b = "g%d_%d" % (i, j), "g%d_%d" % (i + di, j + dj)
                    s.panel([a + "_0", b + "_0", b + "_1", a + "_1"], 1.0, 75)
    s.alias = {"L0": "g0_0_0", "R0": "g0_4_0", "L4": "g8_0_0", "R4": "g8_4_0", "L2": "g4_0_0", "R2": "g4_4_0", "C4": "g8_2_0"}
    return s


def mobius(around=48, across=6, radius=600.0, width=300.0, t=3.0):
    """A band with one side and one edge."""
    s = Shape()
    def name(i, j):
        return "b%d_%d" % (i % around, j if i < around else across - j)
    for i in range(around):
        a = 2 * math.pi * i / around
        for j in range(across + 1):
            r = width * (j / across - 0.5)
            s.node(name(i, j), (radius + r * math.cos(a / 2)) * math.cos(a), (radius + r * math.cos(a / 2)) * math.sin(a), r * math.sin(a / 2))
    for i in range(around):
        for j in range(across):
            s.shells.append(((name(i, j), name(i + 1, j), name(i + 1, j + 1), name(i, j + 1)), t))
    s.no_twist = True  # it has no two ends to turn against each other
    s.mass = 2 * math.pi * radius * width * t * RHO
    q = around // 4
    s.alias = {"L0": "b0_0", "R0": "b%d_0" % (q // 2), "L4": "b%d_0" % (2 * q), "R4": "b%d_%d" % (2 * q, across),
               "L2": "b%d_3" % q, "R2": "b%d_3" % (3 * q), "C4": "b%d_3" % (2 * q)}
    return s


SHAPES = {
    "ladder": (ladder, "two rails, five crossmembers"),
    "ladder_x": (ladder_x, "ladder with crossed 30 mm tubes"),
    "ladder_floor": (ladder_floor, "ladder with a flat 0.8 mm floor"),
    "folded_floor": (folded_floor, "ladder with a pleated 0.8 mm floor"),
    "egg_crate": (egg_crate, "slotted upright sheets, no skin"),
    "mobius": (mobius, "a 3 mm band with one side, 1200 mm across, to see if it breaks anything"),
    "tray": (tray, "300 mm deep open tray, 1 mm"),
    "closed_box": (closed_box, "the tray with a lid"),
    "closed_box_no_ends": (closed_box_no_ends, "the same with both ends open"),
    "ribbed_box": (ribbed_box, "the closed box with 25 mm tubes at every joint line"),
    "body": (body, "crude car body, door openings open"),
    "body_roof_bow": (lambda: body(bow=True), "the body with a 20 mm tube across the middle of its roof"),
    "body_no_roof": (lambda: body(roof=False), "the body without its roof"),
    "body_no_bulkheads": (lambda: body(bulkheads=False), "the body without bulkheads"),
    "body_glazed": (lambda: body(glass=0.8), "the body with sheet in both screens"),
}


def run(args, path):
    r = subprocess.run([LOADPATH] + args + [path], capture_output=True, text=True)
    line = [l for l in r.stdout.splitlines() if l.startswith("{")]
    if not line:
        raise RuntimeError(r.stderr.strip() or r.stdout)
    return json.loads(line[-1]), r.stdout


def measure(name, s, out):
    n = getattr(s, "alias", {k: k for k in ("L0", "R0", "L4", "R4", "L2", "R2", "C4")})
    P = COUPLE / W
    decks = {
        "twist": s.deck([(n["L0"], "xyz"), (n["R0"], "xz"), (n["C4"], "yz")], [(n["R4"], P), (n["L4"], -P)]),
        "bend": s.deck([(n["L0"], "xyz"), (n["R0"], "xz"), (n["L4"], "yz"), (n["R4"], "z")],
                       [(n["L2"], -PUSH / 2), (n["R2"], -PUSH / 2)])}
    row = {"mass": s.mass}
    for case, text in decks.items():
        path = os.path.join(out, "%s_%s.yaml" % (name, case))
        with open(path, "w") as f:
            f.write(text)
        report, _ = run(["--solve"], path)
        u = {d["id"]: d["u"] for d in report["nodes"]}
        if case == "twist":
            turn = (u[n["R4"]][2] - u[n["L4"]][2]) / W
            row["GJ"] = COUPLE / 1000 / math.degrees(turn)
        else:
            row["K"] = PUSH / -((u[n["L2"]][2] + u[n["R2"]][2]) / 2)
        b, text = run(["--modes", "1", "--buckling"], path)
        if case == "twist" and getattr(s, "no_twist", False):
            row["GJ"] = math.nan
        row[case + "_buckle"] = b["modes"][0]["factor"] if b["modes"] else math.inf
        row[case + "_where"] = b["modes"][0]["at"] if b["modes"] else ""
        row[case + "_coarse"] = b["coarse_panels"]
        row[case + "_loose"] = any(not p["edges_held"] for p in report.get("panels", []))
        est = [p["buckling_factor"] for p in report.get("panels", []) if p["buckling_factor"]]
        row[case + "_panel"] = min(est) if est else math.inf
    path = os.path.join(out, name + "_free.yaml")
    with open(path, "w") as f:
        f.write(s.deck([], []))
    v, _ = run(["--modes", "1", "--frequencies"], path)
    row["hz"] = v["modes"][0]["hz"] if v["trustworthy"] else math.nan
    row["hz_where"] = v["modes"][0]["at"]
    row["body_hz"], row["body_loose"] = math.nan, 0
    if s.panels:
        b, _ = run(["--modes", "1", "--frequencies", "--no-drumming"], path)
        row["body_hz"], row["body_loose"] = b["modes"][0]["hz"] if b["trustworthy"] else math.nan, b["loose_corners"]
    assert abs(v["mass_kg"] / s.mass - 1) < 0.02 or name == "mobius", (name, v["mass_kg"], s.mass)
    return row


def main():
    ap = argparse.ArgumentParser(description="Run the invented structures.")
    ap.add_argument("--out", help="keep the decks here")
    ap.add_argument("names", nargs="*", help=", ".join(SHAPES))
    a = ap.parse_args()
    if not os.path.exists(LOADPATH):
        sys.exit("build/loadpath is missing: run make first")
    out = a.out or tempfile.mkdtemp(prefix="shapes_")
    os.makedirs(out, exist_ok=True)
    print("%-20s %7s %9s %9s %9s %6s %7s | first buckle, times the load: solve (one panel alone)" % ("", "kg", "N m/deg", "per kg", "N/mm", "Hz", "body Hz"))
    for name in a.names or SHAPES:
        r = measure(name, SHAPES[name][0](), out)
        bit = lambda c: "%s %.3g (%.3g)%s" % (c, r[c + "_buckle"], r[c + "_panel"], (" loose" if r[c + "_loose"] else "") + (" coarse" if r[c + "_coarse"] else ""))
        print("%-20s %7.1f %9.0f %9.1f %9.0f %6.1f %6.1f%s | %-28s %s" % (name, r["mass"], r["GJ"], r["GJ"] / r["mass"], r["K"], r["hz"], r["body_hz"], "~" if r["body_loose"] else " ", bit("twist"), bit("bend")), flush=True)


if __name__ == "__main__":
    main()
