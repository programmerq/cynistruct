#!/usr/bin/env python3
"""A rough convertible windshield frame, loaded upside down, with and without its glass.

    python3 experiments/windshield_frame.py            # every table; about a minute
    python3 experiments/windshield_frame.py --check    # the checks alone
    python3 experiments/windshield_frame.py --write F  # the deck with glass, to F

APPROXIMATE. About the size of a first-generation Mazda MX-5 Miata (NA, 1989 to 1997), but not
a model of one: no drawing or measurement of its frame was found. Only two numbers are the car's:

  glass      1383 x 660 mm, part MA1787: NAGS price guide, August 2012, p. 97,
             https://doczz.net/doc/3654569/windscreen
  weight     990 kg, Motor Trend, First Test, 1990,
             https://www.motortrend.com/features/1989-mazda-mx-5-miata

Everything in SHAPE below is a guess, and VARIANTS shows what each guess is worth. What is NOT
modelled: the soft top and its latches, doors, cowl panel and floor; glass
cracking, the bead tearing and metal yielding, past which none of this holds. The hinge pillars
are clamped at the sill. So compare rows with each other; do not read one as a car's strength.

Glass and bead: float glass 70 GPa, 0.2, 2500 kg/m3 (EN 572-1:2012, Table 1); PVB 1.1 MPa in shear at 25 C and 30 s (A Comparison of Different
Methodologies for PVB Interlayer Modulus Characterization, Challenging Glass 5, 2016, Table 2);
urethane 2.5 MPa in shear, from adhesive data sheets that give 2.0 to 3.0 (Sikaflex-250 DB-1R and DM-8,
Teroson Bond 30). A bead that keeps its volume is stiffer pulled than sheared by 4(1 + (w/2h)^2): Gent
and Lindley, Proc. IMechE 173 (1959), 111-122, doi:10.1243/PIME_PROC_1959_173_022_02. Paywalled; not read.

--check demonstrated failing 2027-01-01: a tenth of the bead taken away, a fifth of the interlayer's
stiffness taken away, and hinge pillars given the windshield pillar's section, each in turn.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

LOADPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build", "loadpath")
PVB_PULL = 500.0      # MPa, pulled across its thickness. A guess: it keeps its volume, so far above its shear; only has to be stiff
WEIGHT = 990 * 9.80665
WIDE, SLOPE = 1383.0, 660.0            # the glass
SHAPE = dict(
    rake=40.0,                         # glass from the horizontal, degrees
    top=1180.0,                        # glass width at the header, mm
    bow=80.0,                          # middle of the glass, header and cowl ahead of their ends, mm
    pillar=(55.0, 1.8), header=(40.0, 1.0), cowl=(80.0, 1.0), hinge=(90.0, 1.5),   # square tubes: side, wall
    hinge_high=450.0,                  # cowl above the clamped sill
    fy=240.0,                          # mild steel sheet, MPa
    ply=2.1, pvb=0.76, pvb_G=1.1,      # the usual windshield of the time
    bead_w=10.0, bead_h=7.0, bead_G=2.5, glass=True, nx=24, ny=12,
    apart=False)                       # the two plies as sheets of their own, for buckling; see run()
GLASS_MPA = 45.0     # annealed float glass in bending, 5 % break: Guidance for European Structural Design of Glass Components,
                     # JRC 86637 (2014), Code Review No. 6
BEAD_MPA = 4.0       # lap shear strength, Sikaflex-250 DB-1R data sheet, the lowest of those read
PITCH, ROLL = math.radians(5), math.radians(25)
# 49 CFR 571.216a S7.3: front edge 5 degrees low, outboard edge 25 degrees low. It pushes in, down and REARWARD.
PUSH = {"both": (0.0, 0.0, -1.0), "corner": (math.sin(PITCH) * math.cos(ROLL), math.sin(ROLL), -math.cos(PITCH) * math.cos(ROLL)),
        "sideways": (0.0, 1.0, 0.0)}      # not a rollover; shows what the glass is good at


def deck(**change):
    """The deck. X rearward, Y right, Z up, so upside down is a push in -Z on the header's ends."""
    s = dict(SHAPE, **change)
    a, nx, ny = math.radians(s["rake"]), s["nx"], s["ny"]
    t = 2 * s["ply"] + s["pvb"]
    lift = s["pillar"][0] / 2 + s["bead_h"] + (s["ply"] if s["apart"] else t) / 2     # frame centreline to glass middle, or to the inner ply's
    up, out = (math.cos(a), 0, math.sin(a)), (-math.sin(a), 0, math.cos(a))

    def at(i, j, off):
        half = (WIDE + (s["top"] - WIDE) * j / ny) / 2
        return [SLOPE * j / ny * up[0] + off * out[0] - s["bow"] * (1 - (2 * i / nx - 1) ** 2), half * (2 * i / nx - 1), s["hinge_high"] + SLOPE * j / ny * up[2] + off * out[2]]
    rim = [(i, 0) for i in range(nx)] + [(nx, j) for j in range(ny)] + [(i, ny) for i in range(nx, 0, -1)] + [(0, j) for j in range(ny, 0, -1)]
    o = ["# Approximate convertible windshield frame. Written by experiments/windshield_frame.py, which says what is guessed.",
         "archetype: windshield_frame", "units: {force: N, length: mm, stress: MPa}", "materials:",
         "  - {id: steel, E_MPa: 206000, poisson: 0.3, density_kg_m3: 7850, yield_MPa: %g}" % s["fy"]]
    if s["glass"]:
        o += ["  - {id: glass, E_MPa: 70000, poisson: 0.2, density_kg_m3: 2500}",
              "  - {id: pvb, E_MPa: %.6g, poisson: 0.49, density_kg_m3: 1070}" % (2 * 1.49 * s["pvb_G"]), "laminates:",
              "  - {id: ws, plies: [{material: glass, t_mm: %g}, {material: pvb, t_mm: %g}, {material: glass, t_mm: %g}]}" % (s["ply"], s["pvb"], s["ply"])]
    o += ["sections:"] + ["  - {id: %s, shape: rect_tube, h_mm: %g, b_mm: %g, t_mm: %g}" % (k, s[k][0], s[k][0], s[k][1]) for k in ("pillar", "header", "cowl", "hinge")]
    if s["glass"]:
        o += ["  - {id: arm, shape: rect_bar, h_mm: 40, b_mm: 40}"]
    o += ["nodes:"] + ["  - {id: f%d_%d, x: %.6f, y: %.6f, z: %.6f}" % (i, j, *at(i, j, 0)) for i, j in rim]
    o += ["  - {id: sill%d, x: 0, y: %.6f, z: 0}" % (i, at(i, 0, 0)[1]) for i in (0, nx)]
    if s["glass"]:
        o += ["  - {id: g%d_%d, x: %.6f, y: %.6f, z: %.6f}" % (i, j, *at(i, j, lift)) for j in range(ny + 1) for i in range(nx + 1)]
    if s["glass"] and s["apart"]:
        o += ["  - {id: h%d_%d, x: %.6f, y: %.6f, z: %.6f}" % (i, j, *at(i, j, lift + s["ply"] + s["pvb"])) for j in range(ny + 1) for i in range(nx + 1)]
    o += ["members:"]
    for k, (p, q) in enumerate(zip(rim, rim[1:] + rim[:1])):
        part = "cowl" if p[1] == q[1] == 0 else "header" if p[1] == q[1] == ny else "pillar"
        o.append("  - {id: %s_%d, from: f%d_%d, to: f%d_%d, section: %s, material: steel}" % (part, k, *p, *q, part))
    o += ["  - {id: hinge_%d, from: sill%d, to: f%d_0, section: hinge, material: steel}" % (i, i, i) for i in (0, nx)]
    if s["glass"]:
        factor = 4 * (1 + (s["bead_w"] / 2 / s["bead_h"]) ** 2)
        for k, p in enumerate(rim):
            share = sum(math.dist(at(*p, 0), at(*q, 0)) for q in (rim[k - 1], rim[(k + 1) % len(rim)])) / 2
            shear = s["bead_G"] * s["bead_w"] / s["bead_h"] * share
            turn = factor * shear * s["bead_w"] ** 2 / 12
            o.append("  - {id: bead_%d, from: f%d_%d, to: g%d_%d, section: arm, material: steel, joint: {end1: {}, end2: {ka: %.8g, ksy: %.8g, ksz: %.8g, krx: %.8g, kry: %.8g, krz: %.8g}}}"
                     % (k, *p, *p, factor * shear, shear, shear, turn, turn, turn))
        made = "laminate: ws, direction: [0, 1, 0]" if not s["apart"] else "t_mm: %g, material: glass" % s["ply"]
        if s["apart"]:
            for j in range(ny + 1):
                for i in range(nx + 1):
                    wide = math.dist(at(0, j, 0), at(nx, j, 0)) / nx * (0.5 if i in (0, nx) else 1)
                    area = wide * SLOPE / ny * (0.5 if j in (0, ny) else 1)
                    slip, pull = s["pvb_G"] * area / s["pvb"], PVB_PULL * area / s["pvb"]
                    o.append("  - {id: pvb_%d_%d, from: g%d_%d, to: h%d_%d, section: arm, material: steel, joint: {end1: {}, end2: {ka: %.8g, ksy: %.8g, ksz: %.8g, krx: 0, kry: 0, krz: 0}}}"
                             % (i, j, i, j, i, j, pull, slip, slip))
        o += ["shells:"] + ["  - {id: %s%d_%d, nodes: [%s%d_%d, %s%d_%d, %s%d_%d, %s%d_%d], %s}"
                            % (c, i, j, c, i, j, c, i + 1, j, c, i + 1, j + 1, c, i, j + 1, made) for c in ("gh" if s["apart"] else "g") for j in range(ny) for i in range(nx)]
    o += ["supports:"] + ["  - {node: sill%d, fix: [true, true, true, true, true, true]}" % i for i in (0, nx)] + ["loads:"]
    for case, ends in (("both", (0, nx)), ("corner", (0,)), ("sideways", (0,))):
        o += ["  - {node: f%d_%d, Fx: %.6f, Fy: %.6f, Fz: %.6f, case: %s}" % (i, ny, *(WEIGHT / len(ends) * v for v in PUSH[case]), case) for i in ends]
    o += ["combinations:"] + ["  - {id: %s_1g, factors: {%s: 1}}" % (c, c) for c in PUSH]
    return "\n".join(o) + "\n", s


def call(path, mode, case):
    r = subprocess.run([LOADPATH, mode, path, "--combination", case + "_1g"], capture_output=True, text=True)
    if r.returncode:
        sys.exit("loadpath failed: " + r.stderr + r.stdout[-500:])
    return r.stdout


def run(case, buckle=True, **change):
    """One car weight on the frame: stiffness along the push, and the multiples of it that do harm."""
    text, s = deck(**change)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "frame.yaml")
        with open(path, "w") as f:
            f.write(text)
        out = call(path, "--solve", case)
        if buckle:
            # As one layered sheet the soft middle lets the pane ripple at ever shorter waves, which the plies' own
            # bending stops in life: its factor fell from 8 to 1.9 on finer meshes. So each ply is a sheet here.
            with open(path, "w") as f:
                f.write(deck(**dict(change, apart=True))[0])
            folds = call(path, "--buckling", case)
    j = json.loads(out[out.index("{"):])
    u = {n["id"]: n["u"] for n in j["nodes"]}
    ends = ["f0_%d" % s["ny"]] + (["f%d_%d" % (s["nx"], s["ny"])] if case == "both" else [])
    move = sum(sum(v * n for v, n in zip(u[e], PUSH[case])) for e in ends) / len(ends)
    metal = [m for m in j["members"] if not m["id"].startswith(("bead", "pvb"))]
    worst = max(metal, key=lambda m: m["combined_utilization"])
    r = dict(k=WEIGHT / move, metal=1 / worst["combined_utilization"], where=worst["id"].split("_")[0], u=u, raw=j)
    if buckle:
        r["folds"] = json.loads(folds[folds.index("{"):])["modes"][0]["factor"]
    if s["glass"]:
        r["glass"] = GLASS_MPA / max(tension(q, s) for q in j["shells"])
        side = dict(re.findall(r"id: (bead_\d+),.*? ksy: ([\d.e+]+)", text))
        shear = [math.hypot(m["shear_y"], m["shear_z"]) / (float(side[m["id"]]) * s["bead_h"] / s["bead_G"]) for m in j["members"] if m["id"] in side]
        r["bead"] = BEAD_MPA / max(shear)
    return r


def tension(q, s):
    """Highest pull in the glass at a sheet's middle, MPa: the two plies, bending together."""
    t = 2 * s["ply"] + s["pvb"]
    best = 0.0
    for face in (1, -1):
        x, y, xy = (n / (2 * s["ply"]) + face * m * 6 * t / (t ** 3 - s["pvb"] ** 3) for n, m in zip(q["N"], q["M"]))
        best = max(best, (x + y) / 2 + math.hypot((x - y) / 2, xy))
    return best


def check():
    """Against sums done by hand. Returns the worst miss."""
    miss = []
    # Flat frame, no glass, both ends pressed: each pillar is a cantilever on a cantilever.
    r, s, E = run("both", buckle=False, glass=False, bow=0.0, top=WIDE), SHAPE, 206000.0
    tube = lambda b, t: ((b ** 4 - (b - 2 * t) ** 4) / 12, b * b - (b - 2 * t) ** 2)
    (Ip, Ap), (Ih, Ah), a, P, H = tube(*s["pillar"]), tube(*s["hinge"]), math.radians(s["rake"]), WEIGHT / 2, s["hinge_high"]
    reach = SLOPE * math.cos(a)
    move = P / E * (reach ** 2 * SLOPE / (3 * Ip) + math.sin(a) ** 2 * SLOPE / Ap + reach ** 2 * H / Ih + H / Ah)
    miss.append(("bare frame, stiffness", r["k"] / (2 * P / move)))
    miss.append(("bare frame, first yield", r["metal"] / (s["fy"] / (P * reach * s["hinge"][0] / 2 / Ih + P / Ah) if r["where"] == "hinge" else
                                                          s["fy"] / (P * reach * s["pillar"][0] / 2 / Ip + P * math.sin(a) / Ap))))
    # The frame held still, no bow, and the glass pushed: sideways by its edge, where the bead alone gives, then
    # square to its face in one half wave each way, on a bead too narrow to clamp its edge.
    def held(push, **change):
        text, s = deck(bow=0.0, top=WIDE, **change)
        nx, ny, a = s["nx"], s["ny"], math.radians(s["rake"])
        rim = [(i, j) for j in range(ny + 1) for i in range(nx + 1) if i in (0, nx) or j in (0, ny)]
        wave = {(i, j): math.sin(math.pi * i / nx) * math.sin(math.pi * j / ny) for j in range(1, ny) for i in range(1, nx)}
        v = (0, 1, 0) if push == "along" else (math.sin(a), 0, -math.cos(a))
        load = {g: 1000 / len(rim) for g in rim} if push == "along" else {g: 0.001 * f * WIDE * SLOPE / nx / ny for g, f in wave.items()}
        text = re.sub(r"(?s)supports:.*", "", re.sub(r"(?m)^  - \{id: (sill|hinge_).*\n", "", text)) + "supports:\n"
        text += "".join("  - {node: f%d_%d, fix: [true, true, true, true, true, true]}\n" % g for g in rim) + "loads:\n"
        text += "".join("  - {node: g%d_%d, Fx: %.9g, Fy: %.9g, Fz: %.9g, case: both}\n" % (*g, *(f * c for c in v)) for g, f in load.items())
        text += "combinations:\n  - {id: both_1g, factors: {both: 1}}\n"
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "pane.yaml")
            with open(path, "w") as f:
                f.write(text)
            out = call(path, "--solve", "both")
        u = {n["id"]: n["u"] for n in json.loads(out[out.index("{"):])["nodes"]}
        return [sum(c * u["g%d_%d" % g][k] for k, c in enumerate(v)) for g in (rim if push == "along" else [(nx // 2, ny // 2)])]
    s = SHAPE
    got = held("along")
    miss.append(("bead, along the glass", 1000 / (s["bead_G"] * s["bead_w"] / s["bead_h"] * 2 * (WIDE + SLOPE)) / (sum(got) / len(got))))
    # Two plies bend on their own and, through the soft layer, as one: D = 2 Dply + Dpair / (1 + m Dpair / S).
    E1, apart, m = 70000 / (1 - 0.2 ** 2), s["ply"] + s["pvb"], math.pi ** 2 * (1 / WIDE ** 2 + 1 / SLOPE ** 2)
    own, pair, slip = E1 * s["ply"] ** 3 / 6, E1 * s["ply"] * apart ** 2 / 2, s["pvb_G"] * apart ** 2 / s["pvb"]
    want = 0.001 / m ** 2 / (own + pair / (1 + m * pair / slip))
    narrow = dict(bead_w=0.1, bead_G=17500.0)
    miss.append(("two plies, pressed", want / held("in", apart=True, **narrow)[0]))
    print("one layered sheet, pressed: %.3f of the same formula; why buckling uses two" % (want / held("in", **narrow)[0]))
    for name, v in miss:
        print("check: %-24s ours over by hand %.3f" % (name, v))
    return max(abs(v - 1) for _, v in miss)


VARIANTS = [("as guessed", {}), ("twice the mesh", dict(nx=48, ny=24)), ("flat glass", dict(bow=0.0)), ("bow 120 mm", dict(bow=120.0)),
            ("glass at 35 degrees", dict(rake=35.0)), ("glass at 50 degrees", dict(rake=50.0)),
            ("pillar 45 x 1.5", dict(pillar=(45.0, 1.5))), ("pillar 60 x 2.5", dict(pillar=(60.0, 2.5))),
            ("header 30 x 0.8", dict(header=(30.0, 0.8))), ("header 50 x 1.5", dict(header=(50.0, 1.5))),
            ("hinge pillar twice as thick", dict(hinge=(90.0, 3.0))), ("urethane 0.9 MPa", dict(bead_G=0.9)), ("urethane 30 MPa", dict(bead_G=30.0)),
            ("interlayer 0.2 MPa", dict(pvb_G=0.2)), ("interlayer 14 MPa", dict(pvb_G=14.0)), ("plies 1.6 mm", dict(ply=1.6)), ("plies 2.6 mm", dict(ply=2.6))]


def main():
    if "--write" in sys.argv:
        with open(sys.argv[sys.argv.index("--write") + 1], "w") as f:
            f.write(deck()[0])
        return 0
    if check() > 0.03:
        print("CHECK FAILED: more than 3 % off")
        return 1
    if "--check" in sys.argv:
        return 0
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        jobs = {(n, c, g): pool.submit(run, c, glass=g, **v) for n, v in VARIANTS for c in PUSH for g in (False, True)}
        got = {k: f.result() for k, f in jobs.items()}
    for c in PUSH:
        print("\n%s: one car weight, %.0f N. Loads below are in car weights." % (c, WEIGHT))
        print("%-28s %17s %6s %21s %13s %13s %13s" % ("", "N/mm bare, glass", "gain", "metal yields", "buckles", "glass at 45", "bead shears"))
        for n, _ in VARIANTS:
            a, b = got[n, c, False], got[n, c, True]
            print("%-28s %8.0f %8.0f %5.0f%% %6.2f %5.2f %-8s %6.0f %6.0f %13.2f %13.2f" % (
                n, a["k"], b["k"], 100 * (b["k"] / a["k"] - 1), a["metal"], b["metal"], b["where"], a["folds"], b["folds"], b["glass"], b["bead"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
