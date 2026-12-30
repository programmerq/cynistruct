#!/usr/bin/env python3
"""End stiffness of all 40 plates of NASA TP-3007, holes of every size, against its tests.

    python3 experiments/plate_holes.py

Asks whether the measured stiffnesses are soft because of the material, the hole or
the specimen. For each plate: ours, the test, each as a share of the plate without a
hole, and the end movement the test has beyond ours for each 1000 lbf. What was learned is in
docs/findings.md.

Nemeth, NASA TP-3007 (August 1990), Tables 1 to 7,
https://ntrs.nasa.gov/citations/19900016761. The aluminium plates are run with E = 10.0e6
psi, which is what the report's Table 8 works out to, not the 11.0e6 its text gives.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from gen_published_decks import IN, PSI, tp3007  # noqa: E402

LOADPATH = os.path.join(HERE, "..", "build", "loadpath")
LBF = 4.4482216152605
# hole [in]: measured stiffness before buckling [lbf/in]
TESTS = {
    "aluminium": {0: 541139, .95: 477341, 1.9: 464290, 2.85: 426445, 3.8: 390573, 4.75: 326186, 5.7: 312527},
    "p0": {0: 2020460, 1: 1473710, 2: 1194500, 3: 1266500, 4: 724460, 5.7: 641878, 6.25: 526781},
    "p90": {0: 133066, 1: 132428, 2: 120639, 3: 125131, 4: 154529, 6.25: 60955},
    "p0_90": {0: 955427, 1: 646670, 2: 586874, 3: 532187, 4: 535595, 5.7: 391619, 6.25: 370703},
    "p30": {0: 764796, 1: 755079, 3: 675404, 5.75: 418332, 6.25: 353212},
    "p60": {0: 202888, 1: 181611, 3: 149485, 6.25: 81223},
    "p45": {0: 388964, 1: 317706, 3: 275011, 6.25: 145951},
}


def stiffness(plate, hole, rings=8):
    """lbf/in, from pushing one end in by 0.001 in."""
    text = tp3007(hole, rings=rings).text()
    if plate == "aluminium":
        text = re.sub(r"laminate: p0\b(, direction: \[1, 0, 0\])?", "t_mm: %.6g, material: al" % (.0647 * IN), text)
        text = text.replace("materials:\n", "materials:\n  - {id: al, E_MPa: %.8g, poisson: 0.33}\n" % (10e6 * PSI), 1)
    else:
        text = re.sub(r"laminate: p0\b", "laminate: " + plate, text)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "plate.yaml")
        with open(path, "w") as f:
            f.write(text)
        out = subprocess.run([LOADPATH, "--solve", path], capture_output=True, text=True, check=True).stdout
    push = sum(abs(r["r"][0]) for r in json.loads(out[out.index("{"):])["reactions"]) / 2
    return push / LBF / 0.001


def spread(rows, give=0.0):
    """Mean of ours / test and its scatter as a share, with `give` in/lbf added at the ends of ours."""
    logs = [math.log(1 / (1 / k + give) / t) for k, t in rows]
    return math.exp(sum(logs) / len(logs)), math.sqrt(sum(x * x for x in logs) / len(logs))


def main():
    print("%-10s %5s %9s %9s %9s  %16s  %s" % ("plate", "hole", "ours", "test", "ours/test", "of whole: ours", "test    extra, 0.001 in per 1000 lbf"))
    rows = []
    for plate, tests in TESTS.items():
        whole = stiffness(plate, 0)
        for hole, test in tests.items():
            k = stiffness(plate, hole)
            rows.append((k, test))
            print("%-10s %5.2f %9.0f %9.0f %9.2f  %16.2f  %4.2f %8.2f" %
                  (plate, hole, k, test, k / test, k / whole, test / tests[0], 1e6 * (1 / test - 1 / k)))
    best = min((spread(rows, 1e-8 * n)[1], n) for n in range(200))[1]
    print("%d plates: ours / test %.2f on average, scatter %.2f" % ((len(rows),) + spread(rows)))
    print("with the ends of every plate giving %.2f thousandths per 1000 lbf (fitted): %.2f, scatter %.2f" %
          ((best / 100.0,) + spread(rows, 1e-8 * best)))


if __name__ == "__main__":
    main()
