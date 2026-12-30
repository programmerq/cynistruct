#!/usr/bin/env python3
"""The invented shapes of shapes.py again, with other skins of the same mass.

    python3 experiments/skins.py [--out DIR] [name ...]

Every panel keeps its mass; what it is made of changes. Tubes stay steel. What was
learned is in docs/findings.md.

  steel     as shapes.py
  alloy     aluminium sheet
  carbon    carbon-epoxy, layers at 0, 45, -45 and 90 degrees, symmetric
  steel_s   steel faces on foam
  alloy_s   aluminium faces on foam
  carbon_s  carbon faces, [0, 45, -45, 90] each, on foam

A foam core takes a third of the panel's mass. Properties are round numbers for each
kind of material, not a supplier's data (inferred): strengths, joints and dents are
not looked at, and a foam that light would need all three checked.
"""
import argparse
import os
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import shapes

STEEL, ALLOY, CARBON, FOAM = 7850.0, 2700.0, 1600.0, 60.0
MATERIALS = """  - {id: alloy, E_MPa: 70000, poisson: 0.33, density_kg_m3: 2700}
  - {id: carbon, E1_MPa: 130000, E2_MPa: 9000, poisson12: 0.3, G12_MPa: 5000, G13_MPa: 5000, G23_MPa: 3000, density_kg_m3: 1600}
  - {id: foam, E_MPa: 50, poisson: 0.3, density_kg_m3: 60}
"""
QUASI = (0, 45, -45, 90)
CORE_SHARE = 1.0 / 3.0


def plies(skin, t):
    """Layers of the panel whose steel sheet was t mm thick, from below."""
    mass = STEEL * t
    if skin == "alloy":
        return [("alloy", mass / ALLOY, 0)]
    if skin == "carbon":
        return [("carbon", mass / CARBON / 8, a) for a in QUASI + QUASI[::-1]]
    face, core = mass * (1 - CORE_SHARE) / 2, ("foam", mass * CORE_SHARE / FOAM, 0)
    if skin == "carbon_s":
        lower = [("carbon", face / CARBON / 4, a) for a in QUASI]
        return lower + [core] + lower[::-1]
    metal, rho = ("steel", STEEL) if skin == "steel_s" else ("alloy", ALLOY)
    return [(metal, face / rho, 0), core, (metal, face / rho, 0)]


class Skinned:
    """A shape whose deck has its sheets swapped for a laminate of the same mass."""
    def __init__(self, shape, skin):
        self.shape, self.skin, self.mass = shape, skin, shape.mass

    def __getattr__(self, name):
        return getattr(self.shape, name)

    def deck(self, supports, loads):
        text = self.shape.deck(supports, loads)
        if self.skin == "steel":
            return text
        ts = sorted({p[2] for p in self.shape.panels} | {s[1] for s in self.shape.shells})
        rows = ["laminates:"]
        for i, t in enumerate(ts):
            rows.append("  - {id: skin%d, plies: [%s]}" % (i, ", ".join(
                "{material: %s, t_mm: %.6g, angle_deg: %g}" % p for p in plies(self.skin, t))))
            text = text.replace("t_mm: %g, material: steel}" % t, "laminate: skin%d}" % i)
        return text.replace("sections:\n", MATERIALS + "\n".join(rows) + "\nsections:\n", 1)


def main():
    ap = argparse.ArgumentParser(description="The invented structures in other skins.")
    ap.add_argument("--out", help="keep the decks here")
    ap.add_argument("names", nargs="*", help="shapes from shapes.py; by default three of them")
    a = ap.parse_args()
    if not os.path.exists(shapes.LOADPATH):
        sys.exit("build/loadpath is missing: run make first")
    out = a.out or tempfile.mkdtemp(prefix="skins_")
    os.makedirs(out, exist_ok=True)
    print("%-13s %-9s %6s %7s %9s %8s %7s | first buckle, times the load: twist, bend" % ("", "skin", "kg", "mm", "N m/deg", "N/mm", "Hz"))

    def one(job):
        name, skin = job
        shape = shapes.SHAPES[name][0]()
        t = max(p[2] for p in shape.panels)
        r = shapes.measure("%s_%s" % (name, skin), Skinned(shape, skin), out)
        thick = t if skin == "steel" else sum(p[1] for p in plies(skin, t))
        return "%-13s %-9s %6.1f %7.2f %9.0f %8.0f %7.1f | %8.3g %8.3g" % (
            name, skin, r["mass"], thick, r["GJ"], r["K"], r["hz"], r["twist_buckle"], r["bend_buckle"])

    jobs = [(n, s) for n in a.names or ("ladder_floor", "closed_box", "body")
            for s in ("steel", "alloy", "carbon", "steel_s", "alloy_s", "carbon_s")]
    with ThreadPoolExecutor(3) as pool:
        for row in pool.map(one, jobs):
            print(row, flush=True)


if __name__ == "__main__":
    main()
