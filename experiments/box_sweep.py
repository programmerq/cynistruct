#!/usr/bin/env python3
"""Stiffness per kilogram of a closed box, with and without asking if it buckles.

    python3 experiments/box_sweep.py

The box in shapes.py, 2400 x 1200 x 300 mm, over sheet thickness and the size of
the square tubes along its joint lines (0 for none). `holds` is whether it carries
both of shapes.py's loads without buckling: 1000 N m of twist and 5000 N at mid-span.
"""
import tempfile

import shapes


def main():
    out, rows = tempfile.mkdtemp(prefix="sweep_"), []
    for t in (0.5, 0.7, 1.0, 1.5, 2.0):
        for rib in (0, 15, 25, 40):
            r = shapes.measure("t%g_r%d" % (t, rib), shapes.ribbed_box(t, rib), out)
            rows.append((r["GJ"] / r["mass"], t, rib, r))
    print("sheet  rib    kg   N m/deg  per kg   buckles at, times the load   holds")
    print(" mm    mm                             twist      bend")
    for per, t, rib, r in sorted(rows, key=lambda x: -x[0]):
        ok = min(r["twist_buckle"], r["bend_buckle"]) >= 1
        print("%4.1f  %4d  %5.1f  %8.0f  %6.0f   %7.3g   %7.3g%s   %s" % (
            t, rib, r["mass"], r["GJ"], per, r["twist_buckle"], r["bend_buckle"],
            " coarse" if r["twist_coarse"] or r["bend_coarse"] else "       ", "yes" if ok else "no"))


if __name__ == "__main__":
    main()
