#!/usr/bin/env python3
# plot_joint_payoff.py — regenerate the two joint-model payoff graphs from the
# committed JSON data (reports/joint_payoff.json + reports/joint_sensitivity.json).
#
# @design 2026-07-20 — reproducible from the committed data: run the solver's
# `--payoff` mode to refresh the JSON, then this script to redraw. SVGs go to
# loadpath/reports/ (committed, text/diff-friendly); PNGs to an out dir for
# delivery (NOT committed). No hidden state; everything a reader needs is on the
# plot (title, axis labels, one-line caption, the honesty framing).
#
# INFORMS, NOT CERTIFIES. The bar chart's percentages are placeholder-rate figures
# (DIRECTION + MECHANISM, not a calibrated magnitude); the sensitivity plot is
# the honest bridge showing rigid is the stiff-joint limit and softer, coupon-
# realistic rates grow the reduction toward the literature 60-70% band.
#
# Usage:
#   python3 tools/plot_joint_payoff.py \
#       [--payoff reports/joint_payoff.json] \
#       [--sweep  reports/joint_sensitivity.json] \
#       [--svg-dir reports] [--png-dir <scratch>]

import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")  # headless
import matplotlib.pyplot as plt
import numpy as np

# Byte-stable committed SVGs: a fixed hashsalt makes element ids deterministic,
# and dropping the <dc:date> metadata removes the only per-run timestamp — so the
# SVGs only change when the DATA changes (a clean git diff, per reports/README).
plt.rcParams["svg.hashsalt"] = "cynistruct-joint-payoff"
_SVG_META = {"Date": None}


def load(path):
    with open(path) as f:
        return json.load(f)


def plot_bar(payoff, svg_path, png_path):
    """Bar chart: rigid vs weld_bond stiffness per load case, % softening annotated.

    What it measures: for each load case, the whole 2-door model's stiffness
    (or peak-based effective stiffness) solved with idealized RIGID joints vs
    with the weld_bond joint springs. The gap is how much the rigid
    idealization over-states body stiffness at the placeholder joint rates.
    """
    cases = [c["case"] for c in payoff["cases"]]
    rigid = np.array([c["rigid"] for c in payoff["cases"]], dtype=float)
    weld = np.array([c["weld_bond"] for c in payoff["cases"]], dtype=float)
    pct = np.array([c["pct_softening"] for c in payoff["cases"]], dtype=float)
    # Units differ per case (N/mm vs N.m/deg), so plot each pair NORMALIZED to
    # its own rigid value (=100%) — the comparison is the softening, not the
    # absolute magnitude across incommensurable units.
    rigid_n = np.full_like(rigid, 100.0)
    weld_n = 100.0 * weld / rigid

    x = np.arange(len(cases))
    w = 0.38
    fig, ax = plt.subplots(figsize=(10, 5.6))
    b1 = ax.bar(x - w / 2, rigid_n, w, label="rigid (idealized, upper bound)",
                color="#b0392b")
    b2 = ax.bar(x + w / 2, weld_n, w, label="weld_bond joint springs",
                color="#2b6cb0")

    for i in range(len(cases)):
        # annotate the % softening above the weld_bond bar
        ax.annotate(f"-{pct[i]:.1f}%",
                    xy=(x[i] + w / 2, weld_n[i]),
                    xytext=(0, 4), textcoords="offset points",
                    ha="center", va="bottom", fontsize=9, color="#2b6cb0",
                    fontweight="bold")
        # absolute rigid value + its (per-case) unit, printed vertically INSIDE
        # the rigid bar so the incommensurable units stay legible without
        # colliding with the case tick labels.
        unit = payoff["cases"][i]["unit"]
        ax.text(x[i] - w / 2, 50.0, f"{rigid[i]:.0f} {unit}",
                ha="center", va="center", rotation=90, fontsize=8, color="white")

    ax.set_ylabel("stiffness, normalized to the rigid case (%)")
    ax.set_xlabel("load case")
    ax.set_xticks(x)
    ax.set_xticklabels(cases)
    ax.set_ylim(0, 118)
    ax.axhline(100, color="#b0392b", lw=0.8, ls=":", alpha=0.6)
    ax.set_title("Rigid vs weld_bond joint stiffness, per load case")
    ax.legend(loc="upper right", framealpha=0.95)
    cap = ("What it measures: model stiffness with idealized RIGID joints vs weld_bond joint springs. "
           "Rigid over-states stiffness; weld_bond softens (% annotated). "
           "DIRECTION + MECHANISM only — uncalibrated joint rates, NOT a measured magnitude.")
    fig.text(0.5, 0.005, cap, ha="center", va="bottom", fontsize=7.5,
             color="#444", wrap=True)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(svg_path, metadata=_SVG_META)
    if png_path:
        fig.savefig(png_path, dpi=140)
    plt.close(fig)


def plot_sweep(sweep, svg_path, png_path):
    """Line plot: global bending + torsion stiffness vs joint-rate multiplier lambda.

    What it measures: how the whole model's global bending and torsional
    stiffness move as the weld_bond joint rates are scaled by lambda — from very
    soft (lambda << 1, joint-dominated) through the nominal placeholder rate
    (lambda = 1) toward very stiff (lambda >> 1, the RIGID asymptote). The key
    instructive graph: rigid is the stiff-joint LIMIT; real (softer,
    coupon-calibrated) joints live to the LEFT, where the reduction grows into
    the literature's 60-70% over-stiffness band.
    """
    lam = np.array([p["lambda"] for p in sweep["points"]], dtype=float)
    bend_soft = np.array([p["bending_pct_soft"] for p in sweep["points"]], dtype=float)
    tors_soft = np.array([p["torsion_pct_soft"] for p in sweep["points"]], dtype=float)
    nominal = sweep.get("nominal_lambda", 1.0)
    band = sweep.get("literature_band_pct", [60, 70])

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(lam, bend_soft, "-o", color="#2b6cb0", label="global bending softening")
    ax.plot(lam, tors_soft, "-s", color="#2f855a", label="global torsion softening")
    ax.set_xscale("log")

    # rigid asymptote: 0% softening as lambda -> infinity
    ax.axhline(0.0, color="#b0392b", lw=1.4, ls="--",
               label="rigid asymptote (lambda -> inf, 0% softening)")

    # literature 60-70% over-stiffness band (Chang 1974)
    ax.axhspan(band[0], band[1], color="#f6ad55", alpha=0.30, zorder=0)
    ax.annotate("literature 60-70% over-stiffness band (Chang 1974)",
                xy=(3.0, (band[0] + band[1]) / 2),
                ha="center", va="center", fontsize=8.5, color="#9c4221",
                bbox=dict(boxstyle="round,pad=0.25", fc="#fffaf0", ec="#f6ad55", alpha=0.9))

    # mark the nominal-lambda point
    if len(lam):
        i_nom = int(np.argmin(np.abs(lam - nominal)))
        ax.scatter([lam[i_nom]], [bend_soft[i_nom]], s=120, facecolors="none",
                   edgecolors="#1a365d", linewidths=2, zorder=5)
        ax.annotate(f"nominal placeholder rate (lambda=1)\nbending -{bend_soft[i_nom]:.0f}%  (our current figure)",
                    xy=(lam[i_nom], bend_soft[i_nom]),
                    xytext=(lam[i_nom] * 1.3, bend_soft[i_nom] + 14),
                    fontsize=8.5, color="#1a365d",
                    arrowprops=dict(arrowstyle="->", color="#1a365d", lw=1.2))

    # "real joints live to the left" guidance
    ax.annotate("softer (coupon-realistic) joints ->\nreduction GROWS into the literature band",
                xy=(0.015, 0.82), xycoords="axes fraction",
                fontsize=8.5, color="#444")
    ax.annotate("<- stiffer joints -> rigid",
                xy=(0.72, 0.055), xycoords="axes fraction",
                fontsize=8.5, color="#b0392b")

    ax.set_xlabel("joint-rate multiplier  lambda  (log scale; weld_bond rates x lambda)")
    ax.set_ylabel("global stiffness reduction vs rigid (%)")
    ax.set_ylim(-4, 104)
    ax.set_title("Joint-stiffness sensitivity: rigid is the stiff-joint limit")
    ax.legend(loc="center right", framealpha=0.95, fontsize=8.5)
    ax.grid(True, which="both", alpha=0.25)
    cap = ("What it measures: global bending/torsion softening as the weld_bond rates are scaled by lambda. "
           "rigid = lambda->inf limit; nominal uncalibrated rates = lambda=1 (~20%); as rates soften toward "
           "coupon-realistic values the reduction grows into the literature 60-70% band. The solver reproduces the "
           "MECHANISM; a magnitude for any real joint awaits coupon-calibrated rates.")
    fig.text(0.5, 0.005, cap, ha="center", va="bottom", fontsize=7.5,
             color="#444", wrap=True)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(svg_path, metadata=_SVG_META)
    if png_path:
        fig.savefig(png_path, dpi=140)
    plt.close(fig)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)  # loadpath/
    ap = argparse.ArgumentParser(description="Plot the joint-model payoff graphs.")
    ap.add_argument("--payoff", default=os.path.join(root, "reports", "joint_payoff.json"))
    ap.add_argument("--sweep", default=os.path.join(root, "reports", "joint_sensitivity.json"))
    ap.add_argument("--svg-dir", default=os.path.join(root, "reports"))
    ap.add_argument("--png-dir", default=None,
                    help="if set, also write .png here (for delivery; do NOT commit PNGs)")
    args = ap.parse_args()

    payoff = load(args.payoff)
    sweep = load(args.sweep)

    os.makedirs(args.svg_dir, exist_ok=True)
    if args.png_dir:
        os.makedirs(args.png_dir, exist_ok=True)

    bar_svg = os.path.join(args.svg_dir, "joint_payoff_bars.svg")
    sweep_svg = os.path.join(args.svg_dir, "joint_sensitivity.svg")
    bar_png = os.path.join(args.png_dir, "joint_payoff_bars.png") if args.png_dir else None
    sweep_png = os.path.join(args.png_dir, "joint_sensitivity.png") if args.png_dir else None

    plot_bar(payoff, bar_svg, bar_png)
    plot_sweep(sweep, sweep_svg, sweep_png)

    print("wrote:")
    print(" ", bar_svg)
    print(" ", sweep_svg)
    if args.png_dir:
        print(" ", bar_png)
        print(" ", sweep_png)


if __name__ == "__main__":
    main()
