#!/usr/bin/env python3
"""Write models/published/*.yaml: published structures as cynistruct decks.

Each builder transcribes numbers from the source named in its header and marks
what the source does not give. No text, drawing or input deck is copied from any
of them. The committed decks are the product; tests/test_published_structures.cpp
compares them with the published results.

This does NOT decide whether a deck agrees with its source, and nothing in it is
fitted to a published answer.

    python3 tools/gen_published_decks.py           # write the decks
    python3 tools/gen_published_decks.py --check   # exit 1 if any would change

Standard library only.
"""
import math
import os
import sys

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "models", "published")
IN = 25.4                      # mm per inch
LBF = 4.4482216152605          # N per lbf
PSI = LBF / IN**2              # MPa per psi
FIXED = "[true, true, true, true, true, true]"


def g(v):
    return "%.10g" % v


class Deck:
    def __init__(self, header, archetype):
        self.header, self.archetype = header, archetype
        self.mats, self.secs, self.nodes, self.members = [], [], [], []
        self.supports, self.loads, self.combos, self.panels, self.shells = [], [], [], [], []
        self.masses, self.laminates, self.shell_loads = [], [], []

    def material(self, name, E, nu, G=None, density=None):
        self.mats.append("{id: %s, E_MPa: %s, poisson: %s%s%s}"
                         % (name, g(E), g(nu), "" if G is None else ", G_MPa: " + g(G),
                            "" if density is None else ", density_kg_m3: " + g(density)))

    def ply(self, name, E1, E2, nu12, G12, G13, G23):
        self.mats.append("{id: %s, E1_MPa: %s, E2_MPa: %s, poisson12: %s, G12_MPa: %s, G13_MPa: %s, G23_MPa: %s}"
                         % tuple([name] + [g(v) for v in (E1, E2, nu12, G12, G13, G23)]))

    def laminate(self, name, plies, extra=""):
        self.laminates.append("{id: %s, plies: [%s]%s}" % (name, ", ".join(
            "{material: %s, t_mm: %s, angle_deg: %s}" % (m, g(t), g(a)) for m, t, a in plies), extra))

    def section(self, name, A, Iy, Iz, J, As=None):
        shear = "" if As is None else ", Asy_mm2: %s, Asz_mm2: %s" % (g(As), g(As))
        self.secs.append("{id: %s, A_mm2: %s, Iy_mm4: %s, Iz_mm4: %s, J_mm4: %s%s}"
                         % (name, g(A), g(Iy), g(Iz), g(J), shear))

    def node(self, name, x, y, z):
        self.nodes.append("{id: %s, x: %s, y: %s, z: %s}" % (name, g(x), g(y), g(z)))

    def member(self, name, a, b, sec, mat, extra=""):
        self.members.append("{id: %s, from: %s, to: %s, section: %s, material: %s%s}"
                            % (name, a, b, sec, mat, extra))

    def panel(self, name, corners, mesh, t, mat, bay=None):
        self.panels.append("{id: %s, corners: [%s], mesh: [%d, %d], t_mm: %s, material: %s%s}"
                           % (name, ", ".join(corners), mesh[0], mesh[1], g(t), mat,
                              ", bay_mm: [%s, %s]" % (g(bay[0] * IN), g(bay[1] * IN)) if bay else ""))

    def support(self, node, fix=FIXED, prescribed=""):
        self.supports.append("{node: %s, fix: %s%s}" % (node, fix, prescribed))

    def mass(self, node, kg):
        self.masses.append("{node: %s, mass_kg: %s}" % (node, g(kg)))

    def load(self, node, comp, value, case):
        self.loads.append("{node: %s, %s: %s, case: %s}" % (node, comp, g(value), case))

    def text(self):
        out = ["# " + l if l else "#" for l in self.header.strip().split("\n")]
        out += ["#", "# Written by tools/gen_published_decks.py; edit that, not this.", "",
                "archetype: " + self.archetype,
                "units: {force: N, length: mm, stress: MPa}"]
        cases = []
        for l in self.loads:
            c = l.rsplit("case: ", 1)[1].rstrip("}")
            if c not in cases:
                cases.append(c)
        self.combos = ["{id: %s, factors: {%s: 1}}" % (c, c) for c in cases]
        for key, rows in (("materials", self.mats), ("laminates", self.laminates), ("sections", self.secs), ("nodes", self.nodes),
                          ("panels", self.panels), ("shells", self.shells), ("members", self.members), ("masses", self.masses), ("supports", self.supports),
                          ("loads", self.loads), ("shell_loads", self.shell_loads), ("combinations", self.combos)):
            if not rows:
                continue
            out += ["", key + ":"] + ["  - " + r for r in rows]
        return "\n".join(out) + "\n"


def tube_from_od_area(od, area):
    """I and J of a round tube from its outside diameter and area."""
    d2 = od * od - 4.0 * area / math.pi
    I = math.pi / 64.0 * (od**4 - d2 * d2)
    return I, 2.0 * I


# ---------------------------------------------------------------------------
def cr4461(sec):
    """NASA CR-4461: 10-bay cantilevered truss section `sec` (1..4)."""
    k_long = {1: 332549.0, 2: 99125.0, 3: 174649.0, 4: 264236.0}[sec]     # Table 3-7
    tube_long = {1: (0.875, 0.491), 2: (0.587, 0.074), 3: (0.661, 0.147), 4: (0.787, 0.290)}[sec]
    k_batt, tube_batt = 97359.0, (0.576, 0.064)
    k_diag, tube_diag = 58791.0, (0.579, 0.067)
    d = Deck("""NASA CSI Evolutionary Model erectable truss, Section %d: ten 10-inch bays, 44 nodes,
bolted aluminium struts, cantilevered. Built and load tested.

Source: Gronet, Davis, Kintis, Brillhart, Atkins, "Design, Analysis, and Testing
of the Phase 1 CSI Evolutionary Model Erectable Truss", NASA CR-4461, August
1992, https://ntrs.nasa.gov/citations/19920022856.

From the source: 10.0 in longerons and battens, 14.142 in diagonals (p. 2-1);
MEASURED strut stiffness, node to node (Table 3-7, p. 3-25), entered as
EA = k L; tube diameters and areas (Fig. 2-2, p. 2-6); lacing (App. B maps,
pp. B-2 to B-5); bending load 3.35 in beyond the tip node plane (p. 5-3).

Not in the source, supplied here: strut bending stiffness, from the tube with
E = 10.5e6 psi, and torsional stiffness GJ = 0.75 EI; a rigid tip plate; a rigid
base. The report's own model is one uniform bar per strut (p. 4-7), as here.

X runs from the fixed base to the tip, Z is the vertical (bending) direction.
Unit loads: 1 lbf up in `bending`, 1 in-lbf in `torsion`.""" % sec, "truss_boom")
    E = 10.5e6
    d.material("strut", E * PSI, 0.33, 0.375 * E * PSI)   # G J = 0.75 E I with J = 2 I
    d.material("rigid", 1000.0 * E * PSI, 0.33)
    for name, k, (od, area), L in (("longeron", k_long, tube_long, 10.0),
                                   ("batten", k_batt, tube_batt, 10.0),
                                   ("diagonal", k_diag, tube_diag, 10.0 * math.sqrt(2.0))):
        I, J = tube_from_od_area(od, area)
        d.section(name, k * L / E * IN**2, I * IN**4, I * IN**4, J * IN**4)
    d.section("plate", IN**2, IN**4, IN**4, IN**4)
    a = 10.0 * IN
    c = {"TL": (0.0, a), "TR": (a, a), "BL": (0.0, 0.0), "BR": (a, 0.0)}
    for s in range(1, 12):
        for q, (y, z) in c.items():
            d.node("%s%d" % (q, s), (s - 1) * a, y, z)
    face = {"bot": ("BL", "BR"), "top": ("TL", "TR"), "left": ("TL", "BL"), "right": ("TR", "BR")}
    # Corner each face's diagonal meets at odd stations; the other at even ones.
    odd = {1: ("BL", "TR", "TL", "BR"), 2: ("BR", "TL", "TL", "BR"),
           3: ("BL", "TR", "TL", "BR"), 4: ("BR", "TL", "BL", "TR")}[sec]
    odd = dict(zip(("bot", "top", "left", "right"), odd))
    p1, p2 = ("TR", "BL"), ("TL", "BR")
    cross = (p1, p2) if sec in (1, 2) else (p2, p1)       # (odd, even) stations
    for s in range(1, 12):
        if s > 1:
            for p, q in (("TL", "TR"), ("TR", "BR"), ("BR", "BL"), ("BL", "TL")):
                d.member("bat_%s%s%d" % (p, q, s), "%s%d" % (p, s), "%s%d" % (q, s), "batten", "strut")
            p, q = cross[0 if s % 2 else 1]
            d.member("cross%d" % s, "%s%d" % (p, s), "%s%d" % (q, s), "diagonal", "strut")
        if s < 11:
            for q in c:
                d.member("lon_%s%d" % (q, s), "%s%d" % (q, s), "%s%d" % (q, s + 1), "longeron", "strut")
            for f, (p, q) in face.items():
                o = odd[f]
                e = q if o == p else p
                i, j = (o, e) if s % 2 else (e, o)
                d.member("dia_%s%d" % (f, s), "%s%d" % (i, s), "%s%d" % (j, s + 1), "diagonal", "strut")
    d.node("hub", 10 * a, a / 2, a / 2)
    d.node("clevis", 10 * a + 3.35 * IN, a / 2, a / 2)
    for q in c:
        d.member("plate_" + q, "hub", q + "11", "plate", "rigid")
        d.support(q + "1")
    d.member("clevis_arm", "hub", "clevis", "plate", "rigid")
    d.load("clevis", "Fz", LBF, "bending")
    d.load("hub", "Mx", LBF * IN, "torsion")
    return d


# ---------------------------------------------------------------------------
def tm4371():
    """NASA TM-4371: the 8-bay Reference Truss."""
    d = Deck("""NASA space-crane "Reference Truss": eight 1-metre bays of 1-inch aluminium tube
in bolted erectable joints, cantilevered from a backstop. Built and load tested.

Source: Sutter, Wu, Riutort, Laufer, Phelps, "Structural Characterization of a
First-Generation Articulated-Truss Joint for Space Crane Application", NASA
TM-4371, May 1992, https://ntrs.nasa.gov/citations/19920015962.

From the source (p. 8): 39.37 in node spacing; 1 in x 0.058 in tube; joint
hardware 5.56 in long at each strut end, EA 1.9e6 lbf, EI 1.55e5 and 1.26e5
lbf-in^2. Mass: tube 0.1 lbm/in^3, 0.44 lbm for each strut end, 0.8 lbm for each
node. Layout, load and sensor stations read from Figs. 10, 13 and 15. Each
strut is a joint, a tube and a joint, as in the report.

Not in the source, supplied here: the tube's E (10.0e6 psi, nu 0.33; the test
also runs 10.6e6), the joints' torsional stiffness (1e5 lbf-in^2), the direction
of each joint's stronger axis, and an equal split of the load between its nodes.

Z runs along the boom. `side` is 269.32 lbf in -Y at station 6.""", "truss_boom")
    E = 10.0e6
    LB, PCI = 0.45359237, 0.45359237 / 0.0254**3           # kg; kg/m^3 per lbm/in^3
    d.material("tube", E * PSI, 0.33, density=0.1 * PCI)
    d.material("joint", E * PSI, 0.33, density=0.44 / (5.56 * 1.9e6 / E) * PCI)
    A = math.pi / 4 * (1 - 0.884**2)
    I = math.pi / 64 * (1 - 0.884**4)
    d.section("tube", A * IN**2, I * IN**4, I * IN**4, 2 * I * IN**4)
    G = E / 2.66
    d.section("joint", 1.9e6 / E * IN**2, 1.26e5 / E * IN**4, 1.55e5 / E * IN**4, 1.0e5 / G * IN**4)
    a = 39.37
    c = {"ft": (a, a), "bt": (a, 0.0), "fb": (0.0, a), "bb": (0.0, 0.0)}
    pos, struts = {}, []
    for s in range(9):
        for q, (x, y) in c.items():
            pos["%s%d" % (q, s)] = (x, y, s * a)
        struts += [("%s%d" % (p, s), "%s%d" % (q, s)) for p, q in
                   (("ft", "bt"), ("bt", "bb"), ("bb", "fb"), ("fb", "ft"), ("ft", "bb"))]
        if s < 8:
            struts += [("%s%d" % (q, s), "%s%d" % (q, s + 1)) for q in c]
            o, e = (s, s + 1) if s % 2 else (s + 1, s)
            struts += [("%s%d" % (p, o), "%s%d" % (q, e)) for p, q in
                       (("ft", "bt"), ("ft", "fb"), ("bb", "bt"), ("bb", "fb"))]
    for n, p in pos.items():
        d.node(n, *(v * IN for v in p))
    for i, (p, q) in enumerate(struts):
        if p.endswith("0") and q.endswith("0"):
            continue                                       # between two clamped nodes
        P, Q = pos[p], pos[q]
        L = math.dist(P, Q)
        u = [(b - a_) / L for a_, b in zip(P, Q)]
        d.node("j%da" % i, *((v + 5.56 * w) * IN for v, w in zip(P, u)))
        d.node("j%db" % i, *((v - 5.56 * w) * IN for v, w in zip(Q, u)))
        d.member("s%da" % i, p, "j%da" % i, "joint", "joint")
        d.member("s%d" % i, "j%da" % i, "j%db" % i, "tube", "tube")
        d.member("s%db" % i, "j%db" % i, q, "joint", "joint")
    for n in pos:
        if not n.endswith("0"):
            d.mass(n, 0.8 * LB)
    for q in c:
        d.support(q + "0")
    for q in ("ft", "fb"):
        d.load(q + "6", "Fy", -269.32 / 2 * LBF, "side")
    return d


# ---------------------------------------------------------------------------
def tn872(n=4):
    """NACA TN 872: riveted monocoque box in torsion, `n` panels per bay."""
    d = Deck("""NACA monocoque box in torsion: a riveted 24S-T aluminium box, 24 x 10 x 95 in, thin
stringer-stiffened covers, shear-web sides, four bulkheads. Built and tested.
This is stressed-skin (unibody-type) construction, but it is aircraft work.

Source: Levy, McPherson, Ramberg, "Torsion Test of a Monocoque Box", NACA TN 872,
November 1942, https://ntrs.nasa.gov/citations/19930081651. Torsional stiffness
from the later test of the box to failure: McPherson, Goldenberg, Zibritosky, NACA TN 953, October
1944, p. 4, https://ntrs.nasa.gov/citations/19930081727.

From the source (pp. 18-19): half-widths 12 and 5 in, length 95 in in five 19 in
bays; I_t = 46.0, I_h = 64.3 in^4; A_t = 1.290, A_h = 2.94 in^2; shear constants
k_t = 2.063, k_h = 1.845; E = 10.6e6, G = 4.01e6 psi. Ends held against warping
and the section kept rectangular at the bulkheads, as its analysis assumes.

This solver has no shear panel, so the skin is replaced by one that it has:
  - four corner flanges carrying the sides' printed bending inertia,
    area = I_h / (2 a_h^2) + I_t / (2 a_t^2);
  - each side's skin as pin-ended crossed diagonals with the same shear
    stiffness, EA = G A_s d^3 / (2 a h^2) for a panel of length a, depth h and
    diagonal d, where A_s = A / k. (Shearing the panel by v stretches each
    diagonal v h / d, so V = 2 (EA / d) (h / d)^2 v; set equal to G A_s v / a.)
  - near-rigid cross-bracing at the bulkheads and ends.
Nothing is fitted to the measured twist. It holds only below skin buckling,
which the test saw at 40,800 in-lb.

X runs along the box. `torsion` is 1000 in-lbf, as shear forces around the end.""", "monocoque_box")
    E, G = 10.6e6, 4.01e6
    at, ah, bay = 12.0, 5.0, 19.0
    As = {"cover": 1.290 / 2.063, "web": 2.94 / 1.845}
    depth = {"cover": 2 * at, "web": 2 * ah}
    a = bay / n
    d.material("skin", E * PSI, 0.32, G * PSI)
    flange = 64.3 / (2 * ah**2) + 46.0 / (2 * at**2)
    small = 1.0e-3 * IN**4            # bending of the flange itself: negligible
    d.section("flange", flange * IN**2, small, small, small)
    for s in ("cover", "web"):
        h = depth[s]
        dia = math.hypot(a, h)
        d.section(s + "_diag", G * As[s] * dia**3 / (2 * a * h * h) / E * IN**2, small, small, small)
    d.section("stiff", 100 * IN**2, small, small, small)
    c = {"TL": (-at, ah), "TR": (at, ah), "BL": (-at, -ah), "BR": (at, -ah)}
    pin = ", joint: {end1: {kry: 0, krz: 0}, end2: {kry: 0, krz: 0}}"
    sides = (("top", "TL", "TR", "cover"), ("bot", "BL", "BR", "cover"),
             ("lh", "BL", "TL", "web"), ("rh", "BR", "TR", "web"))
    N = 5 * n
    for s in range(N + 1):
        for q, (y, z) in c.items():
            d.node("%s%d" % (q, s), s * a * IN, y * IN, z * IN)
        for nm, p, q, _ in sides:
            d.member("post_%s%d" % (nm, s), "%s%d" % (p, s), "%s%d" % (q, s), "stiff", "skin", pin)
        if s % n == 0:
            d.member("bh%da" % s, "TL%d" % s, "BR%d" % s, "stiff", "skin", pin)
            d.member("bh%db" % s, "TR%d" % s, "BL%d" % s, "stiff", "skin", pin)
        if s < N:
            for q in c:
                d.member("fl_%s%d" % (q, s), "%s%d" % (q, s), "%s%d" % (q, s + 1), "flange", "skin")
            for nm, p, q, kind in sides:
                d.member("x_%s%da" % (nm, s), "%s%d" % (p, s), "%s%d" % (q, s + 1), kind + "_diag", "skin", pin)
                d.member("x_%s%db" % (nm, s), "%s%d" % (q, s), "%s%d" % (p, s + 1), kind + "_diag", "skin", pin)
    for q in c:
        d.support(q + "0")
        d.support("%s%d" % (q, N), "[true, false, false, false, false, false]")   # no warping
    T = 1000.0 * LBF * IN
    # Half the torque as vertical forces on the webs, half as lateral on the
    # covers; the near-rigid end frame redistributes it.
    for q, (y, z) in c.items():
        d.load("%s%d" % (q, N), "Fz", math.copysign(T / 2 / (2 * at * IN) / 2, y), "torsion")
        d.load("%s%d" % (q, N), "Fy", -math.copysign(T / 2 / (2 * ah * IN) / 2, z), "torsion")
    return d


def tn872_shell(n=4, k=2, doubler=True, bulkhead=0.064, middle=None):
    """The same box in sheet: `n` elements per bay (`middle` in the third), `k`
    between stringers."""
    d = Deck("""NACA monocoque box in torsion, with its skins as sheet. The same riveted aircraft box as
naca_tn872_monocoque_box.yaml, which stands in crossed diagonals for the skin.

Source: NACA TN 872 (1942), Figure 1 and pp. 18-19,
https://ntrs.nasa.gov/citations/19930081651, and NACA TN 953 (1944), p. 4,
https://ntrs.nasa.gov/citations/19930081727.

From Figure 1: 24 x 10 x 95 in; covers 0.026 in with five Z stringers of
0.13 sq in at 4 in; webs 0.075 in; corner plates 1/4 in thick; bulkheads 0.064 in
every 19 in; an extra 1/8 in cover over the last 9.5 in at each end; 1 in steel
end plates.

Inferred here:
  - the corner plates thicken the webs to 0.325 in over 1.45 in beside each
    cover, scaled off the figure;
  - a beam along each corner carries what is left of the printed web inertia,
    I_h = 64.3 in^4, after the web and those strips;
  - stringer inertias worked out from the drawn section, stringers centred
    0.45 in inside the cover;
  - bulkheads as plain sheet: their two 6 in holes, edge angles and the outside
    antiroll members are left out. Making them ten times thicker changes the
    stiffness by about 1%;
  - bay_mm, used only to estimate buckling, is the report's: covers 4 x 19 in,
    webs 6.62 x 9.5 in (TN 953 p. 17), the web stiffeners not being modelled;
  - rivets as perfect joints; steel at 30e6 psi.
Nothing is fitted to the measured twist. It holds only below skin buckling, first
seen at 40,800 in-lb.

X runs along the box, held at the four corners of its x = 0 end plate.
`torsion` is 1000 in-lbf.""", "monocoque_box")
    E, G = 10.6e6, 4.01e6
    lap = 1.45
    d.material("skin", E * PSI, 0.32, G * PSI)
    d.material("steel", 30e6 * PSI, 0.3)
    ys = [-12, -8, -4, 0, 4, 8, 12]
    zs = [-5, -5 + lap, 5 - lap, 5]
    post = (64.3 - 0.075 * 1000 / 12 - 2 * 0.25 * (5**3 - (5 - lap)**3) / 3) / 50
    d.section("post", post * IN**2, 0.02 * IN**4, 0.02 * IN**4, 0.01 * IN**4)
    d.section("stringer", 0.13 * IN**2, 0.0085 * IN**4, 0.015 * IN**4, 1.56e-4 * IN**4)
    xs = [0, 9.5, 19, 38, 57, 76, 85.5, 95]
    mz = [1, 3, 1]
    nm = lambda i, y, z: "n%d_%d_%d" % (i, ys.index(y), zs.index(z))
    for i, x in enumerate(xs):
        for y in ys:
            for z in zs:
                if abs(y) == 12 or abs(z) == 5 or x in (0, 19, 38, 57, 76, 95):
                    d.node(nm(i, y, z), x * IN, y * IN, z * IN)
    for i in range(len(xs) - 1):
        nx = middle if middle and i == 3 else round((xs[i + 1] - xs[i]) / 19 * n)
        for z in (-5, 5):
            for a in range(6):
                t = 0.026 + (0.125 if doubler and i in (0, 6) else 0)
                d.panel("cover%d_%d_%d" % (i, a, z > 0),
                        [nm(i, ys[a], z), nm(i + 1, ys[a], z), nm(i + 1, ys[a + 1], z), nm(i, ys[a + 1], z)],
                        (nx, k), t * IN, "skin", (9.5 if t > 0.1 else 19, 4))
            for a in range(1, 6):
                d.member("str%d_%d_%d" % (i, a, z > 0), nm(i, ys[a], z), nm(i + 1, ys[a], z), "stringer", "skin",
                         ", offset_mm: [0, 0, %s]" % g(math.copysign(0.45, z) * -1 * IN))
        for y in (-12, 12):
            for b in range(3):
                d.panel("web%d_%d_%d" % (i, b, y > 0),
                        [nm(i, y, zs[b]), nm(i + 1, y, zs[b]), nm(i + 1, y, zs[b + 1]), nm(i, y, zs[b + 1])],
                        (nx, mz[b]), (0.075 if b == 1 else 0.325) * IN, "skin",
                        (9.5, 6.62 if b == 1 else lap))
            for z in (-5, 5):
                d.member("post%d_%d_%d" % (i, y > 0, z > 0), nm(i, y, z), nm(i + 1, y, z), "post", "skin")
    for i, x in enumerate(xs):
        if x in (9.5, 85.5):
            continue
        end = x in (0, 95)
        for a in range(6):
            for b in range(3):
                d.panel("frame%d_%d_%d" % (i, a, b),
                        [nm(i, ys[a], zs[b]), nm(i, ys[a + 1], zs[b]), nm(i, ys[a + 1], zs[b + 1]), nm(i, ys[a], zs[b + 1])],
                        (k, mz[b]), (1.0 if end else bulkhead) * IN, "steel" if end else "skin", (24, 10))
    for y in (-12, 12):
        for z in (-5, 5):
            d.support(nm(0, y, z))
    T = 1000.0 * LBF * IN
    last = len(xs) - 1
    for y in (-12, 12):
        for z in (-5, 5):
            d.load(nm(last, y, z), "Fz", math.copysign(T / 2 / (24 * IN) / 2, y), "torsion")
            d.load(nm(last, y, z), "Fy", -math.copysign(T / 2 / (10 * IN) / 2, z), "torsion")
    return d


def tn2414(k=4):
    """NACA box beam stiffened by posts, in bending. `k` elements per post bay."""
    d = Deck("""NACA box beam stiffened by posts, in pure bending: a sheet box whose
buckling moment was measured.

Source: Barrett and Seide, NACA TN 2414 (July 1951), p. 2 and Figure 1,
https://ntrs.nasa.gov/citations/19930082994.

From the report: covers 0.365 in, 42 in long, 29.16 in wide, middle planes 5.866 in
apart; channel webs 0.156 in with flanges turned outwards 1.25 in; posts 3/8 in,
18 of them on a 6 x 7 in grid; E = 10.5e6 psi and nu = 0.3 throughout. Buckled at
2,470,000 in-lb in the test and 2,520,000 in their theory.

Inferred here:
  - sheet for covers and webs; the channel flange thickens the cover outside the
    web, bolts and rivets being perfect joints;
  - posts keep the report's axial stiffness, 186,000 lb/in, over the distance
    between cover middle planes;
  - 1 in steel end plates stand in for the end supports, which the report says
    kept the ends rectangular and clamped the covers.

X runs along the box. `bending` is 1,000,000 in-lbf, top cover in compression.""", "box_beam")
    c, web = 2.933, 14.58 - 1.25 + 0.078
    d.material("alloy", 10.5e6 * PSI, 0.3)
    d.material("steel", 30e6 * PSI, 0.3)
    A = 0.1104 * 2 * c / 6.23
    d.section("post", A * IN**2, A * A / 4 / math.pi * IN**4, A * A / 4 / math.pi * IN**4, A * A / 2 / math.pi * IN**4)
    ys = [-14.58, -web, -7, 0, 7, web, 14.58]
    nm = lambda i, j, top: "%s%d_%d" % ("t" if top else "b", i, j)
    for i in range(8):
        for j, y in enumerate(ys):
            for top in (0, 1):
                d.node(nm(i, j, top), 6 * i * IN, y * IN, (c if top else -c) * IN)
    for i in range(7):
        for top in (0, 1):
            for j in range(6):
                lip = j in (0, 5)
                d.panel("%s%d_%d" % ("top" if top else "bottom", i, j),
                        [nm(i, j, top), nm(i + 1, j, top), nm(i + 1, j + 1, top), nm(i, j + 1, top)],
                        (k, 1 if lip else k), (0.365 + (0.156 if lip else 0)) * IN, "alloy", None if lip else (42, 2 * web))
        for j in (1, 5):
            d.panel("web%d_%d" % (i, j), [nm(i, j, 0), nm(i + 1, j, 0), nm(i + 1, j, 1), nm(i, j, 1)],
                    (k, k), 0.156 * IN, "alloy", (42, 5.866))
    for i in range(1, 7):
        for j in (2, 3, 4):
            d.member("post%d_%d" % (i, j), nm(i, j, 0), nm(i, j, 1), "post", "alloy")
    for i in (0, 7):
        for j in range(1, 5):
            d.panel("end%d_%d" % (i, j), [nm(i, j, 0), nm(i, j + 1, 0), nm(i, j + 1, 1), nm(i, j, 1)],
                    (k, k), 1.0 * IN, "steel", (27, 5.866))
    d.support(nm(0, 1, 0), [True, True, True, False, False, False])
    d.support(nm(0, 5, 0), [True, False, True, False, False, False])
    d.support(nm(7, 1, 0), [False, True, True, False, False, False])
    P = 1e6 * LBF * IN / (2 * c * IN)
    share = [0.05, 0.15, 0.2, 0.2, 0.2, 0.15, 0.05]
    for i in (0, 7):
        for j in range(7):
            for top in (0, 1):
                sign = (1 if top else -1) * (1 if i == 0 else -1)
                d.load(nm(i, j, top), "Fx", sign * P * share[j], "bending")
    return d


def tn856(k=8, stringers=True):
    """NACA sheet-stringer panel 8 in end compression. `k` elements between stringers."""
    d = Deck("""NACA sheet-stringer panel in end compression, whose sheet buckled at a measured
strain.

Source: Levy, McPherson and Ramberg, NACA TN 856 (August 1942), panels 7 to 9,
Figure 1 and Tables 1 to 3 and 5, https://ntrs.nasa.gov/citations/19930081577.

From the report: sheet 16 x 12 x 0.025 in; three Z stringers 1 in deep, 0.184 sq in,
at 4 in; compressive E = 10.7e6 psi for the sheet, 10.9e6 for the stringers. The
sheet buckled between stringers at strains of 3.3, 2.5 and 2.0e-4 in panels alike but
for their rivet spacing, against 2.5e-4 in the report's theory.

Inferred here:
  - stringer inertias from the drawn section, centroid 0.5 in off the sheet;
  - rivets as a continuous joint along the stringer's centre line;
  - long edges simply supported, as the report's edge bars were meant to be;
  - ends clamped, cast into end blocks.

X runs along the stringers. `squeeze` shortens the panel by a strain of 1e-4, so a
buckling factor reads directly in units of 1e-4.""", "stiffened_panel")
    d.material("sheet", 10.7e6 * PSI, 0.3)
    d.material("stringer", 10.9e6 * PSI, 0.3)
    d.section("zed", 0.184 * IN**2, 0.030 * IN**4, 0.029 * IN**4, 2.4e-4 * IN**4)
    n = lambda i, j: "n%d_%d" % (i, j)
    L, nx = 12.0, 3 * k
    for i in range(nx + 1):
        for j in range(4 * k + 1):
            d.node(n(i, j), L * i / nx * IN, 4.0 * j / k * IN, 0)
    for i in range(nx):
        for j in range(4 * k):
            d.shells.append("{id: s%d_%d, nodes: [%s, %s, %s, %s], t_mm: %s, material: sheet}"
                            % (i, j, n(i, j), n(i + 1, j), n(i + 1, j + 1), n(i, j + 1), g(0.025 * IN)))
        for a in (1, 2, 3):
            if stringers:
                d.member("z%d_%d" % (a, i), n(i, a * k), n(i + 1, a * k), "zed", "stringer",
                         ", offset_mm: [0, 0, %s]" % g(-0.5 * IN))
    for i in range(nx + 1):
        for j in range(4 * k + 1):
            end, side = i in (0, nx), j in (0, 4 * k)
            if end:
                d.supports.append("{node: %s, fix: [false, %s, true, true, true, true], prescribed: {ux: %s}}"
                                  % (n(i, j), "true" if j == 2 * k else "false", g(-1e-4 * L * IN * i / nx)))
            elif side:
                d.support(n(i, j), [False, False, True, False, False, False])
    return d


# ---------------------------------------------------------------------------
VS = """Source: Vieira, Silva, "Elastoplastic analysis of reinforced concrete space frames
using the uniaxial and biaxial bending method", Acta Scientiarum. Technology 45,
e60188, doi:10.4025/actascitechnol.v45i1.60188, CC BY 4.0. Only its first,
linear-elastic phase is used. The paper attributes the frame to %s;
that original was not consulted.

From the source: %s.

Inferred here, because the paper's stated shear modulus E / (2(1 + 0.2)) does not
reproduce its own tables: G = 0.40 E, found by search against those tables. So
agreement in torsion is not independent evidence. The section's orientation was
inferred the same way: strong-axis bending in the plane holding %s."""


def harrison():
    d = Deck("A three-member right-angled space frame, encastre at both ends.\n\n" + VS
             % ("Harrison", "Tables 3 to 6 (pp. 12-13)",
                "global Y\nfor members 1 and 2 and global Z for member 3"), "space_frame")
    d.material("concrete", 31.57e3, 0.2, 0.4 * 31.57e3)
    d.section("s", 0.18e6, 1.35e9, 5.4e9, 3.71e9)
    for i, p in enumerate(((0, 12, 0), (12, 12, 0), (12, 12, 12), (12, 0, 12)), 1):
        d.node("n%d" % i, *(1000.0 * v for v in p))
    d.member("m1", "n1", "n2", "s", "concrete", ", roll_deg: 90")
    d.member("m2", "n2", "n3", "s", "concrete", ", roll_deg: 90")
    d.member("m3", "n3", "n4", "s", "concrete")
    d.support("n1")
    d.support("n4")
    d.load("n2", "Fy", -9807.0, "elastic")
    return d


def weaver():
    d = Deck("A three-legged space frame with inclined members, encastre at its three feet.\n\n" + VS
             % ("Gere and\nWeaver", "Tables 8 to 11 (pp. 13-14)", "global Z"), "space_frame")
    d.material("concrete", 31.57e3, 0.2, 0.4 * 31.57e3)
    d.section("s", 0.08e6, 266.667e6, 1066.667e6, 732.8e6)
    for i, p in enumerate(((4, 3, 2.25), (4, 6, 0), (0, 0, 0), (8, 0, 0), (4, 4.5, 1.125),
                           (6, 1.5, 1.125)), 1):
        d.node("n%d" % i, *(1000.0 * v for v in p))
    for i, (p, q) in enumerate(((1, 5), (5, 2), (3, 1), (1, 6), (6, 4)), 1):
        d.member("m%d" % i, "n%d" % p, "n%d" % q, "s", "concrete")
    for i in (2, 3, 4):
        d.support("n%d" % i)
    d.load("n1", "Fz", -22241.1, "elastic")
    d.load("n1", "Mx", -16.6808e6, "elastic")
    d.load("n5", "Fz", -22241.1, "elastic")
    d.load("n6", "Fy", -22241.1, "elastic")
    return d


def fixes(*dofs):
    return "[" + ", ".join("true" if d in dofs else "false" for d in ("ux", "uy", "uz", "rx", "ry", "rz")) + "]"


def tp3007(hole=0, k=16, rings=8):
    """Square graphite-epoxy plate in end compression, with a hole that many inches across."""
    d = Deck("""Square graphite-epoxy plates in end compression, %s, whose
stiffness and buckling load were measured.

Source: Nemeth, NASA TP-3007 (August 1990), pp. 3 to 5 and Tables 2 to 8,
https://ntrs.nasa.gov/citations/19900016761.

From the report: AS4/3502 plies, E1 = 18.5e6, E2 = 1.6e6, G12 = 0.832e6 psi, nu12 =
0.35 (nominal, p. 3); 9.5 in between supports each way; loaded ends clamped, sides
simply supported; laminate thicknesses from Table 8, shared equally among the plies.

Inferred here: G13 = G12 and G23 = 0.5e6 psi, which the report does not give. The
plates are so thin that halving both lowers the buckling loads by 0.5 to 1.2%%. The
ends are free to widen, as in the report's own analysis.

X is the loading direction. All six laminates are listed; the plate is the first.
Swap `laminate:` for the others. One end is pushed in by 0.001 in.""" % (
        "with a central hole %g in across" % hole if hole else "without a hole"), "plate")
    d.ply("as4_3502", 18.5e6 * PSI, 1.6e6 * PSI, 0.35, 0.832e6 * PSI, 0.832e6 * PSI, 0.5e6 * PSI)
    for name, half, repeat, H in (("p0", [0], 10, 0.11), ("p90", [90], 10, 0.11), ("p0_90", [0, 90], 5, 0.11),
                                  ("p30", [30, -30], 6, 0.1176), ("p45", [45, -45], 6, 0.13),
                                  ("p60", [60, -60], 6, 0.1176)):
        n = 2 * repeat * len(half)
        d.laminate(name, [("as4_3502", H / n * IN, a) for a in half], ", repeat: %d, symmetric: true" % repeat)
    W = 9.5
    if hole:
        k = 12
        edge = [(-1 + 2.0 * i / k, -1) for i in range(k)] + [(1, -1 + 2.0 * i / k) for i in range(k)]
        edge += [(1 - 2.0 * i / k, 1) for i in range(k)] + [(-1, 1 - 2.0 * i / k) for i in range(k)]
        n = len(edge)
        for r in range(rings + 1):
            s = (float(r) / rings) ** 1.4
            for i, (x, y) in enumerate(edge):
                c = hole / 2.0 / math.hypot(x, y)
                d.node("r%d_%d" % (r, i), *[((1 - s) * c * v + s * W / 2 * v) * IN for v in (x, y)] + [0.0])
        for r in range(rings):
            for i in range(n):
                j = (i + 1) % n
                d.shells.append("{id: s%d_%d, nodes: [r%d_%d, r%d_%d, r%d_%d, r%d_%d], laminate: p0, direction: [1, 0, 0]}"
                                % (r, i, r, i, r + 1, i, r + 1, j, r, j))
        rim = [("r%d_%d" % (rings, i), x, y) for i, (x, y) in enumerate(edge)]
    else:
        for name, x, y in (("a", 0, 0), ("b", W, 0), ("c", W, W), ("d", 0, W)):
            d.node(name, x * IN, y * IN, 0)
        d.panels.append("{id: plate, corners: [a, b, c, d], mesh: [%d, %d], laminate: p0}" % (k, k))
        rim = plate_rim(k, k)
    for name, x, y in rim:
        end = abs(x) == 1
        d.support(name, fixes(*(["ux"] if end else []) + (["uy"] if (x, y) == (-1, -1) else []) + ["uz", "ry"]
                              + (["rx"] if end else [])),
                  ", prescribed: {ux: %s}" % g(-0.001 * IN) if x == 1 else "")
    return d


def plate_rim(nx, ny):
    """Edge nodes of a panel with corners a, b, c, d, and where they lie from -1 to 1."""
    out = [("a", -1, -1), ("b", 1, -1), ("c", 1, 1), ("d", -1, 1)]
    for i in range(1, nx):
        out += [("a-b.%d" % i, -1 + 2.0 * i / nx, -1), ("c-d.%d" % i, 1 - 2.0 * i / nx, 1)]
    for j in range(1, ny):
        out += [("b-c.%d" % j, 1, -1 + 2.0 * j / ny), ("a-d.%d" % j, -1, -1 + 2.0 * j / ny)]
    return out


def sandwich(d, tf, hc, a, b, k):
    d.laminate("sandwich", [("face", tf * IN, 0), ("core", hc * IN, 0), ("face", tf * IN, 0)])
    for name, x, y in (("a", 0, 0), ("b", a, 0), ("c", a, b), ("d", 0, b)):
        d.node(name, x * IN, y * IN, 0)
    d.panels.append("{id: plate, corners: [a, b, c, d], mesh: [%d, %d], laminate: sandwich}" % (k, k))


def tn2637(k=16):
    """Sandwich plate in end compression."""
    d = Deck("""Sandwich plate in end compression: alclad 24S-T faces on a cellular cellulose
acetate core, one of 24 tested to buckling by the Forest Products Laboratory.

Source: Seide, NACA TN 2637 (February 1952), pp. 9 and 10 and Table 3, first row,
https://ntrs.nasa.gov/citations/19930083504.

From the report: faces 0.012 in, core 0.247 in, 33.00 in along the load by 39.82 in;
E = 9.9e6 psi, nu = 1/3 (its charts), core G = 3,500 psi; loaded edges simply
supported, sides clamped. Buckled at 167 lb/in; 178 in the report's theory.

Inferred here: the core carries only shear, as in the report's theory, so its other
moduli are 1 psi.

X is the loading direction. The load is 1 lbf/in on each end.""", "plate")
    tf, hc, a, b = 0.012, 0.247, 33.00, 39.82
    d.material("face", 9.9e6 * PSI, 1.0 / 3.0)
    d.ply("core", PSI, PSI, 0, PSI, 3500 * PSI, 3500 * PSI)
    sandwich(d, tf, hc, a, b, k)
    for name, x, y in plate_rim(k, k):
        side = abs(y) == 1
        d.support(name, fixes(*(["ux", "uy"] if (x, y) == (-1, -1) else ["uy"] if (x, y) == (1, -1) else [])
                              + ["uz", "rx"] + (["ry"] if side else [])))
        if abs(x) == 1:
            d.load(name, "Fx", -x * b / k * LBF * (0.5 if side else 1), "push")
    return d


def tn2581(k=16):
    """Sandwich plate under uniform pressure."""
    d = Deck("""Square sandwich plate under uniform pressure: aluminium faces on a balsa core, the
first of ten whose deflection was measured by the Forest Products Laboratory.

Source: Yen, Gunturkun and Pohle, NACA TN 2581 (December 1951), pp. 14 and 15 and
Table I, https://ntrs.nasa.gov/citations/19930083347.

From the report: faces 0.032 in, core 0.514 in, 44.20 in square; E = 10e6 psi, core
G = 12,670 psi; edges simply supported, on knife edges under one face. The middle
moved 0.168 in under 0.5408 psi; 0.171 in the report's theory.

Inferred here: nu = 0.3, the report's own worked example; the edges are held at the
middle surface; the core carries only shear, its other moduli being 1 psi.

The load is 1 psi.""", "plate")
    tf, hc, a = 0.032, 0.514, 44.20
    d.material("face", 10e6 * PSI, 0.3)
    d.ply("core", PSI, PSI, 0, PSI, 12670 * PSI, 12670 * PSI)
    sandwich(d, tf, hc, a, a, k)
    for name, x, y in plate_rim(k, k):
        d.support(name, fixes(*(["ux", "uy"] if (x, y) == (-1, -1) else ["uy"] if (x, y) == (1, -1) else []) + ["uz"]
                              + (["rx"] if abs(x) == 1 else []) + (["ry"] if abs(y) == 1 else [])))
    d.shell_loads.append("{panel: plate, pressure: %s}" % g(PSI))
    return d


def decks():
    out = {"nasa_cr4461_section%d.yaml" % s: cr4461(s) for s in (1, 2, 3, 4)}
    out["nasa_tm4371_reference_truss.yaml"] = tm4371()
    out["naca_tn872_monocoque_box.yaml"] = tn872()
    out["naca_tn872_monocoque_box_sheet.yaml"] = tn872_shell()
    out["naca_tn2414_post_box.yaml"] = tn2414()
    out["naca_tn856_stringer_panel.yaml"] = tn856()
    out["nasa_tp3007_plate.yaml"] = tp3007()
    out["nasa_tp3007_plate_hole.yaml"] = tp3007(3)
    out["naca_tn2637_sandwich_compression.yaml"] = tn2637()
    out["naca_tn2581_sandwich_pressure.yaml"] = tn2581()
    out["vieira_silva_harrison.yaml"] = harrison()
    out["vieira_silva_gere_weaver.yaml"] = weaver()
    return out


def main():
    check = "--check" in sys.argv[1:]
    os.makedirs(OUT, exist_ok=True)
    stale = []
    for name, deck in decks().items():
        path, text = os.path.join(OUT, name), deck.text()
        if check:
            old = open(path, encoding="utf-8").read() if os.path.exists(path) else None
            if old != text:
                stale.append(name)
        else:
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
    if stale:
        print("out of date: " + ", ".join(stale))
        return 1
    print("published decks " + ("up to date" if check else "written"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
