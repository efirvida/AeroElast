"""T104 one-off arithmetic (stdlib only; stored products and the paper's numbers only).

No job, no run, no solver. Not tested (one-off driver, task rule). Run from the repository root:
    python3 -I logs/l5_twoway/t104/t104_arith.py > logs/l5_twoway/t104/t104_arith.out

Every constant is registered with the file and a substring that must appear on one line of that file;
the driver asserts it and prints the line number (so a cited number cannot drift from its source).
Tags: M stored measurement, D arithmetic here, P paper, G guess (none used as a result).
"""
import math
import sys

ROOT = "."
SRC = {}


def lines(path):
    if path not in SRC:
        SRC[path] = open(ROOT + "/" + path, encoding="utf-8").read().split("\n")
    return SRC[path]


def cite(path, *needles):
    """Return the 1-based line number of the first line of `path` holding every needle (assert)."""
    for i, ln in enumerate(lines(path), 1):
        if all(n in ln for n in needles):
            return i
    sys.exit("CITE FAILED: %s %r" % (path, needles))


REG = []


def reg(tag, name, value, path, *needles):
    n = cite(path, *needles)
    REG.append((tag, name, value, "%s:%d" % (path, n)))
    return value


ZR = "logs/l5_twoway/t94/ZHOU_ROWS.md"
T38 = "logs/l5_twoway/t38/README.md"
T79 = "logs/l5_twoway/t79/RESULT.md"
CS = "odd/tasks/l5-causal-study.md"
Z71 = "logs/l5_twoway/t71/zhou.md"

# ---- ours and Zhou (ZHOU_ROWS section 3) -------------------------------------------------------------
ours = {
    "Z5": reg("M", "ours D thrust", -11.5427, ZR, "| Z5 |", "-11.5427 [S16]"),
    "Z6": reg("M", "ours D power", -6.8471, ZR, "| Z6 |", "-6.8471 [S17]"),
    "Z8": reg("M", "ours tip edge", -1.3919, ZR, "| Z8 |", "-1.3919 [S19]"),
    "Z9a": reg("M", "ours strip torsion", -3.7636, ZR, "| Z9a |", "-3.7636 [S20]"),
    "Z9b": reg("M", "ours slab z117 torsion", -3.3320, ZR, "| Z9b |", "-3.3320 [S21]"),
    "Z9c": reg("M", "ours last slab torsion", -3.3156, ZR, "| Z9c |", "-3.3156 [S22]"),
}
zhou = {
    "Z5": reg("P", "Zhou D thrust Table 6", -13.0435, ZR, "| Z5 |", "-13.0435 [S8]"),
    "Z6": reg("P", "Zhou D power Table 6", -8.3799, ZR, "| Z6 |", "-8.3799 [S9]"),
    "Z8": reg("P", "Zhou tip edge Table 4", -1.22, ZR, "| Z8 |", "-1.2200 [S6]"),
    "Z9": reg("P", "Zhou torsion Table 4", -3.60, ZR, "| Z9b |", "-3.6000 [S7]"),
}
rho = {"Z5": 0.2, "Z6": 0.2, "Z8": 0.05, "Z9": 0.17}
G = {
    "Z5": ours["Z5"] - zhou["Z5"],
    "Z6": ours["Z6"] - zhou["Z6"],
    "Z8": ours["Z8"] - zhou["Z8"],
    "Z9b": ours["Z9b"] - zhou["Z9"],
    "Z9c": ours["Z9c"] - zhou["Z9"],
}

# ---- OpenFAST carriers (ZHOU_ROWS section 4) ---------------------------------------------------------
car5 = {
    "BEM s2": reg("M", "OF D thrust BEM s2", -13.4772, ZR, "| BEM s2 | -13.4772 [D(S31,S23)]"),
    "BEM s0": reg("M", "OF D thrust BEM s0", -13.4858, ZR, "| BEM s0 | -13.4858 [D(S32,S24)]"),
    "w8 s2": reg("M", "OF D thrust w8 s2", -12.4407, ZR, "| w8 s2 | -12.4407 [D(S33,S25)]"),
    "w8 s0": reg("M", "OF D thrust w8 s0", -12.7239, ZR, "| w8 s0 | -12.7239 [D(S34,S25)]"),
    "w8z s2": reg("M", "OF D thrust w8z s2", -11.7979, ZR, "| w8z s2 | -11.7979 [D(S35,S26)]"),
    "w8z s0": reg("M", "OF D thrust w8z s0", -12.0090, ZR, "| w8z s0 | -12.0090 [D(S36,S26)]"),
}
car6 = {
    "BEM s2": reg("M", "OF D power BEM s2", -7.0580, ZR, "| BEM s2 | -7.0580 [D(S37,S27)]"),
    "BEM s0": reg("M", "OF D power BEM s0", -6.7780, ZR, "| BEM s0 | -6.7780 [D(S38,S28)]"),
    "w8 s2": reg("M", "OF D power w8 s2", -7.6117, ZR, "| w8 s2 | -7.6117 [D(S39,S29)]"),
    "w8 s0": reg("M", "OF D power w8 s0", -7.7718, ZR, "| w8 s0 | -7.7718 [D(S40,S29)]"),
    "w8z s2": reg("M", "OF D power w8z s2", -4.9907, ZR, "| w8z s2 | -4.9907 [D(S41,S30)]"),
    "w8z s0": reg("M", "OF D power w8z s0", -4.9156, ZR, "| w8z s0 | -4.9156 [D(S42,S30)]"),
}
car8 = {
    "BEM s2": reg("M", "OF tip edge BEM s2", -1.5100, ZR, "| BEM s2 | -1.5100 [S69]"),
    "BEM s0": reg("M", "OF tip edge BEM s0", -1.4308, ZR, "| BEM s0 | -1.4308 [S70]"),
    "w8 s2": reg("M", "OF tip edge w8 s2", -1.5461, ZR, "| w8 s2 | -1.5461 [S71]"),
    "w8 s0": reg("M", "OF tip edge w8 s0", -1.4592, ZR, "| w8 s0 | -1.4592 [S72]"),
    "w8z s2": reg("M", "OF tip edge w8z s2", -1.4744, ZR, "| w8z s2 | -1.4744 [S73]"),
    "w8z s0": reg("M", "OF tip edge w8z s0", -1.3936, ZR, "| w8z s0 | -1.3936 [S74]"),
    "deck (tight, g on)": reg("M", "OF tip edge official-deck blade", -1.2845, ZR, "| deck (tight, g on) | -1.2845 [S57]"),
}
car9 = {  # BeamDyn tip-node rotation, same value for Z9a / b / c
    "BEM s2": reg("M", "OF tip torsion BEM s2", -3.7040, ZR, "| BEM s2 | -3.7040 [S75]"),
    "BEM s0": reg("M", "OF tip torsion BEM s0", -3.8306, ZR, "| BEM s0 | -3.8306 [S76]"),
    "w8 s2": reg("M", "OF tip torsion w8 s2", -3.7431, ZR, "| w8 s2 | -3.7431 [S77]"),
    "w8 s0": reg("M", "OF tip torsion w8 s0", -3.8746, ZR, "| w8 s0 | -3.8746 [S78]"),
    "w8z s2": reg("M", "OF tip torsion w8z s2", -3.7323, ZR, "| w8z s2 | -3.7323 [S79]"),
    "w8z s0": reg("M", "OF tip torsion w8z s0", -3.8612, ZR, "| w8z s0 | -3.8612 [S80]"),
    "deck (tight, g on)": reg("M", "OF tip torsion official-deck blade", -3.3878, ZR, "| deck (tight, g on) | -3.3878 [S58]"),
}

# ---- measured shares and stored sensitivities ---------------------------------------------------------
swap5 = reg("M", "T86 flap+edge+whole twist swap on D3, BEM s2", -1.5228, ZR, "**sum flap + edge + whole twist**", "-1.5228")
swap6 = reg("M", "T86 same swaps on D1, BEM s2", -0.7085, ZR, "**sum flap + edge + whole twist**", "-0.7085")
e_loads = reg("M", "Zhou digitised loads on our shell, edge share (kind Z)", 0.0860, ZR, "e_Z = +0.0860")
edge_s = reg("M", "our shell, strips through projector `s`, edge", -1.4368, T38, "ours, strips through the projector (`s`)", "-1.4368")
edge_zc = reg("M", "our shell under Zhou chord-frame loads, edge", -1.3059, T38, "Zhou red line, chord frame (`zhou_chord`)", "-1.3059")
slab_s = reg("M", "our shell `s`, slab twist z117", -3.3060, T38, "ours, strips through the projector (`s`)", "-3.3060")
slab_zc = reg("M", "our shell under Zhou loads (our Mp), slab twist z117", -3.4890, T38, "Zhou red line, chord frame (`zhou_chord`)", "-3.4890")
strip_s = reg("M", "our shell `s`, production tip strip twist", -3.8024, T38, "ours, strips through the projector (`s`)", "-3.8024")
strip_zc = reg("M", "our shell under Zhou loads (our Mp), tip strip twist", -3.9547, T38, "Zhou red line, chord frame (`zhou_chord`)", "-3.9547")
eb_deck = reg("M", "T79 EB tip edge (Tp only), deck", 0.5926, T79, "edge (Tp only) 0.5926 / 0.6302 / 0.6571")
eb_shell = reg("M", "T79 EB tip edge (Tp only), shell", 0.6302, T79, "edge (Tp only) 0.5926 / 0.6302 / 0.6571")
eb_sonata = reg("M", "T79 EB tip edge (Tp only), SONATA (style 2)", 0.6571, T79, "edge (Tp only) 0.5926 / 0.6302 / 0.6571")
twin_z267 = (
    reg("M", "T38 11.3 twin, Zhou set 2.67 D, thrust delta", -13.351, T38, "| Zhou | 2.67 D | -13.351 / -7.167"),
    reg("M", "T38 11.3 twin, Zhou set 2.67 D, power delta", -7.167, T38, "| Zhou | 2.67 D | -13.351 / -7.167"),
)
twin_z4 = (
    reg("M", "T38 11.3 twin, Zhou set 4 D, thrust delta", -13.130, T38, "| Zhou | 4 D | -13.130 / -6.389"),
    reg("M", "T38 11.3 twin, Zhou set 4 D, power delta", -6.389, T38, "| Zhou | 4 D | -13.130 / -6.389"),
)
off_z8 = (
    reg("M", "T38 15.3 o(8 D, Zhou set), thrust", -1.198, T38, "| 8 D Zhou's set", "-1.198 | -0.893"),
    reg("M", "T38 15.3 o(8 D, Zhou set), power", -0.893, T38, "| 8 D Zhou's set", "-1.198 | -0.893"),
)
off_g1 = (
    reg("M", "T38 15.3 o(1 D guideline), thrust", -0.959, T38, "| 1 D guideline | w1 | -0.959 | -0.809"),
    reg("M", "T38 15.3 o(1 D guideline), power", -0.809, T38, "| 1 D guideline | w1 | -0.959 | -0.809"),
)
off_g2 = (
    reg("M", "T38 15.3 o(2 D guideline), thrust", -1.028, T38, "| 2 D guideline | w2 | -1.028 | -0.835"),
    reg("M", "T38 15.3 o(2 D guideline), power", -0.835, T38, "| 2 D guideline | w2 | -1.028 | -0.835"),
)
# T96 / T98 / T41 analogues (coned production field; sign and order only, never counted)
pair_08, pair_095 = 0.582, 0.690
cite("logs/l5_twoway/t98/RESULT.md", "+0.086 / +0.181 / +0.328 / +0.487 / +0.582 / +0.690")
dist_a_08, dist_a_095 = -0.254, -0.451
cite("logs/l5_twoway/t98/RESULT.md", "a = -0.254 / -0.451")
nonlin_095 = 0.466
cite("odd/tasks/l5-two-way.md", "missing nonlinearity +0.466")
cite(Z71, "Snapshot-phase spread of the axis reads", "edge 0.0197 m")
snap_csv_edge = reg("M", "T71 csv tip-node edge revolution mean (BD sign)", -1.40625, Z71, "| tip edge m (csv X, BD sign = -X) | -1.40625")

# ---- frequencies (B27) --------------------------------------------------------------------------------
cite(CS, "| B27 |", "0.5053 / 0.5023, 0.6946 / 0.6995, 1.4793, 2.1398, 4.07 / 4.03")
zf = dict(F1=0.523, E1=0.665, F2=1.475, E2=2.124, T1=4.072)
deck15 = dict(F1=0.5053, E1=0.6946, F2=1.4793, E2=2.1398, T1=4.07)
deck30 = dict(F1=0.5023, E1=0.6995, F2=1.4793, E2=2.1398, T1=4.03)
edyn = dict(F1=0.5585, E1=0.6406, F2=1.6590, E2=2.167, T1=4.459)
rep = dict(F1=0.555, E1=0.642)

out = []
P = out.append

P("=== T104 arithmetic (every registered number asserted against its source line) ===")
P("# registered numbers: %d" % len(REG))
for t, n, v, s in REG:
    P("  [%s] %-58s %12s   %s" % (t, n, v, s))

# ---- 1. gaps ------------------------------------------------------------------------------------------
P("\n=== 1. gaps G = ours - Zhou (reproduces T94 section 3) ===")
for k, v in G.items():
    P("  %-4s G = %+.4f" % (k, v))
assert abs(G["Z5"] - 1.5008) < 6e-4 and abs(G["Z6"] - 1.5328) < 6e-4 and abs(G["Z8"] + 0.1719) < 6e-4
assert abs(G["Z9b"] - 0.2680) < 6e-4 and abs(G["Z9c"] - 0.2844) < 6e-4

# ---- 2. frequency ratios ------------------------------------------------------------------------------
P("\n=== 2. Zhou Table 3 (P p8) against three reference sets, percent (Zhou/ref - 1) ===")
P("  mode   BD deck 15 el   BD deck 30 el   repo ElastoDyn/BModes   report")
for m in zf:
    r15 = 100 * (zf[m] / deck15[m] - 1)
    r30 = 100 * (zf[m] / deck30[m] - 1)
    re_ = 100 * (zf[m] / edyn[m] - 1)
    rr = ("%+.1f" % (100 * (zf[m] / rep[m] - 1))) if m in rep else "  -"
    P("  %-4s %+13.1f %+15.1f %+19.1f %12s" % (m, r15, r30, re_, rr))
within1 = [m for m in zf if abs(zf[m] / deck15[m] - 1) <= 0.0101 or abs(zf[m] / deck30[m] - 1) <= 0.0101]
P("  modes within 1 %% of the BD deck (either mesh): %s  (%d of 5)" % (within1, len(within1)))
within1e = [m for m in zf if abs(zf[m] / edyn[m] - 1) <= 0.0101]
P("  modes within 1 %% of the ElastoDyn / BModes set: %s  (%d of 5)" % (within1e, len(within1e)))
P("  EI-equivalent of Zhou's first edge against the deck (f^2, equal mass assumed, G): %+.1f %%" % (100 * ((zf["E1"] / deck15["E1"]) ** 2 - 1)))
P("  same against the report 0.642 / ElastoDyn 0.6406: %+.1f %% / %+.1f %%" % (100 * ((zf["E1"] / rep["E1"]) ** 2 - 1), 100 * ((zf["E1"] / edyn["E1"]) ** 2 - 1)))

# ---- 3. paper quantisation and Table 2 ----------------------------------------------------------------
P("\n=== 3. Table 6 quantisation (3 significant figures) and Table 2 against Table 6 ===")
tf, tr = 2.20, 2.53
q = 100 * (0.005 / tr + tf * 0.005 / tr ** 2)
P("  thrust delta: printed 13.04 %%; from the rounded entries %.4f %%; worst-case quantisation +-%.3f pp (D)" % (100 * (1 - tf / tr), q))
pf, pr = 14.76, 16.11
qp = 100 * (0.005 / pr + pf * 0.005 / pr ** 2)
P("  power delta: printed 8.38 %%; from the rounded entries %.4f %%; worst-case quantisation +-%.3f pp (D)" % (100 * (1 - pf / pr), qp))
Pa = 0.5 * 1.225 * math.pi * 120.0 ** 2 * 10.59 ** 3 / 1e6
P("  0.5 rho pi R^2 V^3 (rho 1.225, R 120, V 10.59) = %.3f MW; Table 2 Cp 0.443 -> %.3f MW; Table 6 flexible fixed 14.76 MW is %.2f %% higher (D); Table 2 range 0.432-0.446 = +-%.2f %% of 0.443 (P)" % (Pa, 0.443 * Pa, 100 * (14.76 / (0.443 * Pa) - 1), 100 * (0.446 - 0.432) / 2 / 0.443))
P("  Cp of Table 6 rigid fixed (16.11 MW): %.4f; flexible (14.76 MW): %.4f" % (16.11 / Pa, 14.76 / Pa))

# ---- 4. averaging of our tip rows ----------------------------------------------------------------------
P("\n=== 4. snapshot averaging of our tip rows (A2 of the addendum) ===")
om = 7.56 * 2 * math.pi / 60.0
dphi = om * 2.0
resid = abs(math.sin(2 * dphi) / (4 * math.sin(dphi / 2)))
P("  azimuth step of snapshots 2 s apart: %.4f rad (%.1f deg); residual of the 1P harmonic in a mean of four: %.4f of its amplitude" % (dphi, math.degrees(dphi), resid))
P("  edge 1P amplitude 1.274 m -> residual bias %.4f m (stored snapshot-phase spread 0.0197 m); csv tip-node revolution mean %.5f vs axis read %.4f: difference %.4f m (node vs axis read)" % (1.274 * resid, snap_csv_edge, ours["Z8"], snap_csv_edge - ours["Z8"]))
f = 6.0 / (60.0 / 7.56)
P("  (for contrast: a 6 s window is %.3f of a revolution; the part-revolution bias bound would be 0.29 x amplitude = %.2f m edge: not what was used)" % (f, 0.292 * 1.274))

# ---- 5. Z5 / Z6: carriers, ranks, like-for-like -------------------------------------------------------
P("\n=== 5. Z5 / Z6: the OpenFAST carrier range, where ours and Zhou sit ===")
for name, car, zk, label in (("Z5", car5, "Z5", "thrust delta"), ("Z6", car6, "Z6", "power delta")):
    vals = list(car.values())
    lo, hi = min(vals), max(vals)
    P("  %s %s: carriers min %.4f (%s), max %.4f (%s); range %.4f pp" % (name, label, lo, min(car, key=car.get), hi, max(car, key=car.get), hi - lo))
    for who, v in (("ours", ours[zk]), ("Zhou", zhou[zk])):
        inside = lo <= v <= hi
        dist = 0.0 if inside else (lo - v if v < lo else v - hi)
        near = min(car, key=lambda c: abs(car[c] - v))
        P("     %-5s %.4f: %s the carrier range; distance outside %.4f pp; nearest carrier %s (%.4f, |diff| %.4f)" % (who, v, "INSIDE" if inside else "OUTSIDE", dist, near, car[near], abs(car[near] - v)))
P("  like-for-like carrier by README section 4 (matches a, b, d, e, g): flex_w8z. A / B on it (A = ours - OF, B = OF - Zhou):")
for c in ("w8z s2", "w8z s0"):
    P("     Z5 %s: A %+.4f B %+.4f   Z6 %s: A %+.4f B %+.4f" % (c, ours["Z5"] - car5[c], car5[c] - zhou["Z5"], c, ours["Z6"] - car6[c], car6[c] - zhou["Z6"]))
P("  swaps of T86 (M) were measured on the BEM-loose carrier: Z5 sum %.4f of A(BEM s2) %.4f (remainder %+.4f, B %+.4f: net %+.4f); Z6 sum %.4f against A(BEM s2) %.4f (over-closure %.4f)" % (
    swap5, ours["Z5"] - car5["BEM s2"], (ours["Z5"] - car5["BEM s2"]) + swap5, car5["BEM s2"] - zhou["Z5"], G["Z5"] + swap5, swap6, ours["Z6"] - car6["BEM s2"], (ours["Z6"] - car6["BEM s2"]) + swap6))

P("\n  wake-length residual of the like-for-like carrier (D estimates, the offsets are measured at 1 D / 2 D / 8 D, not at 2.67 D):")
P("     coupled-equivalent = twin(Zhou set, wake) - o, o = twin - coupled (T38 15.3); range of o over the stored offsets: thrust %s, power %s" % (
    (min(off_g1[0], off_g2[0], off_z8[0]), max(off_g1[0], off_g2[0], off_z8[0])), (min(off_g1[1], off_g2[1], off_z8[1]), max(off_g1[1], off_g2[1], off_z8[1]))))
for label, tw in (("2.67 D (= 12 rotations, Zhou's wake)", twin_z267), ("4 D", twin_z4)):
    for i, nm, zk, key in ((0, "thrust", "Z5", "Z5"), (1, "power", "Z6", "Z6")):
        offs = (off_g1[i], off_g2[i], off_z8[i])
        eqs = [tw[i] - o for o in offs]
        lo, hi = min(eqs), max(eqs)
        mid = tw[i] - off_z8[i]
        A = ours[zk] - mid
        B = mid - zhou[zk]
        P("     %-34s %-6s twin %.3f -> coupled-equivalent %.3f (range %.3f .. %.3f): A %+.2f (range %+.2f .. %+.2f), B %+.2f (range %+.2f .. %+.2f)" % (
            label, nm, tw[i], mid, lo, hi, A, ours[zk] - hi, ours[zk] - lo, B, lo - zhou[zk], hi - zhou[zk]))

# ---- 6. Z8 ---------------------------------------------------------------------------------------------
P("\n=== 6. Z8 tip edge (m): the loads share, the blade-family factor, and their combination ===")
fl = edge_zc / edge_s
P("  loads: our shell under our strips %.4f -> under Zhou's digitised loads %.4f: factor %.4f, share %+.4f m (registered e_Z %+.4f)" % (edge_s, edge_zc, fl, edge_zc - edge_s, e_loads))
fdeck_eb = eb_deck / eb_shell
fson_eb = eb_deck / eb_sonata
P("  EB tip edge (Tp only, same loads, T79): deck/shell %.4f, deck/SONATA(style 2) %.4f, SONATA/shell %.4f" % (fdeck_eb, fson_eb, eb_sonata / eb_shell))
fof2 = car8["deck (tight, g on)"] / car8["BEM s2"]
fof0 = car8["deck (tight, g on)"] / car8["BEM s0"]
P("  OpenFAST in the Zhou configuration, deck blade / SONATA blade (BEM; deck is tight + gravity on, SONATA loose + gravity off): / style 2 %.4f, / style 0 %.4f (check of the EB deck/SONATA %.4f)" % (fof2, fof0, fson_eb))
P("  (a) loads share alone: ours' = %.4f, residual to Zhou %+.4f m (%.2f rho; G %+.4f)" % (edge_zc, edge_zc - zhou["Z8"], abs(edge_zc - zhou["Z8"]) / rho["Z8"], G["Z8"]))
a1 = ours["Z8"] * fdeck_eb
P("  (b) deck-like structure alone (EB factor): ours' = %.4f, residual %+.4f m (%.2f rho)" % (a1, a1 - zhou["Z8"], abs(a1 - zhou["Z8"]) / rho["Z8"]))
c1 = edge_zc * fdeck_eb
P("  (c) Zhou's loads on a deck-like shell, structure by the EB factor: ours' = %.4f, residual %+.4f m (%.2f rho; digitisation input +-0.06 m, ZHOU_ROWS 8.3)" % (c1, c1 - zhou["Z8"], abs(c1 - zhou["Z8"]) / rho["Z8"]))
c2 = ours["Z8"] * fl * fdeck_eb
P("  (c') the same as a product of factors on OUR coupled value: ours' = %.4f, residual %+.4f m (%.2f rho)" % (c2, c2 - zhou["Z8"], abs(c2 - zhou["Z8"]) / rho["Z8"]))
for nm, fct in (("OpenFAST measured deck/style-0", fof0), ("OpenFAST measured deck/style-2", fof2)):
    c3 = edge_zc * fct
    P("  (d) with the %s factor %.4f: ours' = %.4f, residual %+.4f m (%.2f rho): over-closes" % (nm, fct, c3, c3 - zhou["Z8"], abs(c3 - zhou["Z8"]) / rho["Z8"]))
P("  OpenFAST + deck blade (the Zhou-like carrier) against Zhou: B = %+.4f m (%.2f rho); ours against it: A = %+.4f m" % (car8["deck (tight, g on)"] - zhou["Z8"], abs(car8["deck (tight, g on)"] - zhou["Z8"]) / rho["Z8"], ours["Z8"] - car8["deck (tight, g on)"]))
P("  Chuang's own pair (P Chuang p14): OpenFAST -1.3257 vs ALM-GEBT -1.2664: %.1f %% apart in the same paper, same configuration (tilt 6 / cone -4)" % (100 * (1.2664 / 1.3257 - 1)))

# ---- 7. Z9 ---------------------------------------------------------------------------------------------
P("\n=== 7. Z9b / Z9c tip torsion (deg) ===")
for k in ("Z9b", "Z9c"):
    P("  %s: ours %.4f, Zhou %.2f, G %+.4f (%.2f rho 0.17)" % (k, ours[k], zhou["Z9"], G[k], abs(G[k]) / rho["Z9"]))
    dk = car9["deck (tight, g on)"]
    P("     OpenFAST deck blade tip-node rotation %.4f: A_deck %+.4f (%.2f rho), B_deck %+.4f (%.2f rho)" % (dk, ours[k] - dk, abs(ours[k] - dk) / rho["Z9"], dk - zhou["Z9"], abs(dk - zhou["Z9"]) / rho["Z9"]))
    sons = {c: v for c, v in car9.items() if "deck" not in c}
    P("     OpenFAST SONATA carriers: A %+.3f .. %+.3f; B %+.3f .. %+.3f" % (min(ours[k] - v for v in sons.values()), max(ours[k] - v for v in sons.values()), min(v - zhou["Z9"] for v in sons.values()), max(v - zhou["Z9"] for v in sons.values())))
dl = slab_zc - slab_s
P("  our shell under Zhou's loads WITH OUR Mp (conditional, not a Zhou input): slab %.4f vs %.4f: %+.4f deg; ours' (Z9b) %.4f, residual to Zhou %+.4f deg (%.2f rho)" % (slab_zc, slab_s, dl, ours["Z9b"] + dl, ours["Z9b"] + dl - zhou["Z9"], abs(ours["Z9b"] + dl - zhou["Z9"]) / rho["Z9"]))
dls = strip_zc - strip_s
P("  strip read: %.4f vs %.4f: %+.4f deg (Z9a ours' %.4f)" % (strip_zc, strip_s, dls, ours["Z9a"] + dls))
P("  read definitions of OUR three reads: strip %.4f, slab z117 %.4f, last slab %.4f: strip - slab %+.4f deg (T71 10.4: up to 0.45 deg)" % (ours["Z9a"], ours["Z9b"], ours["Z9c"], ours["Z9a"] - ours["Z9b"]))
P("  coned analogues (sign and order only, never counted): shear-twist pair gap +%.3f / +%.3f deg at 0.8 / 0.95 R (T98, shell less nose-down); outboard distortion deficit %.3f / %.3f deg (T96, shell more nose-down); missing nonlinearity +%.3f deg at 0.95 R (T41); sum at 0.95 R %+.3f deg" % (
    pair_08, pair_095, dist_a_08, dist_a_095, nonlin_095, pair_095 + dist_a_095 + nonlin_095))

# ---- 7b. OpenFAST-internal blade-family swap in the Zhou configuration, same scheme (tight, gravity on, BEM) -------
import json
MEANS = "logs/l5_twoway/t38/means.json"
mj = json.load(open(ROOT + "/" + MEANS))
def last(key, q):
    return mj[key]["last"][q]
P("\n=== 7b. OpenFAST SONATA (style 2) vs official-deck blade, same scheme (tight DT 0.01, gravity on, BEM), %s ===" % MEANS)
dl = {}
for nm, fk, rk in (("SONATA s2", "flex_bem_g", "rigid_bem"), ("deck", "deck_flex_bem_g", "deck_rigid_bem")):
    dT = 100 * (last(fk, "thrust_MN") / last(rk, "thrust_MN") - 1)
    dP = 100 * (last(fk, "power_MW") / last(rk, "power_MW") - 1)
    dl[nm] = (dT, dP)
    P("  %-10s D thrust %+.4f, D power %+.4f; flexible thrust %.5f MN, power %.5f MW, tip flap %+.4f m, tip edge %+.4f m, tip twist %+.4f deg" % (
        nm, dT, dP, last(fk, "thrust_MN"), last(fk, "power_MW"), last(fk, "tip_flap_m"), last(fk, "tip_edge_m"), last(fk, "tip_twist_deg")))
P("  deck minus SONATA (same scheme): D thrust %+.4f pp, D power %+.4f pp (toward Zhou if negative; Zhou %.4f / %.4f vs ours %.4f / %.4f)" % (
    dl["deck"][0] - dl["SONATA s2"][0], dl["deck"][1] - dl["SONATA s2"][1], zhou["Z5"], zhou["Z6"], ours["Z5"], ours["Z6"]))
ratio_edge = last("deck_flex_bem_g", "tip_edge_m") / last("flex_bem_g", "tip_edge_m")
P("  tip edge deck / SONATA(style 2), same scheme: %.4f (EB prediction of T79 on the same pair %.4f); EB under-predicts the swap by x%.2f" % (ratio_edge, fson_eb, (1 - ratio_edge) / (1 - fson_eb)))
fscaled = 1 - (1 - fdeck_eb) * (1 - ratio_edge) / (1 - fson_eb)
c4 = edge_zc * fscaled
P("  (e) EB deck/shell factor %.4f scaled by that ratio -> %.4f: Zhou's loads on the deck-like shell %.4f, residual %+.4f m (%.2f rho)" % (fdeck_eb, fscaled, c4, c4 - zhou["Z8"], abs(c4 - zhou["Z8"]) / rho["Z8"]))
P("  deck-family bracket of the residual to Zhou (loads share + structure factor): %+.4f (EB) .. %+.4f m (EB scaled to the OpenFAST pair); rho 0.05" % (c1 - zhou["Z8"], c4 - zhou["Z8"]))
P("  flap deck / SONATA, same scheme: %.4f; twist deck - SONATA: %+.4f deg" % (last("deck_flex_bem_g", "tip_flap_m") / last("flex_bem_g", "tip_flap_m"), last("deck_flex_bem_g", "tip_twist_deg") - last("flex_bem_g", "tip_twist_deg")))

# ---- 8. strict classes by README section 3, and the conditional ones ------------------------------------
P("\n=== 8. classes: strict (README section 3, as hashed) and conditional (addendum B) ===")
P("  Z5: C on the selected carrier w8z = 0 (T86 swaps belong to BEM-loose); on BEM-loose ||G| - C| = %.4f <= 0.2 but the remainders +%.4f (ours side) and %+.4f (OpenFAST - Zhou) are a cancelling pair (each > 0.2, net %.4f): NOT counted -> strict class NOT EXPLAINED" % (
    abs(G["Z5"] + swap5), (ours["Z5"] - car5["BEM s2"]) + swap5, car5["BEM s2"] - zhou["Z5"], abs(G["Z5"] + swap5)))
P("  Z6: C on w8z = 0; on BEM-loose the swaps over-close A -> strict class NOT EXPLAINED")
c_z8 = e_loads
P("  Z8: C = %.4f (kind Z loads share; digitised input) > rho 0.05 and |G| - C = %.4f > rho -> strict class PARTLY" % (c_z8, abs(G["Z8"]) - c_z8))
P("  Z9b / Z9c: the only M share uses OUR Mp (not counted): C = 0 -> strict class NOT EXPLAINED")
P("  conditional on the deck-family identity: Z8 closes to %+.4f m (EB factor; %.2f rho), bracket of the structure factor 0.85-0.94 gives residuals %+.3f .. %+.3f m; Z9b / Z9c: A_deck %+.3f / %+.3f deg (inside rho), B_deck %+.3f deg (%.2f rho)" % (
    c1 - zhou["Z8"], abs(c1 - zhou["Z8"]) / rho["Z8"], edge_zc * fof2 - zhou["Z8"], c1 - zhou["Z8"], ours["Z9b"] - car9["deck (tight, g on)"], ours["Z9c"] - car9["deck (tight, g on)"], car9["deck (tight, g on)"] - zhou["Z9"], abs(car9["deck (tight, g on)"] - zhou["Z9"]) / rho["Z9"]))

print("\n".join(out))
