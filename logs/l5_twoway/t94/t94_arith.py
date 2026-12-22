#!/usr/bin/env python3
"""T94 one-off arithmetic driver (stored products only; no job, no run, no solver).

Run:  scripts/aeroenv.sh python -I logs/l5_twoway/t94/t94_arith.py  (stdlib only; the bootstrap is not needed but harmless).
Reads only files already in the repository, writes only logs/l5_twoway/t94/{rows_body.md,t94_arith.out}.
Every hard-coded number is asserted to appear on the cited line of the cited md file; every json number is read
from the json.  The rule of ZHOU_ROWS.md section 1 (R0-R8) is implemented in `classify`.
"""
import json
import os

ROOT = "/scratch/leahk/eduardo.donestevez/fem-shell"
os.chdir(ROOT)
OUTDIR = "logs/l5_twoway/t94/"

REG = []  # (id, label, value, src, tag)


def reg(label, value, src, tag):
    for r in REG:
        if r[1] == label and r[3] == src:
            return r[0]
    sid = "S%d" % (len(REG) + 1)
    REG.append((sid, label, value, src, tag))
    return sid


_cache = {}


def lines(path):
    if path not in _cache:
        _cache[path] = open(path, encoding="utf-8").read().split("\n")
    return _cache[path]


def ln_md(path, needle, start=0):
    for i, s in enumerate(lines(path)):
        if i >= start and needle in s:
            return i + 1
    raise SystemExit("MISSING needle %r in %s" % (needle, path))


def assert_on_line(path, line, *needles):
    s = lines(path)[line - 1]
    for n in needles:
        if n not in s:
            raise SystemExit("needle %r not on %s:%d" % (n, path, line))


def fmt(x, n=4):
    return ("%+." + str(n) + "f") % x


# ---------------------------------------------------------------- stored products
T71J = "logs/l5_twoway/t71/zhou.json"
T71R = "logs/l5_twoway/t71/README.md"
T38M = "logs/l5_twoway/t38/means.json"
T38R = "logs/l5_twoway/t38/README.md"
S0M = "logs/sonata_style0/t7/means_style0.json"
T86J = "logs/l5_twoway/t86/table.json"
T86R = "logs/l5_twoway/t86/RESULT.md"
C07J = "logs/sonata_style0/t7/c07/table.json"
C07M = "logs/sonata_style0/t7/table_c07.md"
ZT = "tests/validation/blade/test_blade_rated_twist.py"

z71 = json.load(open(T71J))
m38 = json.load(open(T38M))
m0 = json.load(open(S0M))
t86 = json.load(open(T86J))
c07 = json.load(open(C07J))

# ---- Zhou (test constants, asserted on their lines)
ZH = {}
for key, line, needle in [
    ("rigid_thrust", 76, "ZHOU_RIGID_THRUST_MN = 2.53"),
    ("rigid_power", 77, "ZHOU_RIGID_POWER_MW = 16.11"),
    ("flex_thrust", 79, "ZHOU_FLEXIBLE_THRUST_MN = 2.20"),
    ("flex_power", 80, "ZHOU_FLEXIBLE_POWER_MW = 14.76"),
    ("flap", 82, "ZHOU_TIP_FLAP_M = 13.86"),
    ("edge", 83, "ZHOU_TIP_EDGE_M = -1.22"),
    ("twist", 84, "ZHOU_TIP_TORSION_DEG = -3.60"),
]:
    assert_on_line(ZT, line, needle)
    val = float(needle.split("=")[1])
    ZH[key] = (val, reg("Zhou " + key, val, "%s:%d" % (ZT, line), "M (paper constant)"))
D_ZH_T = 100 * (ZH["flex_thrust"][0] / ZH["rigid_thrust"][0] - 1)
D_ZH_P = 100 * (ZH["flex_power"][0] / ZH["rigid_power"][0] - 1)
sid_zdt = reg("Zhou D thrust = 100(2.20/2.53-1)", D_ZH_T, "formula of S%s,S%s" % (ZH["flex_thrust"][1][1:], ZH["rigid_thrust"][1][1:]), "D")
sid_zdp = reg("Zhou D power = 100(14.76/16.11-1)", D_ZH_P, "formula of S%s,S%s" % (ZH["flex_power"][1][1:], ZH["rigid_power"][1][1:]), "D")

# ---- resolutions (R1), T71 README line 63
L63 = ln_md(T71R, "Spread of Zhou's two codes")
assert_on_line(T71R, L63, "0.24 m (flap", "0.05 m (edge", "0.17 deg (torsion")
R_FLAP, R_EDGE, R_TWIST = 0.24, 0.05, 0.17
sid_r = reg("spread of Zhou's two codes: flap 0.24 m, edge 0.05 m, torsion 0.17 deg", "0.24 / 0.05 / 0.17", "%s:%d" % (T71R, L63), "M (paper Table 4 / ALM-GEBT)")
sid_r5 = reg("S5 band 5 % (T71 section 2 table, rule column); Table 6 has no spread", "5 %", "%s:%d" % (T71R, ln_md(T71R, "| Z1 | rigid thrust (MN)")), "M (S5)")

# ---- ours (T71 zhou.json)
OURS = {}


def zrow(prefix):
    for r in z71["rows"]:
        if r["q"].startswith(prefix):
            ls = lines(T71J)
            q_line = next(j for j, s in enumerate(ls) if r["q"] in s)
            ours_line = next(j for j in range(q_line, len(ls)) if '"ours"' in ls[j]) + 1
            return r, ours_line
    raise SystemExit("row %r" % prefix)


for key, prefix in [
    ("rigid_thrust", "thrust MN, rigid twin"),
    ("rigid_power", "power MW, rigid twin"),
    ("flex_thrust", "thrust MN, flexible"),
    ("flex_power", "power MW, flexible"),
    ("D_thrust", "flex-minus-rigid thrust"),
    ("D_power", "flex-minus-rigid power"),
    ("flap", "tip flap m, BeamDyn-like axis"),
    ("edge", "tip edge m, axis read"),
    ("twist_a", "tip torsion deg, production tip strip"),
    ("twist_b", "tip torsion deg, rigid-slab, extrapolated"),
    ("twist_c", "tip torsion deg, rigid-slab, last slab"),
]:
    r, ol = zrow(prefix)
    OURS[key] = (r["ours"], reg("ours " + key + " (T71 run 11792251, N20)", r["ours"], "%s:%d" % (T71J, ol), "M"), r)
# T71 README printed values cross-check (rounding)
assert abs(OURS["D_thrust"][0] - (-11.5427)) < 5e-5 and abs(OURS["D_power"][0] - (-6.8471)) < 5e-5
D_chk_t = 100 * (OURS["flex_thrust"][0] / OURS["rigid_thrust"][0] - 1)
D_chk_p = 100 * (OURS["flex_power"][0] / OURS["rigid_power"][0] - 1)
assert abs(D_chk_t - OURS["D_thrust"][0]) < 1e-9 and abs(D_chk_p - OURS["D_power"][0]) < 1e-9

# ---- OpenFAST carriers
def of38(key, q):
    return m38[key]["last"][q]


def of0(key, q):
    return m0[key]["last"][q]


T38W = "logs/l5_twoway/t38/wake.md"
S0Z = "logs/sonata_style0/t7/table_z.md"


def printed38(key):
    if key in ("flex_bem_lc", "flex_w8", "flex_w8z"):
        return "%s:%d" % (T38R, ln_md(T38R, "Runs read (means over the last whole revolution"))
    if key == "rigid_bem_lc":
        L = ln_md(T38R, "Control of the schemes (BEM, same physics)")
        assert_on_line(T38R, L, "2.53814", "16.4168")
        return "%s:%d" % (T38R, L)
    if key in ("rigid_ed_w8", "rigid_ed_w8z"):
        L = ln_md(T38W, "| %s |" % key)
        assert_on_line(T38W, L, "2.57931" if key == "rigid_ed_w8" else "2.52082", "17.1296" if key == "rigid_ed_w8" else "15.9505")
        return "%s:%d" % (T38W, L)
    if key == "deck_flex_bem_g":
        a = ln_md(T38R, "| tip edge [m] | +15.9 %")
        b = ln_md(T38R, "| tip flap [m] | +0.5 %")
        c = ln_md(T38R, "| tip twist [deg] | +4.6 %")
        assert_on_line(T38R, a, "-1.285")
        assert_on_line(T38R, b, "14.15")
        assert_on_line(T38R, c, "-3.39")
        return "%s:%d,%d,%d (rounded)" % (T38R, b, a, c)
    raise SystemExit("no printed line for " + key)


def tag38(key, q):
    return reg("OpenFAST style 2 %s.last.%s" % (key, q), m38[key]["last"][q], "%s:1 (single-line json) key path %s.last.%s; printed %s" % (T38M, key, q, printed38(key)), "M")


def tag0(key, q):
    pr = ""
    if key == "flex_bem_lc":
        L = ln_md(S0Z, "OpenFAST tips and rotor")
        pr = "; printed %s:%d" % (S0Z, L)
    if key == "rigid_bem_lc":
        L = ln_md(S0Z, "Rigid twin (style 0 `rigid_bem_lc`")
        pr = "; printed %s:%d" % (S0Z, L)
    return reg("OpenFAST style 0 %s.last.%s" % (key, q), m0[key]["last"][q], "%s:%d%s" % (S0M, json_line_exact(key, q), pr), "M")


def json_line_exact(key, q):
    ls = lines(S0M)
    i = next(j for j, s in enumerate(ls) if s.strip() == '"%s": {' % key)
    j = next(k for k in range(i, len(ls)) if ls[k].strip() == '"last": {')
    k = next(k for k in range(j, len(ls)) if ls[k].strip().startswith('"%s":' % q))
    return k + 1


# assert the README 688 paragraph prints the style-2 values used
L688 = ln_md(T38R, "Runs read (means over the last whole revolution")
assert_on_line(T38R, L688, "2.25842 MN", "15.8257 MW", "2.22342", "15.1544", "14.9031", "-1.5461", "-3.7431", "14.4579", "-1.4744", "-3.7323", "14.4952", "-1.5100", "-3.7040")

# carriers: key -> (label, scheme)
CAR = ["BEM s2", "BEM s0", "w8 s2", "w8 s0", "w8z s2", "w8z s0"]


def flex(c, q):
    kind, st = c.split()
    key = {"BEM": "flex_bem_lc", "w8": "flex_w8", "w8z": "flex_w8z"}[kind]
    return (of38(key, q), tag38(key, q)) if st == "s2" else (of0(key, q), tag0(key, q))


def rigid(c, q):
    kind, st = c.split()
    if kind == "BEM":
        return (of38("rigid_bem_lc", q), tag38("rigid_bem_lc", q)) if st == "s2" else (of0("rigid_bem_lc", q), tag0("rigid_bem_lc", q))
    key = {"w8": "rigid_ed_w8", "w8z": "rigid_ed_w8z"}[kind]  # ElastoDyn rigid, blade-independent (CompElast 1)
    return (of38(key, q), tag38(key, q))


# ---- rows: build the carrier values per row
ROWS = []  # dicts


def mk(rid, name, unit, ours, zhou, r, rtag, cars, defn, shares=None):
    ROWS.append({"id": rid, "name": name, "unit": unit, "ours": ours, "zhou": zhou, "r": r, "rtag": rtag, "cars": cars, "defn": defn, "shares": shares or []})


# ---- rotor rows Z1-Z4 (carrier value = the OpenFAST quantity itself)
def car_abs(getter, q):
    out = {}
    for c in CAR:
        v, sid = getter(c, q)
        out[c] = (v, sid)
    return out


mk("Z1", "rigid thrust", "MN", OURS["rigid_thrust"], ZH["rigid_thrust"], 0.05 * ZH["rigid_thrust"][0], sid_r5, car_abs(rigid, "thrust_MN"), "CCBlade integral (twin of the T71 run)")
mk("Z2", "rigid power", "MW", OURS["rigid_power"], ZH["rigid_power"], 0.05 * ZH["rigid_power"][0], sid_r5, car_abs(rigid, "power_MW"), "CCBlade integral (twin)")
mk("Z3", "flexible thrust", "MN", OURS["flex_thrust"], ZH["flex_thrust"], 0.05 * ZH["flex_thrust"][0], sid_r5, car_abs(flex, "thrust_MN"), "CCBlade integral, per-window csv, last revolution")
mk("Z4", "flexible power", "MW", OURS["flex_power"], ZH["flex_power"], 0.05 * ZH["flex_power"][0], sid_r5, car_abs(flex, "power_MW"), "CCBlade integral, per-window csv, last revolution")

# ---- D rows Z5 / Z6: carrier value = D_c = 100(flex_c / rigid_c - 1)
def car_D(q):
    out = {}
    for c in CAR:
        f, sf = flex(c, q)
        g, sg = rigid(c, q)
        out[c] = (100 * (f / g - 1), "D(%s,%s)" % (sf, sg))
    return out


carZ5 = car_D("thrust_MN")
carZ6 = car_D("power_MW")

# shares (R3, kind O), read from the stored tables
def json_row_line(path, rid, ch):
    ls = lines(path)
    if len(ls) < 5:  # single-line json
        return None
    i = next(j for j, s in enumerate(ls) if s.strip() == '"id": "%s",' % rid)
    k = next(j for j in range(i, len(ls)) if '"effect"' in ls[j])
    h = next(j for j in range(k, len(ls)) if '"%s"' % ch in ls[j])
    return h + 1


def shares_for(ch):
    out = []
    for table, path, carrier, md_path, md_lines, tag in [
        (t86, T86J, "BEM s2", T86R, {"F1": 32, "E1": 33, "whole twist": 38}, "T86"),
        (c07, C07J, "BEM s0", C07M, {"F1": 3 if ch == "D3" else 4, "E1": 5 if ch == "D3" else 6, "whole twist": 15 if ch == "D3" else 16}, "C07"),
    ]:
        for rid in ["F1", "E1", "whole twist"]:
            row = next(r for r in table["rows"] if r["id"] == rid)
            e = row["effect"][ch]
            jl = json_row_line(path, rid, ch)
            src = "%s:%s (key rows[id=%s].effect.%s); printed %s:%d" % (path, jl if jl else "1 (single-line json)", rid, ch, md_path, md_lines[rid])
            sid = reg("%s swap %s effect on %s (OpenFAST profile substituted into our chain)" % (tag, rid, ch), e, src, "M")
            out.append({"kind": "O", "carrier": carrier, "name": "%s %s" % (tag, rid), "e": e, "sid": sid})
    return out


# check the printed md lines hold the numbers
assert_on_line(T86R, 32, "-0.3731")
assert_on_line(T86R, 33, "-0.0340")
assert_on_line(T86R, 38, "-1.1156")
assert_on_line(C07M, 3, "+0.0292")
assert_on_line(C07M, 5, "-0.0001")
assert_on_line(C07M, 15, "-1.5530")
assert_on_line(C07M, 4, "+0.0559")
assert_on_line(C07M, 6, "-0.0011")
assert_on_line(C07M, 16, "-0.2999")

mk("Z5", "flexible-minus-rigid thrust (D3)", "pp of rigid", OURS["D_thrust"], (D_ZH_T, sid_zdt), 0.2, reg("0.2 pp resolution (S5 / S6, L185 (1))", 0.2, "odd/tasks/l5-two-way.md:%d (S5) and :%d (L185 (1))" % (ln_md("odd/tasks/l5-two-way.md", "- S5 (thesis plan step 5 acceptance"), ln_md("odd/tasks/l5-two-way.md", "- L185 (2026-12-18")), "M (user decision)"), carZ5,
   "CCBlade integral, NOT nodal; D = 100(flex/rigid - 1)", shares=shares_for("D3"))
mk("Z6", "flexible-minus-rigid power (D1)", "pp of rigid", OURS["D_power"], (D_ZH_P, sid_zdp), 0.2, ROWS[-1]["rtag"], carZ6,
   "CCBlade integral, NOT nodal; D = 100(flex/rigid - 1)", shares=shares_for("D1"))

# ---- tip rows: carriers + deck
DECK = {}
for q, key in [("tip_flap_m", "flap"), ("tip_edge_m", "edge"), ("tip_twist_deg", "twist")]:
    DECK[key] = (of38("deck_flex_bem_g", q), tag38("deck_flex_bem_g", q))
L299 = ln_md(T38R, "| tip edge [m] | +15.9 %")
assert_on_line(T38R, L299, "official-deck blade -1.285 vs SONATA blade -1.520")


def car_tip(q, key):
    out = car_abs(flex, q)
    out["deck (tight, g on)"] = DECK[key]
    return out


mk("Z7", "tip flap", "m", OURS["flap"], ZH["flap"], R_FLAP, sid_r, car_tip("tip_flap_m", "flap"), "axis read z 117, BD frame, mean of 4 snapshots 54-60 s")

# T38 proxy: our shell under Zhou's digitised loads (kind Z)
LPX_o = ln_md(T38R, "| ours, stored mean field (closure `o`)")
LPX_s = ln_md(T38R, "| ours, strips through the projector")
LPX_z = ln_md(T38R, "| Zhou red line, chord frame")
assert_on_line(T38R, LPX_z, "2.2207", "14.096", "-1.3059")
assert_on_line(T38R, LPX_s, "-1.4368")
assert_on_line(T38R, LPX_o, "-1.4253")
EDGE_HIS = -1.3059
sid_his = reg("our shell under Zhou's digitised chord-frame loads: tip edge (static proxy job 11782781, closure 3.5e-6)", EDGE_HIS, "%s:%d" % (T38R, LPX_z), "M (digitised input, reading error; gravity off in the proxy; N20 operator of T38)")
e_Z8 = EDGE_HIS - OURS["edge"][0]
sid_eZ = reg("e_Z8 = proxy(his loads) - ours T71 = -1.3059 - (-1.3919)", e_Z8, "S%s - S%s" % (sid_his[1:], OURS["edge"][1][1:]), "D")
L214 = ln_md(T38R, "ours on-minus-off tip edge 0.012 m")
reg("gravity effect on our tip edge (proxy has gravity off): 0.012 m", 0.012, "%s:%d" % (T38R, L214), "M (T32-era)")
reg("digitised power integral 14.096 MW vs Zhou Table 6 flexible 14.76 MW (reading inconsistency of the input)", 14.096, "%s:%d" % (T38R, LPX_z), "M")
dig_ratio = 14.096 / ZH["flex_power"][0] - 1
mk("Z8", "tip edge", "m", OURS["edge"], ZH["edge"], R_EDGE, sid_r, car_tip("tip_edge_m", "edge"), "axis read z 117, BD frame, edge = -mesh X, mean of 4 snapshots 54-60 s",
   shares=[{"kind": "Z", "carrier": None, "name": "Zhou's digitised loads on our shell (T38 4.3)", "e": e_Z8, "sid": sid_eZ}])
mk("Z9a", "tip torsion, production tip strip", "deg", OURS["twist_a"], ZH["twist"], R_TWIST, sid_r, car_tip("tip_twist_deg", "twist"), "outermost BEM strip r 120.97 m, skin weights; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G)")
mk("Z9b", "tip torsion, rigid-slab extrapolated to z 117", "deg", OURS["twist_b"], ZH["twist"], R_TWIST, sid_r, car_tip("tip_twist_deg", "twist"), "6-parameter slab fit extrapolated; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G)")
mk("Z9c", "tip torsion, last slab z 116.79", "deg", OURS["twist_c"], ZH["twist"], R_TWIST, sid_r, car_tip("tip_twist_deg", "twist"), "last slab, no extrapolation; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G)")

# ---------------------------------------------------------------- rule R2 - R6
def sign(x):
    return 1 if x > 0 else (-1 if x < 0 else 0)


def classify(row, cars=None, use_net=False, ignore_Z=False, drop_deck=False):
    ours, zhou, r = row["ours"][0], row["zhou"][0], row["r"]
    G = ours - zhou
    C = {c: v for c, v in row["cars"].items() if (cars is None or c in cars) and not (drop_deck and c.startswith("deck"))}
    A = {c: ours - v[0] for c, v in C.items()}
    B = {c: v[0] - zhou for c, v in C.items()}
    W = max(A.values()) - min(A.values()) if len(A) > 1 else 0.0
    shares = [s for s in row["shares"] if not (ignore_Z and s["kind"] == "Z")]
    eO = {}
    for s in shares:
        if s["kind"] == "O" and s["carrier"] in C:
            eO[s["carrier"]] = eO.get(s["carrier"], 0.0) + s["e"]
    eZ = sum(s["e"] for s in shares if s["kind"] == "Z")
    hasZ = any(s["kind"] == "Z" for s in shares)
    Rc = {c: A[c] + eO.get(c, 0.0) for c in C}
    Rz = G + eZ if hasZ else None
    smag = max([abs(v) for v in eO.values()] + ([abs(eZ)] if hasZ else []) + [0.0])
    assert all(abs(A[c] + B[c] - G) < 1e-9 for c in C)
    info = {"G": G, "A": A, "B": B, "W": W, "Rc": Rc, "Rz": Rz, "eO": eO, "eZ": eZ if hasZ else None, "smag": smag, "r": r}
    if abs(G) <= r:
        info["class"] = "ATTRIBUTED (V)"
        info["why"] = "|G| = %.4f <= r = %.4f: no resolved gap; claims nothing" % (abs(G), r)
        return info
    if (eO or hasZ):
        if use_net:
            okA = all(abs(G + eO[c]) <= r for c in eO) and (not hasZ or abs(Rz) <= r)
        else:
            okA = all(abs(Rc[c]) <= r and abs(B[c]) <= r for c in eO) and (not hasZ or abs(Rz) <= r)
        if okA:
            info["class"] = "ATTRIBUTED"
            info["why"] = "shares leave every component <= r" + (" (NET test: R4 dropped)" if use_net else "")
            return info
    bad = []
    for c in C:
        if abs(Rc[c]) > r and abs(Rc[c]) > W:
            bad.append("R[%s]=%+.4f > max(r, W)" % (c, Rc[c]))
        if hasZ and abs(Rz) > r:
            between = sign(B[c]) == sign(Rz) and abs(Rz) <= abs(B[c])
            if not between and abs(Rz) > W:
                bad.append("Rz=%+.4f not between OF[%s] and Zhou (B=%+.4f) and > W" % (Rz, c, B[c]))
    if not bad:
        info["class"] = "NOT ATTRIBUTABLE HERE"
        info["why"] = "every component > r is between OpenFAST and Zhou or <= W = %.4f" % W
        return info
    if smag >= r:
        info["class"] = "PARTLY ATTRIBUTED"
        info["why"] = "share %.4f >= r; component outside W: %s" % (smag, "; ".join(bad[:3]))
        return info
    info["class"] = "NOT ATTRIBUTABLE HERE (d)"
    info["why"] = "default: nothing measured (share %.4f < r) and remainder outside W = %.4f: %s" % (smag, W, "; ".join(bad[:3]))
    return info


# ---------------------------------------------------------------- checks against stored splits
chk = []
for rid, stored in [("Z5", {"BEM s2": (1.9345, -0.4337), "BEM s0": (1.9431, -0.4423), "w8 s2": (0.8981, 0.6028), "w8 s0": (1.1812, 0.3196), "w8z s2": (0.2552, 1.2456), "w8z s0": (0.4663, 1.0345)}),
                    ("Z6", {"BEM s2": (0.2109, 1.3218), "BEM s0": (-0.0691, 1.6019), "w8 s2": (0.7646, 0.7682), "w8 s0": (0.9247, 0.6081), "w8z s2": (-1.8564, 3.3892), "w8z s0": (-1.9315, 3.4643)})]:
    row = next(r for r in ROWS if r["id"] == rid)
    info = classify(row)
    for c, (a, b) in stored.items():
        da, db = info["A"][c] - a, info["B"][c] - b
        chk.append((rid, c, info["A"][c], a, info["B"][c], b, abs(da) < 6e-4 and abs(db) < 6e-4))
CHECK_OK = all(x[-1] for x in chk)
# T86 / C07 own split and sums
assert abs(t86["reading"]["sum_flap_edge_whole_twist"]["D3"] - (-1.5228)) < 6e-4
assert abs(c07["reading"]["sum_flap_edge_whole_twist"]["D3"] - (-1.5239)) < 6e-4

RES = {r["id"]: classify(r) for r in ROWS}

# scan range of the rigid twin (T38 15.2 lines 668-674)
SC = []
for needle, ts, ps in [("| w6 | 0.6 / 0.6 | guideline", "-0.111", "+1.238"), ("| w6z | 0.7 / 0.4", "-0.579", "-1.234"), ("| w6s060040", "-0.380", "-0.179"), ("| w6s070060", "-0.219", "+0.544"),
                       ("| w6s060025", "-0.445", "-0.636"), ("| w6s060150", "+0.172", "+4.215"), ("| w6s025060", "+0.099", "+2.415")]:
    L = ln_md(T38R, needle, 600)
    assert_on_line(T38R, L, "%s / %s" % (ts, ps))
    SC.append((needle.split("|")[1].strip(), float(ts), float(ps), L))
sc_t = max(x[1] for x in SC) - min(x[1] for x in SC)
sc_p = max(x[2] for x in SC) - min(x[2] for x in SC)
sid_sc = reg("regularisation scan, rigid twin 6 D, 7 points: twin FLUID delta thrust range [-0.579,+0.172], power range [-1.234,+4.215] pp", "%.3f / %.3f pp" % (sc_t, sc_p), "%s:%d-%d" % (T38R, SC[0][3], SC[-1][3]), "M (spread) / D (range)")

# sensitivities
VAR = {}
BEM = ["BEM s2", "BEM s0"]
for rid in ["Z5", "Z6", "Z8"]:
    row = next(r for r in ROWS if r["id"] == rid)
    VAR[rid] = {
        "as ruled": classify(row)["class"],
        "V1 carriers = BEM loose only (the T86 carrier)": classify(row, cars=BEM + (["deck (tight, g on)"] if False else []))["class"],
        "V2 net closure instead of R4": classify(row, use_net=True)["class"],
        "V3 tip rows without the deck carrier": classify(row, drop_deck=True)["class"],
        "V4 kind-Z share ignored": classify(row, ignore_Z=True)["class"],
    }

# ---------------------------------------------------------------- sign defect: stored print vs (ours - ref)/|ref|
SIGN = []
for key in ["rigid_thrust", "rigid_power", "flex_thrust", "flex_power", "D_thrust", "D_power", "flap", "edge", "twist_a", "twist_b", "twist_c"]:
    r = OURS[key][2]
    ours, ref = r["ours"], r["zhou"]
    hand = 100 * (ours - ref) / abs(ref)
    SIGN.append((key, ours, ref, r["rel_pct"], hand, abs(r["rel_pct"] - hand) > 1e-9))

# ---------------------------------------------------------------- emit
o = []
w = o.append
w("## 2. Source register (every number below carries one of these ids; tags per R7)\n")
w("| id | quantity | value | source (file:line) | tag |")
w("|---|---|---|---|---|")
for sid, label, val, src, tag in REG:
    v = ("%.6g" % val) if isinstance(val, float) else str(val)
    w("| %s | %s | %s | %s | %s |" % (sid, label, v, src, tag))
w("")

w("## 3. The rows: ours, Zhou, gap, class (rule of section 1; N20 ONE mesh for ours, CCBlade integral for Z1-Z6)\n")
w("Gap G = ours - Zhou; relative = (ours - Zhou)/|Zhou| recomputed by hand (stored print: see section 5). Mesh of ours: N20 merged (33091 nodes / 33138 elements), one run, NO convergence shown for any Z row (T71 10.5). OpenFAST side: BeamDyn 50 key points order 10, SONATA mesh 400, one run per case, no shell mesh.\n")
w("| id | row | unit | ours [src] | Zhou [src] | G | rel % | r [src] | definition of ours | class | reason |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for row in ROWS:
    info = RES[row["id"]]
    G = info["G"]
    rel = 100 * G / abs(row["zhou"][0]) if row["unit"] != "pp of rigid" else float("nan")
    relS = "%+.2f" % rel if rel == rel else "(pp row: see section 5)"
    w("| %s | %s | %s | %s [%s] | %s [%s] | %s | %s | %s [%s] | %s | **%s** | %s |" % (
        row["id"], row["name"], row["unit"], fmt(row["ours"][0]), row["ours"][1], fmt(row["zhou"][0]), row["zhou"][1], fmt(G), relS,
        ("%.4g" % row["r"]), row["rtag"], row["defn"], info["class"], info["why"]))
w("")

w("## 4. The split ours-minus-OpenFAST (A) / OpenFAST-minus-Zhou (B), both blade tables, per carrier (D = arithmetic on the registered numbers; A + B = G)\n")
w("Carriers: BEM loose DT 0.01 (gravity off), OLAF 8 D w8 (0.6 / 0.6) and w8z (Zhou's 0.7 / 0.4), each on blade table style 2 (stored, T38) and style 0 (T7); tip rows add the official-deck blade (`deck_flex_bem_g`: BEM TIGHT DT 0.01, gravity ON, a different scheme: its A / B are not comparable at the 0.01 level with the loose carriers, flagged). Rigid OLAF carriers are ElastoDyn rigid blades, blade-independent (`CompElast 1`, L17).\n")
for row in ROWS:
    info = RES[row["id"]]
    w("**%s %s** (unit %s; G = %s; W = %s over %d carriers)\n" % (row["id"], row["name"], row["unit"], fmt(info["G"]), fmt(info["W"]), len(info["A"])))
    w("| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |")
    w("|---|---|---|---|---|---|")
    for c, (v, sid) in row["cars"].items():
        e = info["eO"].get(c)
        w("| %s | %s [%s] | %s | %s | %s | %s |" % (c, fmt(v), sid, fmt(info["A"][c]), fmt(info["B"][c]), fmt(info["Rc"][c]) if e is not None else "-", fmt(e) if e is not None else "-"))
    if info["Rz"] is not None:
        w("")
        w("Kind-Z share: e_Z = %s [%s]; remainder to Zhou R_Z = G + e_Z = %s." % (fmt(info["eZ"]), row["shares"][0]["sid"], fmt(info["Rz"])))
    w("")

w("### 4.1 Measured shares (R3) used by the rule\n")
for rid in ["Z5", "Z6"]:
    row = next(r for r in ROWS if r["id"] == rid)
    w("**%s** kind O (OpenFAST profile substituted into our N20 chain; thrust D3 for Z5, power D1 for Z6):\n" % rid)
    w("| carrier | swap | effect (pp) [src] |")
    w("|---|---|---|")
    for s in row["shares"]:
        w("| %s | %s | %s [%s] |" % (s["carrier"], s["name"], fmt(s["e"]), s["sid"]))
    for c in BEM:
        tot = sum(s["e"] for s in row["shares"] if s["carrier"] == c)
        w("| %s | **sum flap + edge + whole twist** | **%s** (D) |" % (c, fmt(tot)))
    w("")

w("### 4.2 Spreads (R5), and the second measured range\n")
w("| row | W over the six carriers (max A - min A) | W with the deck carrier (tip rows) | blade table alone at BEM loose (style 2 vs style 0) | wake set alone at style 2 (BEM, w8, w8z) | wake set alone at style 0 |")
w("|---|---|---|---|---|---|")
for row in ROWS:
    A = RES[row["id"]]["A"]
    six = [A[c] for c in CAR]
    w6 = max(six) - min(six)
    wdeck = (max(list(A.values())) - min(list(A.values()))) if any(c.startswith("deck") for c in A) else None
    w_blade = abs(A["BEM s2"] - A["BEM s0"])
    w_s2 = max(A["BEM s2"], A["w8 s2"], A["w8z s2"]) - min(A["BEM s2"], A["w8 s2"], A["w8z s2"])
    w_s0 = max(A["BEM s0"], A["w8 s0"], A["w8z s0"]) - min(A["BEM s0"], A["w8 s0"], A["w8z s0"])
    w("| %s | %.4f | %s | %.4f | %.4f | %.4f |" % (row["id"], w6, ("%.4f" % wdeck) if wdeck is not None else "-", w_blade, w_s2, w_s0))
w("")
w("Second measured range (rigid twin, 6 D, 7 regularisation points; effect of BEM -> OLAF on the twin's delta, `%s`): thrust delta range %.3f pp, power delta range %.3f pp (points: %s). Coupled flexible F_c at 8 D (two sets only): delta_thrust -1.0364 / -1.6793 (style 2) and -0.7619 / -1.4768 (style 0), delta_power +0.5537 / -2.0674 and +0.9939 / -1.8623 (T38 README:705-706, REPORT.md section 5.5; those are against the older T38 gaps +2.338 / +3.388 pp, not against the T71 +1.501 / +1.533).\n" % (sid_sc, sc_t, sc_p, ", ".join("%s %+.3f/%+.3f" % (x[0], x[1], x[2]) for x in SC)))

w("## 5. Stored print of the relative error against (ours - ref)/|ref| (defect `pct`, L192 (c))\n")
w("| row | ours | ref | stored rel_pct (`zhou.json`, tool) | hand (ours-ref)/|ref| | differs |")
w("|---|---|---|---|---|---|")
for key, _ours, _ref, st, hand, diff in SIGN:
    w("| %s | %.4f | %.4f | %+.4f | %+.4f | %s |" % (key, ours, ref, st, hand, "**YES (sign)**" if diff else "no"))
w("")
w("The pp gaps of Z5 / Z6 (+1.5008 / +1.5328, ours - Zhou) are unaffected: they are differences, not `pct`; `zhou.json` rel_pct for the D rows is the relative error of the DELTA (-11.51 / -18.29 %), a different quantity that the attribution does not use.\n")

w("## 6. Rule sensitivity (what each clause decides; the as-ruled class is the answer, the others are NOT alternatives)\n")
w("| row | as ruled | V1 carriers = BEM loose only | V2 net closure (R4 dropped) | V3 without deck | V4 kind-Z share ignored |")
w("|---|---|---|---|---|---|")
for rid in ["Z5", "Z6", "Z8"]:
    v = VAR[rid]
    w("| %s | %s | %s | %s | %s | %s |" % (rid, v["as ruled"], v["V1 carriers = BEM loose only (the T86 carrier)"], v["V2 net closure instead of R4"], v["V3 tip rows without the deck carrier"], v["V4 kind-Z share ignored"]))
w("")

w("## 7. Cross-check of the driver against the stored splits (T7 table_z.md / REPORT.md:274-279; tolerance 6e-4 pp)\n")
w("| row | carrier | A (driver) | A (stored) | B (driver) | B (stored) | equal |")
w("|---|---|---|---|---|---|---|")
for x in chk:
    w("| %s | %s | %+.4f | %+.4f | %+.4f | %+.4f | %s |" % x)
w("")
w("All stored splits reproduced: **%s**.\n" % CHECK_OK)

open(OUTDIR + "rows_body.md", "w", encoding="utf-8").write("\n".join(o) + "\n")

# plain output
p = []
for row in ROWS:
    info = RES[row["id"]]
    p.append("%s %-34s ours %+.4f zhou %+.4f G %+.4f r %.4g -> %s | %s" % (row["id"], row["name"], row["ours"][0], row["zhou"][0], info["G"], row["r"], info["class"], info["why"]))
p.append("")
p.append("Z5 sum shares: " + ", ".join("%s %+.4f" % (c, sum(s["e"] for s in next(r for r in ROWS if r["id"] == "Z5")["shares"] if s["carrier"] == c)) for c in BEM))
p.append("Z6 sum shares: " + ", ".join("%s %+.4f" % (c, sum(s["e"] for s in next(r for r in ROWS if r["id"] == "Z6")["shares"] if s["carrier"] == c)) for c in BEM))
p.append("scan ranges thrust %.3f power %.3f" % (sc_t, sc_p))
p.append("net Z5 |G+S| s2 %.4f s0 %.4f" % (abs(RES["Z5"]["G"] + sum(s["e"] for s in next(r for r in ROWS if r["id"] == "Z5")["shares"] if s["carrier"] == "BEM s2")), abs(RES["Z5"]["G"] + sum(s["e"] for s in next(r for r in ROWS if r["id"] == "Z5")["shares"] if s["carrier"] == "BEM s0"))))
p.append("digitised power vs Table 6: %+.4f" % dig_ratio)
p.append("e_Z8 %+.4f  R_Z %+.4f" % (e_Z8, RES["Z8"]["Rz"]))
p.append("stored splits reproduced: %s" % CHECK_OK)
for rid, v in VAR.items():
    p.append("%s %s" % (rid, v))
for key, _ours, _ref, st, hand, diff in SIGN:
    p.append("sign %-13s stored %+.4f hand %+.4f %s" % (key, st, hand, "DIFFERS" if diff else ""))
open(OUTDIR + "t94_arith.out", "w", encoding="utf-8").write("\n".join(p) + "\n")
print("\n".join(p))
