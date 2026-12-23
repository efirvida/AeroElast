"""L5 two-way T113 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t113/README.md``, sha256 in ``preset_sha256.txt``): the READ stage -- the gates of README section 4, the A_K tables of section 5 and
the proof of section 6.  The builders and drivers (frozen at the job submissions) are in ``tools/l5tw_t113.py``; the arithmetic of A_K is T112's (``tools/l5tw_t112.py``), called with this unit's station list.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t113_read.py read --out logs/l5_twoway/t113          # gates, tables -> result.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t112 as T112  # noqa: E402
import l5tw_t113 as B  # noqa: E402

ETAS = B.ETAS
TOL_N40 = 0.003  # README section 4: the production prism within 3 m m of the N40 value of its own spanwise size at eta 0.25
SPAN_REALIZED = 1.20  # README section 3: an E3 / E4 edge is realized iff the finer prism has >= 1.20 x the rings
PROOF_TOL_C, PROOF_TOL_GJ = 0.002, 0.01  # README section 6
STORE_RESID, STORE_WORK = 1.0e-8, 1.0e-9  # README section 4, G-store
MESH_TOL = T112.MESH_TOL


# ---------------------------------------------------------------------------------------------------------------- the edges and G-sc
def _c(p: dict, fam: str):
    return None if fam not in p else float(p[fam]["c_sc"])


def station_edges(p: dict, eta: float) -> dict:
    """E1 .. E4 of README section 3 at one station.  ``p``: family -> ``{c_sc, rings}``.  Chordwise edges (E1, E2) carry ``comparable`` (equal spacing by the 5 % rule), spanwise edges (E3, E4) carry
    ``realized`` (ring ratio >= 1.20) and ``ratio``; a missing prism gives ``delta`` None."""
    partner = "F30m" if abs(eta - 0.38) < 1e-9 else "F30w"

    def edge(fine: str, coarse: str, kind: str) -> dict:
        if fine not in p or coarse not in p:
            return {"delta": None, "pair": [fine, coarse], "missing": [f for f in (fine, coarse) if f not in p], "partner": fine}
        ra, rb = int(p[fine]["rings"]), int(p[coarse]["rings"])
        out = {"delta": _c(p, fine) - _c(p, coarse), "pair": [fine, coarse], "partner": fine}
        if kind == "chord":
            out["rings"] = [ra, rb]
            out["comparable"] = B.ring_comparable(ra, rb)
        else:  # rings listed coarse, fine
            out["rings"] = [rb, ra]
            out["ratio"] = ra / rb
            out["realized"] = bool(ra >= SPAN_REALIZED * rb)
        return out

    return {"E1": edge(partner, "F20", "chord"), "E2": edge("F30", "F20f", "chord"), "E3": edge("F20f", "F20", "span"), "E4": edge("F30", "F30w", "span"), "tol": T112.csc_tolerance(eta)}


def richardson(ns, cs) -> dict:
    """Information: the three-level chain ``cs`` at the chord divisions ``ns``: d1, d2, their ratio, the order ``p`` of ``e(N) ~ N^-p`` and the limit; ``p`` and ``c_inf`` are None unless d1, d2 have the same sign and
    the ratio lies in the range a positive order can give."""
    n1, n2, n3 = ns
    c1, c2, c3 = cs
    d1, d2 = c2 - c1, c3 - c2
    out = {"ns": list(ns), "cs": list(cs), "d1": d1, "d2": d2, "ratio": d2 / d1 if d1 != 0.0 else None, "p": None, "c_inf": None}
    if d1 == 0.0 or d1 * d2 <= 0.0 or abs(d2) >= abs(d1):
        return out
    from scipy.optimize import brentq

    g = lambda p, r: (n3**-p - n2**-p) / (n2**-p - n1**-p) - r  # noqa: E731
    r = d2 / d1
    lo, hi = 1.0e-6, 30.0
    if g(lo, r) * g(hi, r) > 0.0:
        return out
    p = brentq(g, lo, hi, args=(r,))
    amp = d1 / (n2**-p - n1**-p)
    out["p"], out["c_inf"] = float(p), float(c3 - amp * n3**-p)
    return out


def gate_n40(n: int, p25: dict, tol: float = TOL_N40) -> dict:
    """G-N40 at eta 0.25: mesh N20 needs |c(F40w) - c(F20)| <= tol, mesh N30 |c(F40x) - c(F30)| <= tol (the N40 prism of the same spanwise size; equal spacing by the 5 % rule)."""
    fine, prod = ("F40w", "F20") if n == 20 else ("F40x", "F30")
    if fine not in p25 or prod not in p25:
        return {"pass": False, "delta": None, "reason": f"{fine if fine not in p25 else prod} missing"}
    d = _c(p25, fine) - _c(p25, prod)
    comparable = B.ring_comparable(int(p25[fine]["rings"]), int(p25[prod]["rings"]))
    return {"pass": bool(np.isfinite(d) and abs(d) <= tol + 1e-12 and comparable), "delta": d, "tol": tol, "comparable": comparable, "pair": [fine, prod]}


def gate_gsc_mesh(n: int, eta: float, p: dict, scan_rings: dict | None = None) -> dict:
    """G-sc of README section 4 for the production mesh ``n`` (20 or 30) at one station (G-cfg and, at eta 0.25, G-N40 included)."""
    tol = T112.csc_tolerance(eta)
    e = station_edges(p, eta)
    chord, span = ("E1", "E3") if n == 20 else ("E2", "E4")
    failed, not_shown = [], []
    ok_val = lambda d: d is not None and bool(np.isfinite(d)) and abs(d) <= tol + 1e-12  # noqa: E731
    ch = e[chord]
    if ch["delta"] is None or not ch.get("comparable", False) or not ok_val(ch["delta"]):
        failed.append(chord)
    sp = e[span]
    if sp["delta"] is None:
        failed.append(span)
    elif sp["realized"]:
        if not ok_val(sp["delta"]):
            failed.append(span)
    else:
        not_shown.append(span)
    if scan_rings is not None:
        used = [e[chord]["pair"][0], e[chord]["pair"][1], e[span]["pair"][0], e[span]["pair"][1]]
        bad = [f for f in dict.fromkeys(used) if f in p and (f, round(eta, 2)) in scan_rings and not B.ring_comparable(int(p[f]["rings"]), int(scan_rings[(f, round(eta, 2))]))]
        if bad:
            failed.append("G-cfg")
    out = {"n": n, "eta": eta, "tol": tol, "edges": e, "failed": failed, "not_shown": not_shown}
    if abs(eta - 0.25) < 1e-9:
        g40 = gate_n40(n, p)
        out["G-N40"] = g40
        if not g40["pass"]:
            failed.append("G-N40")
    out["pass"] = not failed
    return out


def gsc_radius(frac: float, per_station: dict) -> dict:
    """The radius passes iff every station its integral uses (T112 ``stations_for`` on this unit's list) is present and passes."""
    st = T112.stations_for(T112.eta_of_frac(frac), etas=ETAS)
    failed = [e for e in st if e not in per_station or not per_station[e]["pass"]]
    return {"pass": not failed, "stations": st, "failed_stations": failed}


# ---------------------------------------------------------------------------------------------------------------- the other gates
def proof_gate(plain: dict, forced: dict) -> dict:
    """G-proof of README section 6 at one station: the prism built with the legacy band floor forced against the plain one."""
    dc, dh = forced["c_sc"] - plain["c_sc"], forced["h_sc"] - plain["h_sc"]
    dg = forced["GJ"] / plain["GJ"] - 1.0
    same_rings = int(forced["rings"]) == int(plain["rings"])
    ok = bool(abs(dc) <= PROOF_TOL_C + 1e-12 and abs(dh) <= PROOF_TOL_C + 1e-12 and abs(dg) <= PROOF_TOL_GJ + 1e-12 and same_rings)
    return {"pass": ok, "dc_sc": dc, "dh_sc": dh, "dGJ_rel": dg, "rings": [int(plain["rings"]), int(forced["rings"])], "identical_1e-9": bool(abs(dc) < 1e-9 and abs(dh) < 1e-9 and abs(dg) < 1e-9)}


def store_gate(js: dict, arrays) -> dict:
    """G-store: the residual of the stored solution and the work of the stored arrays against the json's ``work_J``."""
    resid = js["config"].get("residual_rel")
    work = 0.5 * float(np.sum(np.asarray(arrays["F"], float) * np.asarray(arrays["u"], float)[:, :3]))
    wj = float(js["work_J"])
    work_rel = abs(work - wj) / abs(wj) if wj != 0.0 else float("inf")
    ok = bool(resid is not None and resid <= STORE_RESID and work_rel <= STORE_WORK)
    return {"pass": ok, "residual_rel": resid, "work_arrays_J": work, "work_json_J": wj, "work_rel_diff": work_rel}


def status_label(gates: dict) -> str:
    """``RESULT`` if every gate on the path passed, else ``WITHHELD (<first failed gate in path order>)``."""
    for name, ok in gates.items():
        if not ok:
            return f"WITHHELD ({name})"
    return "RESULT"


def rings_of_scan(directory: Path) -> dict:
    """``(family, eta) -> ring count`` of the mesh-only scans (J0 ``mesh/``, J0b ``mesh_b/`` for F30m at 0.38)."""
    out = {}
    for f in sorted((directory / "mesh").glob("*.json")):
        d = json.loads(f.read_text())
        if d.get("build_ok"):
            out[(d["family"], round(d["eta"], 2))] = int(d["n_rings"])
    f = directory / "mesh_b/F30_a1.2_e038.json"
    if f.exists() and json.loads(f.read_text()).get("build_ok"):
        out[("F30m", 0.38)] = int(json.loads(f.read_text())["n_rings"])
    return out


def load_prism_set(directory: Path) -> dict:
    """``eta -> family -> {c_sc, h_sc, GJ, rings, G_T, ...}`` of the J1 prisms (``prism/<family>_e<NNN>.json``; ``F20force`` is the proof family); a missing or unreadable file is simply absent."""
    out: dict = {}
    for f in sorted((directory / "prism").glob("*.json")):
        stem, tag = f.stem.rsplit("_e", 1)
        try:
            d = json.loads(f.read_text())
            r = d["result"]
            out.setdefault(int(tag) / 100.0, {})[stem] = {"c_sc": r["c_sc"], "h_sc": r["h_sc"], "GJ": r["GJ_torque"], "rings": d["gates"]["G-rings"]["n_rings"], "G_T": d["t113"]["G_T"], "file": f.name,
                                                          "arrays_sha256": d["config"].get("arrays_sha256"), "n_nodes": d["gates"]["G-mesh"]["n_nodes"]}
        except (KeyError, ValueError):
            continue
    return out


SHELLS = {"N20_run": (20, "run"), "N20_t14": (20, "t14"), "N30_t14": (30, "t14")}  # variant -> (mesh N, T98 mesh kind); the G-mesh pair is N20_t14 / N30_t14 (T112 A17)
OPS = ("K", "Keff")
FAMILY_OF = {20: "F20", 30: "F30"}
BOX = REPO / "logs/l5_twoway/t98/shell_A.json"
T36_FIELDS = {n: REPO / f"logs/l5_twoway/t36/var_n{n}k.npz" for n in (20, 30)}
G_K_EFF = {0.6: 0.2831, 0.8: 0.3710, 0.95: 0.3086}  # [R101:21], the stored K_eff gap (listed beside, classing nothing)


def _blade(X, F):
    import l5tw_t5d_core as C5

    return C5.to_blade_frame_points(np.asarray(X, float), T112.CONE, (0.0, 0.0, -T112.HUB)), C5.to_blade_frame_vectors(np.asarray(F, float), T112.CONE)


def _read_axis_term(slopes, ref_r, box_deg, axis, frac, arclength: bool = False):
    """``(d tau(z_r) - d tau(z_0), {at_eta0.25, at_radius})`` in deg: tau of ``T112.torsion_from_read_rad`` at the two ends of the integral (T112 A20).  ``arclength=False`` (this stage's default) is the committed T113
    form; ``True`` carries the 1 / N of the slope correction (T115)."""
    z0, zr = T112.z_of_eta(T112.ETA0), T112.z_of_frac(frac)
    d = []
    for zq in (z0, zr):
        s_ = axis.slope_xy(zq / T112.L_BLADE)
        ux, uy = slopes(zq)
        rd = math.radians(T112.theta_at_z(ref_r, box_deg, zq))
        d.append(math.degrees(T112.torsion_from_read_rad(rd, s_[0], s_[1], ux, uy, arclength=arclength) - rd))
    return d[1] - d[0], {"at_eta0.25": d[0], "at_radius": d[1]}


def cmd_read(a) -> int:  # noqa: PLR0915
    """Gates, A_K tables and the proof (README sections 4 - 6): every gate evaluated and reported, a failed one withholds the numbers on its path."""
    preset = B.check_preset()
    d = a.out
    arclength = getattr(a, "read_axis", "legacy") == "arclength"  # the committed form unless asked (T115)
    axis = T112.yaml_axis()
    scan = rings_of_scan(d)
    pr = load_prism_set(d)
    res: dict = {"preset_sha256": preset, "tool_sha256": {"l5tw_t113_read": B.sha256_of(Path(__file__)), "l5tw_t113": B.sha256_of(TOOLS / "l5tw_t113.py"), "l5tw_t112": B.sha256_of(TOOLS / "l5tw_t112.py")}, "gates": {}, "A": {}, "info": {}, "read_axis": "arclength" if arclength else "legacy"}
    fam_c = {f: {e: pr[e][f]["c_sc"] for e in pr if f in pr[e]} for f in sorted({f for e in pr for f in pr[e]})}
    res["info"]["c_sc_by_family"] = {f: {str(e): v for e, v in sorted(m.items())} for f, m in fam_c.items()}
    res["info"]["GJ_by_family"] = {f: {str(e): pr[e][f]["GJ"] for e in sorted(pr) if f in pr[e]} for f in fam_c}
    res["info"]["h_sc_by_family"] = {f: {str(e): pr[e][f]["h_sc"] for e in sorted(pr) if f in pr[e]} for f in fam_c}
    res["info"]["rings_by_family"] = {f: {str(e): pr[e][f]["rings"] for e in sorted(pr) if f in pr[e]} for f in fam_c}
    # G-T
    gt = {(e, f): v["G_T"]["pass"] for e in pr for f, v in pr[e].items()}
    res["gates"]["G-T"] = {"pass": bool(gt) and all(gt.values()), "n_prisms": len(gt), "failed": [f"{f}@{e}" for (e, f), ok in gt.items() if not ok]}
    res["gates"]["G-box-F"] = T112.g_box_force()
    # G-sc per mesh and station (+ G-cfg, G-N40)
    per = {n: {e: gate_gsc_mesh(n, e, pr.get(e, {}), scan) for e in ETAS} for n in (20, 30)}
    res["gates"]["G-sc"] = {str(n): {str(e): g for e, g in per[n].items()} for n in per}
    res["gates"]["G-sc_radius"] = {str(n): {str(f): gsc_radius(f, per[n]) for f in T112.RADII_READ} for n in per}
    # information: the twist error the measured edges imply (stored N20 loads, N20 / N30 GJ of the prisms), the N40 chains, the local-feature check at 0.40
    Xb20, Fb20 = T112._stored_loads_blade(20)
    o = np.argsort(Xb20[:, 2])
    zz = np.arange(T112.z_of_eta(T112.ETA0), T112.z_of_frac(max(T112.RADII_READ)) + 0.05, 0.1)
    vv = np.concatenate([np.cumsum(Fb20[o, 1][::-1])[::-1], [0.0]])[np.searchsorted(Xb20[o, 2], zz, side="right")]
    info_err: dict = {}
    for n, key in ((20, "E1"), (30, "E2")):
        fam = FAMILY_OF[n]
        etas_n = sorted(e for e in pr if fam in pr[e])
        if len(etas_n) < 2:
            continue
        gj_z = np.exp(np.interp(zz / T112.L_BLADE, etas_n, [math.log(pr[e][fam]["GJ"]) for e in etas_n]))
        dl = {e: station_edges(pr[e], e)[key]["delta"] for e in etas_n}
        dl = {e: v for e, v in dl.items() if v is not None and np.isfinite(v)}
        for f in T112.RADII_READ:
            st = [e for e in T112.stations_for(T112.eta_of_frac(f), etas=ETAS) if e in dl]
            info_err[f"N{n}_{key}_{f}"] = T112.csc_profile_error_deg(zz, vv, gj_z, {e: dl[e] for e in st}, T112.z_of_eta(T112.ETA0), T112.z_of_frac(f)) if len(st) > 1 else None
    res["info"]["twist_error_of_edges_deg"] = info_err
    res["info"]["prism_records"] = {str(e): {f: {k: v for k, v in rec.items() if k in ("rings", "n_nodes", "c_sc", "h_sc", "GJ", "G_T", "arrays_sha256")} for f, rec in pr[e].items()} for e in sorted(pr)}
    p25 = pr.get(0.25, {})
    res["info"]["richardson_0.25"] = {"c/20 chain F20 F30w F40w": richardson((20, 30, 40), [p25[f]["c_sc"] for f in ("F20", "F30w", "F40w")]) if all(f in p25 for f in ("F20", "F30w", "F40w")) else None,
                                      "c/30 chain F20f F30 F40x": richardson((20, 30, 40), [p25[f]["c_sc"] for f in ("F20f", "F30", "F40x")]) if all(f in p25 for f in ("F20f", "F30", "F40x")) else None}
    res["info"]["local_feature_0.40"] = {f: (abs(fam_c[f][0.40] - 0.5 * (fam_c[f][0.38] + fam_c[f][0.42])) if all(e in fam_c.get(f, {}) for e in (0.38, 0.40, 0.42)) else None) for f in ("F20", "F30")}
    import l5tw_t102_arith as A102

    tb = A102.table_0r(T112.BLADE_0R)
    res["info"]["table_0R_c_sc_GJ"] = {str(e): {"c_sc": float(np.interp(e, tb["eta"], tb["c_sc"])), "GJ": float(np.interp(e, tb["eta"], tb["gj"]))} for e in ETAS}
    # G-proof (README section 6)
    res["gates"]["G-proof"] = {"per_station": {}, "pass": False}
    for e in (0.76, 0.80):
        plain, forced = pr.get(e, {}).get("F20"), pr.get(e, {}).get("F20force")
        res["gates"]["G-proof"]["per_station"][str(e)] = proof_gate(plain, forced) if plain and forced else {"pass": False, "reason": "prism missing"}
        if plain and forced:
            res["gates"]["G-proof"]["per_station"][str(e)]["arrays_sha256_equal"] = bool(plain.get("arrays_sha256") == forced.get("arrays_sha256"))
    res["gates"]["G-proof"]["pass"] = all(v["pass"] for v in res["gates"]["G-proof"]["per_station"].values())
    # shells
    stored = {}
    for v, (n, kind) in SHELLS.items():
        for op in OPS:
            jf, nf = d / f"shell_N{n}_{op}_{kind}.json", d / "fields" / f"N{n}_{op}_{kind}.npz"
            if jf.exists() and nf.exists():
                stored[(v, op)] = (json.loads(jf.read_text()), dict(np.load(nf)))
    res["gates"]["G-store"] = {f"{v}_{op}": store_gate(js, ar) for (v, op), (js, ar) in stored.items()}
    if ("N20_run", "Keff") in stored and BOX.exists():
        new = np.array(stored[("N20_run", "Keff")][0]["box_strip_deg"], float)
        old = np.array(json.loads(BOX.read_text())["cases"]["t64_total"]["box_strip_deg"], float)
        same_nan = bool(np.array_equal(np.isnan(new), np.isnan(old)))
        dd = float(np.nanmax(np.abs(new - old))) if same_nan else float("nan")
        res["gates"]["G-ctl"] = {"max_abs_diff_deg": dd, "n_strips": int(len(old)), "nan_pattern_equal": same_nan, "pass": bool(same_nan and dd <= 1e-9)}
    else:
        res["gates"]["G-ctl"] = {"pass": False, "reason": "N20 run K_eff or the stored T98 file missing"}
    slopes_t36 = {n: T112.edge_slopes(T36_FIELDS[n]) for n in (20, 30)}
    for (v, op), (js, ar) in stored.items():
        n = SHELLS[v][0]
        fam = FAMILY_OF[n]
        prisms_n = {e: {"c_sc": pr[e][fam]["c_sc"], "h_sc": pr[e][fam]["h_sc"], "GJ": pr[e][fam]["GJ"]} for e in pr if fam in pr[e]}
        Xb, Fb = _blade(ar["X"], ar["F"])
        sup = ar["sup"]
        slopes_own = T112.edge_slopes_from_arrays(ar["X"][sup], ar["u"][sup, :3])
        rows = {}
        for f in T112.RADII_READ:
            st = T112.stations_for(T112.eta_of_frac(f), etas=ETAS)
            if not all(e in prisms_n for e in st):
                rows[str(f)] = {"A_K": float("nan"), "reason": "prisms missing"}
                continue
            r = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, prisms_n, axis, etas=ETAS)
            term, parts = _read_axis_term(slopes_own, js["ref_r"], js["box_strip_deg"], axis, f, arclength)
            term36, parts36 = _read_axis_term(slopes_t36[n], js["ref_r"], js["box_strip_deg"], axis, f, arclength)
            r.update({"A_K_tau": r["A_K"] + term, "read_axis_term_deg": term, "read_axis_parts_deg": parts, "read_axis_term_T36_deg": term36, "read_axis_parts_T36_deg": parts36})
            t112_list = [e for e in T112.ETAS if e in prisms_n]
            if all(e in prisms_n for e in T112.stations_for(T112.eta_of_frac(f), etas=T112.ETAS)):
                r["info_A_K_T112_station_list"] = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, prisms_n, axis, etas=t112_list)["A_K"]
            if op == "Keff":  # information: the aero-only T_ext of the K_eff read
                Xa, Fa = T112._stored_loads_blade(n)
                r["info_A_K_aero_only_T_ext"] = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xa, Fa, prisms_n, axis, etas=ETAS)["A_K"]
            rows[str(f)] = r
        res["A"][f"{v}_{op}"] = rows
    gsc_ok = {n: {str(f): res["gates"]["G-sc_radius"][str(n)][str(f)]["pass"] for f in T112.RADII_READ} for n in (20, 30)}
    for op in OPS:
        for f in T112.RADII_READ:
            k = str(f)
            pair = [res["A"].get(f"{v}_{op}", {}).get(k) for v in ("N20_t14", "N30_t14")]
            ok_pair = all(isinstance(x, dict) and np.isfinite(x.get("A_K", float("nan"))) for x in pair)
            gm = T112.mesh_gate(pair[0]["A_K"], pair[1]["A_K"]) if ok_pair else {"pass": False, "reason": "pair missing"}
            res["gates"].setdefault("G-mesh", {}).setdefault(op, {})[k] = gm
            for v, (n, _kind) in SHELLS.items():
                r = res["A"].get(f"{v}_{op}", {}).get(k)
                if not isinstance(r, dict) or "A_K_tau" not in r:
                    continue
                gates = {"G-ctl": res["gates"]["G-ctl"]["pass"], "G-T": res["gates"]["G-T"]["pass"], "G-box-F": res["gates"]["G-box-F"]["pass"], "G-store": res["gates"]["G-store"][f"{v}_{op}"]["pass"],
                         "G-sc": gsc_ok[n][k], "G-mesh": bool(gm["pass"] and gsc_ok[20][k] and gsc_ok[30][k])}
                if f >= 0.9:
                    gates["G-proof"] = res["gates"]["G-proof"]["pass"]
                r["gates"], r["status"], r["failed_gates"] = gates, status_label(gates), [g for g, ok in gates.items() if not ok]
                chain = res["info"]["richardson_0.25"]["c/20 chain F20 F30w F40w" if n == 20 else "c/30 chain F20f F30 F40x"]
                if chain and chain["c_inf"] is not None:  # POST HOC, labelled: c_sc(eta 0.25) of the production prism replaced by the Richardson limit of its chain; no status depends on it
                    pm = {e: {"c_sc": pr[e][FAMILY_OF[n]]["c_sc"], "h_sc": pr[e][FAMILY_OF[n]]["h_sc"], "GJ": pr[e][FAMILY_OF[n]]["GJ"]} for e in pr if FAMILY_OF[n] in pr[e]}
                    pm[0.25] = {**pm[0.25], "c_sc": chain["c_inf"]}
                    ar_, js_ = stored[(v, op)][1], stored[(v, op)][0]
                    Xb_, Fb_ = _blade(ar_["X"], ar_["F"])
                    r["posthoc_A_K_csc_0.25_at_richardson_limit"] = T112.a_k_at_radius(f, js_["ref_r"], js_["box_strip_deg"], Xb_, Fb_, pm, axis, etas=ETAS)["A_K"]
                if op == "K" and f in T112.G_K:
                    r["closure_ratio_vs_G_K"] = T112.closure_ratio(r["A_K"], T112.G_K[f])
                    if f == 0.6:
                        r["size_band"], r["P-2"] = T112.size_band(r["A_K"]), T112.replication(r["A_K"])
                    row = {0.6: "W1", 0.8: "W2", 0.95: "W3"}[f]
                    ap = r["A_K"] + abs(T112.DIST[f])
                    lo, hi = T112.L0_RANGE_06 if f == 0.6 else (0.0, 0.0)
                    r["W_row_edges"] = {row: {"A_P_L0_low": ap + lo, "A_P_L0_high": ap + hi, "class_low": T112.wrow_class(row, ap + lo), "class_high": T112.wrow_class(row, ap + hi)}}
    (d / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    short = {k: {r: (round(x["A_K"], 4), round(x["A_K_tau"], 4), x["status"]) for r, x in v.items() if isinstance(x, dict) and "status" in x} for k, v in res["A"].items()}
    print(json.dumps({"gates": {g: (v.get("pass") if isinstance(v, dict) and "pass" in v else "see json") for g, v in res["gates"].items()}, "A": short}, default=str))
    return 0


def _mm(x):
    return "n/a" if x is None or not np.isfinite(x) else f"{1000.0 * x:+.2f}"


def render_tables(res: dict) -> str:
    """Markdown tables of ``result.json`` (RESULT.md quotes them)."""
    out = []
    c, rg = res["info"]["c_sc_by_family"], res["info"]["rings_by_family"]
    fams = [f for f in ("F20", "F20f", "F30w", "F30", "F30m", "F40w", "F40x") if f in c]
    out.append("### c_sc of the prisms, mm (rings in brackets)\n\n| eta | " + " | ".join(fams) + " |\n|" + "---|" * (len(fams) + 1))
    for e in ETAS:
        out.append(f"| {e:.2f} | " + " | ".join((f"{1000 * c[f][str(e)]:+.2f} ({rg[f][str(e)]})" if str(e) in c[f] else "") for f in fams) + " |")
    out.append("\n### G-sc per mesh and station (README section 4): edges in mm, tolerance in mm\n\n| eta | tol | N20: E1 | E3 | N20 | N30: E2 | E4 | N30 |\n|---|---|---|---|---|---|---|---|")
    g = res["gates"]["G-sc"]
    for e in ETAS:
        a, b = g["20"][str(e)], g["30"][str(e)]
        cell = lambda x, k: (_mm(x["edges"][k]["delta"]) + ("" if x["edges"][k].get("comparable", x["edges"][k].get("realized", True)) else " (not " + ("equal spacing" if k in ("E1", "E2") else "realized") + ")"))  # noqa: E731
        n40a = f" + N40 {_mm(a['G-N40']['delta'])}" if "G-N40" in a else ""
        n40b = f" + N40 {_mm(b['G-N40']['delta'])}" if "G-N40" in b else ""
        out.append(f"| {e:.2f} | {1000 * a['tol']:.0f} | {cell(a, 'E1')} | {cell(a, 'E3')} | {'PASS' if a['pass'] else 'FAIL ' + ','.join(a['failed'])}{n40a} | {cell(b, 'E2')} | {cell(b, 'E4')} | {'PASS' if b['pass'] else 'FAIL ' + ','.join(b['failed'])}{n40b} |")
    out.append("\n### Radius status of G-sc\n\n| mesh | " + " | ".join(f"{f} R" for f in T112.RADII_READ) + " |\n|---|" + "---|" * len(T112.RADII_READ))
    for n in ("20", "30"):
        out.append(f"| N{n} | " + " | ".join(("PASS" if res["gates"]["G-sc_radius"][n][str(f)]["pass"] else f"FAIL at {res['gates']['G-sc_radius'][n][str(f)]['failed_stations']}") for f in T112.RADII_READ) + " |")
    gm = res["gates"].get("G-mesh", {})
    out.append("\n### G-mesh (raw |A(N20 t14) - A(N30 t14)|, deg, tolerance 0.05): the path rule also needs G-sc of both meshes\n\n| operator | " + " | ".join(f"{f} R" for f in T112.RADII_READ) + " |\n|---|" + "---|" * len(T112.RADII_READ))
    for op in OPS:
        out.append(f"| {op} | " + " | ".join((f"{gm[op][str(f)]['dA']:.4f} {'PASS' if gm[op][str(f)]['pass'] else 'FAIL'}" if "dA" in gm.get(op, {}).get(str(f), {}) else "n/a") for f in T112.RADII_READ) + " |")
    out.append("\n### G-store (README section 4: residual <= 1e-8 and work to 1e-9)\n\n| run | residual | work arrays / json relative difference | verdict |\n|---|---|---|---|")
    for k, v in res["gates"]["G-store"].items():
        out.append(f"| {k} | {v['residual_rel']:.3e} | {v['work_rel_diff']:.1e} | {'PASS' if v['pass'] else 'FAIL'} |")
    out.append("\n### What the builder delivers at eta 0.80 (plain), 0.90, 0.95 (mm for c_sc / h_sc; GJ in N m^2); the 0R table beside (information)\n\n| eta | family | rings | nodes | c_sc | h_sc | GJ | G-T |\n|---|---|---|---|---|---|---|---|")
    for e in (0.80, 0.90, 0.95):
        for f in ("F20", "F20f", "F30w", "F30"):
            q = res["info"].get("prism_records", {}).get(str(e), {}).get(f)
            if q:
                out.append(f"| {e:.2f} | {f} | {q['rings']} | {q['n_nodes']} | {1000 * q['c_sc']:+.2f} | {1000 * q['h_sc']:+.2f} | {q['GJ']:.4e} | {q['G_T']['pass']} |")
        t = res["info"]["table_0R_c_sc_GJ"][str(e)]
        out.append(f"| {e:.2f} | 0R table | | | {1000 * t['c_sc']:+.2f} | | {t['GJ']:.4e} | |")
    out.append("\n### A_K and A_K,tau, deg (+ = less nose-down); status as pre-set\n\n| operator | variant | R | A_K (production read) | A_K,tau | read-axis term own / T36 | status | all failed gates |\n|---|---|---|---|---|---|---|---|")
    for op in OPS:
        for v in SHELLS:
            for f in T112.RADII_READ:
                r = res["A"].get(f"{v}_{op}", {}).get(str(f))
                if not r or "A_K_tau" not in r:
                    out.append(f"| {op} | {v} | {f} | n/a | | | {r.get('reason') if r else 'missing'} | |")
                    continue
                out.append(f"| {op} | {v} | {f} | {r['A_K']:+.4f} | {r['A_K_tau']:+.4f} | {r['read_axis_term_deg']:+.4f} / {r['read_axis_term_T36_deg']:+.4f} | {r['status']} | {', '.join(r['failed_gates'])} |")
    out.append("\n### Components and sensitivities (deg; information, not results)\n\n| operator | variant | R | theta_box increment | prismatic integral | T_ext(0.25) kN m | h_sc = 0 | T112 station list | aero-only T_ext | POST HOC c_sc(0.25) at the Richardson limit |\n|---|---|---|---|---|---|---|---|---|---|")
    for op in OPS:
        for v in SHELLS:
            for f in T112.RADII_READ:
                r = res["A"].get(f"{v}_{op}", {}).get(str(f))
                if not r or "A_K_tau" not in r:
                    continue
                inc = r["theta_r"] - r["theta_0"]
                fmt = lambda k: f"{r[k]:+.4f}" if k in r and r[k] is not None else ""  # noqa: E731
                out.append(f"| {op} | {v} | {f} | {inc:+.4f} | {r['integral_deg']:+.4f} | {r['T_ext_z0_Nm'] / 1e3:+.1f} | {fmt('A_K_h_sc_zero')} | {fmt('info_A_K_T112_station_list')} | {fmt('info_A_K_aero_only_T_ext')} | {fmt('posthoc_A_K_csc_0.25_at_richardson_limit')} |")
    return "\n".join(out) + "\n"


def cmd_tables(a) -> int:
    res = json.loads((a.out / "result.json").read_text())
    txt = render_tables(res)
    (a.out / "tables.md").write_text(txt)
    print(txt[:300])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("read")
    s.add_argument("--out", type=Path, default=B.T113)
    s.add_argument("--read-axis", choices=("legacy", "arclength"), default="legacy", help="the read-axis term: legacy (the committed T113 form, default) or arclength (with the 1 / N of the slope correction, T115)")
    s.set_defaults(fn=cmd_read)
    s = sub.add_parser("tables")
    s.add_argument("--out", type=Path, default=B.T113)
    s.set_defaults(fn=cmd_tables)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())

