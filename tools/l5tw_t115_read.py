"""L5 two-way T115 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t115/README.md``, sha256 in ``preset_sha256.txt``): the READ stage -- the gates of the pre-set (G-sc-A, G-store-BE, G-mesh, G-mesh-fine,
G-conserve; T113's G-cfg, G-T, G-box-F, G-ctl, G-proof carried unchanged), A_K and A_K,tau per mesh, operator and radius with a status as pre-set.  The arithmetic of A_K is T112's, the prism sets, builders and the
frames of the read are T113's (``tools/l5tw_t113.py``, ``tools/l5tw_t113_read.py``); T113's gates and values are not amended and are not recomputed here (its ``result.json`` stays WITHHELD).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t115_read.py read --out logs/l5_twoway/t115          # gates, tables -> result.json
    scripts/aeroenv.sh python tools/l5tw_t115_read.py tables --out logs/l5_twoway/t115                                   # tables.md from result.json
"""

from __future__ import annotations

import argparse
import hashlib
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
import l5tw_t113_read as R113  # noqa: E402

T115 = REPO / "logs/l5_twoway/t115"
T113 = B.T113
ETAS = B.ETAS
GSC_A_TOL = 0.012  # deg: the figure the T113 pre-set derived (README section 4), kept
STORE_BE = 1.0e-12  # normwise backward error of the stored solution (infinity norm)
STORE_WORK = 1.0e-9
CONSERVE_FORCE, CONSERVE_MOMENT = 1.0e-9, 1.0e-4  # relative differences of the mapped load's resultants (README section 5)
MESH_TOL = T112.MESH_TOL
RADII = T112.RADII_READ
OPS = ("K", "Keff")
# variant -> (mesh N, T98 mesh kind, load field): the six T113 runs again and the common-load pair for 0.95 R
VARIANTS = {"N20_run": (20, "run"), "N20_t14": (20, "t14"), "N30_t14": (30, "t14"), "N30s": (30, "t14"), "N40s": (40, "t14")}
PAIR = ("N30s", "N40s")
FINE_FAMILY = {20: "F30w", 30: "F40x"}  # the finer level of each production mesh: N30 at the same spanwise size c / 20 (F30m at 0.38), N40 at the same spanwise size c / 30
PRODUCTION_FAMILY = {20: "F20", 30: "F30"}


# ---------------------------------------------------------------------------------------------------------------- G-sc-A: the A_K error implied by the finer level of each production prism
def finer_level_pair(n: int, p: dict) -> tuple[dict, dict]:
    """``(coarse, fine)``: eta -> prism record of the production mesh ``n`` (20 or 30) and of its finer level, from ``p`` = eta -> family -> record.  N20: F20 and F30w (F30m at eta 0.38, the equal-spacing partner of
    F20 there); N30: F30 and F40x.  A station with no finer prism is simply absent from ``fine`` (not evaluable)."""
    coarse, fine = {}, {}
    for e, fams in p.items():
        if PRODUCTION_FAMILY[n] in fams:
            coarse[e] = fams[PRODUCTION_FAMILY[n]]
        fam = "F30m" if (n == 20 and abs(e - 0.38) < 1e-9) else FINE_FAMILY[n]
        if fam in fams:
            fine[e] = fams[fam]
    return coarse, fine


def _prism(rec: dict) -> dict:
    return {"c_sc": rec["c_sc"], "h_sc": rec["h_sc"], "GJ": rec["GJ"]}


def a_k_error_from_finer_prisms(frac: float, ref_r, theta_deg, X, F, coarse: dict, fine: dict, axis, etas: list[float], tol: float = GSC_A_TOL, dz: float = 0.1) -> dict:
    """G-sc-A (README section 4): the A_K error [deg] implied by replacing the production prism (``coarse``) by its finer-level prism (``fine``) at the stations of the integral of radius ``frac``.  Per station and per
    parameter the effect of replacing that parameter alone: ``|A_K(coarse with p_k -> fine) - A_K(coarse)|``, which is ``|dA_K/dp_k| |eps_k|`` exactly for c_sc and h_sc (A_K is linear in them: the torque is linear in
    the shear-centre point, the integral in the torque) and to second order in ``eps`` for GJ (through ``ln GJ``, interpolated log-linearly in eta).  ``total_deg`` is their sum over stations and parameters (a bound on
    the change of A_K when everything is replaced); ``delta_A_deg`` is that change itself (signed).  Passes iff ``total_deg <= tol``.  A station without a finer prism, with a NaN, or whose two prisms are not an equal-spacing
    pair (the 5 % rule on their ring counts, ``records['rings']``) makes the radius NOT EVALUABLE and failing."""
    st = T112.stations_for(T112.eta_of_frac(frac), etas=etas)
    bad = []
    for e in st:
        c, f = coarse.get(e), fine.get(e)
        if c is None or f is None or not all(math.isfinite(r[k]) for r in (c, f) for k in ("c_sc", "h_sc", "GJ")) or not B.ring_comparable(int(c["rings"]), int(f["rings"])):
            bad.append(e)
    out: dict = {"frac": frac, "stations": st, "tol": tol, "not_evaluable": bad}
    if bad:
        return {**out, "pass": False, "total_deg": None, "delta_A_deg": None, "per_station": {}}
    base = {e: _prism(coarse[e]) for e in st}

    def a_k(prisms: dict) -> float:
        return T112.a_k_at_radius(frac, ref_r, theta_deg, X, F, prisms, axis, dz=dz, etas=etas)["A_K"]

    a0 = a_k(base)
    per: dict = {}
    for e in st:
        row = {}
        for key in ("c_sc", "h_sc", "GJ"):
            if fine[e][key] == coarse[e][key]:
                row[key] = 0.0
                continue
            q = {k: dict(v) for k, v in base.items()}
            q[e][key] = fine[e][key]
            row[key] = abs(a_k(q) - a0)
        per[str(e)] = row
    total = float(sum(v for r in per.values() for v in r.values()))
    delta = a_k({e: _prism(fine[e]) for e in st}) - a0
    return {**out, "pass": bool(total <= tol + 1e-12), "total_deg": total, "delta_A_deg": float(delta), "per_station": per, "A_K_coarse": a0}


# ---------------------------------------------------------------------------------------------------------------- G-store-BE, G-conserve, the mesh gates
def store_be_gate(js: dict, arrays, field_file: Path) -> dict:
    """G-store-BE (README section 4): the normwise backward error of the stored solution of the factored system, ``eta = ||r|| / (||K|| ||u|| + ||f||)`` in the infinity norm with ``||K||`` measured in the run
    (``T112.backward_error``), <= 1e-12; and the integrity of the stored field: ``0.5 F . u`` of the arrays equals the json's ``work_J`` to 1e-9 and the file's sha256 is the one the json recorded.  A json without the
    measured backward error (T113's) fails."""
    be = js["config"].get("backward_error")
    eta = None if be is None else float(be["eta"])
    work = 0.5 * float(np.sum(np.asarray(arrays["F"], float) * np.asarray(arrays["u"], float)[:, :3]))
    wj = float(js["work_J"])
    work_rel = abs(work - wj) / abs(wj) if wj != 0.0 else float("inf")
    sha_ok = bool(js["config"].get("fields_sha256") == hashlib.sha256(Path(field_file).read_bytes()).hexdigest())
    ok = bool(eta is not None and eta <= STORE_BE and work_rel <= STORE_WORK and sha_ok)
    return {"pass": ok, "eta": eta, "k_norm": None if be is None else be["k_norm"], "norm": None if be is None else be["norm"], "work_rel_diff": work_rel, "sha256_matches": sha_ok}


def conservation(Xa, Fa, Xb, Fb) -> dict:
    """G-conserve (README section 5): the force resultant and the moment resultant about the hub (the origin of the rotor frame, ``sum x cross F``) of the load ``(Xb, Fb)`` against ``(Xa, Fa)``, relative to ``a``;
    passes iff the force differs by <= 1e-9 and the moment by <= 1e-4 (3-vector norms)."""
    fa, fb = np.asarray(Fa, float).sum(axis=0), np.asarray(Fb, float).sum(axis=0)
    ma, mb = np.cross(np.asarray(Xa, float), np.asarray(Fa, float)).sum(axis=0), np.cross(np.asarray(Xb, float), np.asarray(Fb, float)).sum(axis=0)
    f_rel, m_rel = float(np.linalg.norm(fb - fa) / np.linalg.norm(fa)), float(np.linalg.norm(mb - ma) / np.linalg.norm(ma))
    return {"force_rel": f_rel, "moment_rel": m_rel, "force_a_N": fa.tolist(), "force_b_N": fb.tolist(), "moment_a_Nm": ma.tolist(), "moment_b_Nm": mb.tolist(),
            "pass": bool(f_rel <= CONSERVE_FORCE and m_rel <= CONSERVE_MOMENT)}


def mesh_pair_for(variant: str, frac: float) -> tuple[str, str]:
    """The pair whose A_K difference is the mesh gate of a number: the N30 number at 0.95 R is judged on the finer pair under the common load (N30s / N40s, README section 5); every other number on N20 `t14` /
    N30 `t14` (T113's pair, the one builder pair of T112 A17)."""
    return PAIR if (variant == "N30_t14" and frac >= 0.9) else ("N20_t14", "N30_t14")


status_label = R113.status_label


# ---------------------------------------------------------------------------------------------------------------- the mesh gates and the path rule (pure: tested on synthetic rows)
MESH_PAIR = ("N20_t14", "N30_t14")  # T113's pair (the one builder pair of T112 A17)


def mesh_gates(A: dict) -> dict:
    """``{"G-mesh": {op: {radius: gate}}, "G-mesh-fine": ...}`` from the A_K rows ``A`` (``{<run>_<op>: {<radius>: {A_K, ...}}}``): ``T112.mesh_gate`` of the pair ``MESH_PAIR`` and of ``PAIR`` at every radius, both
    operators; a missing or non-finite A_K of either run gives ``{"pass": False, "reason": "pair missing"}``."""
    out: dict = {}
    for op in OPS:
        for f in RADII:
            k = str(f)
            for gname, pair in (("G-mesh", MESH_PAIR), ("G-mesh-fine", PAIR)):
                rr = [A.get(f"{v}_{op}", {}).get(k) for v in pair]
                ok = all(isinstance(x, dict) and np.isfinite(x.get("A_K", float("nan"))) for x in rr)
                out.setdefault(gname, {}).setdefault(op, {})[k] = T112.mesh_gate(rr[0]["A_K"], rr[1]["A_K"]) if ok else {"pass": False, "reason": "pair missing"}
    return out


def row_gates(v: str, op: str, f: float, A: dict, gates: dict) -> dict:
    """The gates on the path of the number of run ``v``, operator ``op``, radius ``f`` (README sections 3 and 5), in path order, each a bool.  ``A``: the A_K rows with their ``G-sc-A``; ``gates``: the gate dictionary
    (G-ctl, G-T, G-box-F, G-cfg, G-proof, G-conserve, G-store-BE per run, G-mesh, G-mesh-fine).  The mesh gate of a number is its pair's dA <= 0.05 AND: for T113's pair, G-sc-A of BOTH meshes at this radius (same operator) and
    G-store-BE of both runs; for the N30 number at 0.95 R (the finer pair), G-conserve and G-store-BE of both pair runs."""
    k = str(f)
    be = {key: x["pass"] for key, x in gates["G-store-BE"].items()}
    fine_pair = mesh_pair_for("N30_t14" if v.startswith("N30") else v, f) == PAIR
    mesh_ok = bool(gates["G-mesh-fine" if fine_pair else "G-mesh"][op][k]["pass"])
    if fine_pair:
        mesh_ok = bool(mesh_ok and gates["G-conserve"]["pass"] and all(be.get(f"{p}_{op}", False) for p in PAIR))
    else:
        mesh_ok = bool(mesh_ok and all(A.get(f"{m}_{op}", {}).get(k, {}).get("G-sc-A", {}).get("pass", False) for m in MESH_PAIR) and all(be.get(f"{m}_{op}", False) for m in MESH_PAIR))
    out = {"G-ctl": gates["G-ctl"]["pass"], "G-T": gates["G-T"]["pass"], "G-box-F": gates["G-box-F"]["pass"], "G-cfg": gates["G-cfg"]["pass"], "G-store-BE": be[f"{v}_{op}"],
           "G-sc-A": A[f"{v}_{op}"][k]["G-sc-A"]["pass"], "G-mesh-fine" if fine_pair else "G-mesh": mesh_ok}
    if f >= 0.9:
        out["G-proof"] = gates["G-proof"]["pass"]
    return out


# ---------------------------------------------------------------------------------------------------------------- the read
def merged_prisms() -> dict:
    """T113's prism set (F20, F20f, F30w, F30, F30m, F40w, F40x at 0.25, the proof prisms) with T115's own F40x at the 16 stations replacing T113's F40x at 0.25."""
    pr = R113.load_prism_set(T113)
    for e, fams in R113.load_prism_set(T115).items():
        pr.setdefault(e, {}).update(fams)
    return pr


def scan_rings_t115(directory: Path) -> dict:
    """``eta -> ring count`` of the mesh-only scan of F40x at its nominal aspect (4/3)."""
    out = {}
    for f in sorted((directory / "mesh").glob("F40x_a1.3333333333333333_e*.json")):
        d = json.loads(f.read_text())
        if d.get("build_ok"):
            out[round(d["eta"], 2)] = int(d["n_rings"])
    return out


def _load_runs(d: Path) -> dict:
    stored = {}
    for v in VARIANTS:
        for op in OPS:
            jf, nf = d / f"shell_{v}_{op}.json", d / "fields" / f"{v}_{op}.npz"
            if jf.exists() and nf.exists():
                stored[(v, op)] = (json.loads(jf.read_text()), dict(np.load(nf)), nf)
    return stored


def cmd_read(a) -> int:  # noqa: PLR0915
    """Every gate evaluated and reported (README sections 4 - 6), a failed one withholds the numbers on its path; A_K / A_K,tau with the arclength read-axis term (T115 default) and, beside, the committed one."""
    preset = check_preset()
    d = a.out
    axis = T112.yaml_axis()
    pr = merged_prisms()
    res: dict = {"preset_sha256": preset, "tool_sha256": {k: B.sha256_of(TOOLS / f"{k}.py") for k in ("l5tw_t115_read", "l5tw_t115", "l5tw_t113_read", "l5tw_t113", "l5tw_t112")}, "gates": {}, "A": {}, "info": {}}
    res["info"]["c_sc_F40x"] = {str(e): pr[e]["F40x"]["c_sc"] for e in sorted(pr) if "F40x" in pr[e]}
    res["info"]["rings_F40x"] = {str(e): pr[e]["F40x"]["rings"] for e in sorted(pr) if "F40x" in pr[e]}
    # carried gates
    gt = {(e, f): v["G_T"]["pass"] for e in pr for f, v in pr[e].items()}
    res["gates"]["G-T"] = {"pass": bool(gt) and all(gt.values()), "n_prisms": len(gt), "failed": [f"{f}@{e}" for (e, f), ok in gt.items() if not ok]}
    res["gates"]["G-box-F"] = T112.g_box_force()
    proof = {str(e): (R113.proof_gate(pr[e]["F20"], pr[e]["F20force"]) if "F20" in pr.get(e, {}) and "F20force" in pr.get(e, {}) else {"pass": False, "reason": "prism missing"}) for e in (0.76, 0.80)}
    res["gates"]["G-proof"] = {"per_station": proof, "pass": all(v["pass"] for v in proof.values())}
    scan = scan_rings_t115(d)
    cfg_bad = [e for e in ETAS if "F40x" not in pr.get(e, {}) or e not in scan or not B.ring_comparable(int(pr[e]["F40x"]["rings"]), scan[e])]
    res["gates"]["G-cfg"] = {"pass": not cfg_bad, "failed_stations": cfg_bad, "scan_rings": {str(e): scan.get(e) for e in ETAS}}
    stored = _load_runs(d)
    res["gates"]["G-store-BE"] = {f"{v}_{op}": store_be_gate(js, ar, nf) for (v, op), (js, ar, nf) in stored.items()}
    ctl = stored.get(("N20_run", "Keff"))
    if ctl is not None and R113.BOX.exists():
        new = np.array(ctl[0]["box_strip_deg"], float)
        old = np.array(json.loads(R113.BOX.read_text())["cases"]["t64_total"]["box_strip_deg"], float)
        same = bool(np.array_equal(np.isnan(new), np.isnan(old)))
        dd = float(np.nanmax(np.abs(new - old))) if same else float("nan")
        res["gates"]["G-ctl"] = {"max_abs_diff_deg": dd, "n_strips": int(len(old)), "nan_pattern_equal": same, "pass": bool(same and dd <= 1e-9)}
    else:
        res["gates"]["G-ctl"] = {"pass": False, "reason": "N20 run K_eff or the stored T98 file missing"}
    # the load of the pair and its conservation
    if all((v, "K") in stored for v in PAIR):
        (_, ar_a, _), (_, ar_b, _) = stored[(PAIR[0], "K")], stored[(PAIR[1], "K")]
        res["gates"]["G-conserve"] = conservation(ar_a["X"], ar_a["F"], ar_b["X"], ar_b["F"])
    else:
        res["gates"]["G-conserve"] = {"pass": False, "reason": "N30s / N40s K runs missing"}
    slopes_t36 = {n: T112.edge_slopes(R113.T36_FIELDS[n]) for n in (20, 30)}
    for (v, op), (js, ar, _nf) in stored.items():
        n = VARIANTS[v][0]
        common = v in PAIR
        fam = "F40x" if common else PRODUCTION_FAMILY[n]
        prisms_n = {e: _prism(pr[e][fam]) for e in pr if fam in pr[e]}
        Xb, Fb = R113._blade(ar["X"], ar["F"])
        sup = ar["sup"]
        slopes_own = T112.edge_slopes_from_arrays(ar["X"][sup], ar["u"][sup, :3])
        coarse, fine = ({}, {}) if common else finer_level_pair(n, pr)
        rows = {}
        for f in RADII:
            st = T112.stations_for(T112.eta_of_frac(f), etas=ETAS)
            if not all(e in prisms_n for e in st):
                rows[str(f)] = {"A_K": float("nan"), "reason": "prisms missing"}
                continue
            r = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, prisms_n, axis, etas=ETAS)
            term, parts = R113._read_axis_term(slopes_own, js["ref_r"], js["box_strip_deg"], axis, f, True)
            term_old, _ = R113._read_axis_term(slopes_own, js["ref_r"], js["box_strip_deg"], axis, f, False)
            r.update({"A_K_tau": r["A_K"] + term, "read_axis_term_deg": term, "read_axis_parts_deg": parts, "A_K_tau_committed_form": r["A_K"] + term_old, "read_axis_term_committed_form_deg": term_old})
            if n in slopes_t36:
                r["read_axis_term_T36_deg"], _ = R113._read_axis_term(slopes_t36[n], js["ref_r"], js["box_strip_deg"], axis, f, True)
            if not common:
                r["G-sc-A"] = a_k_error_from_finer_prisms(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, coarse, fine, axis, ETAS)
            if op == "K" and f in T112.G_K:
                r["closure_ratio_vs_G_K"] = T112.closure_ratio(r["A_K"], T112.G_K[f])
            rows[str(f)] = r
        res["A"][f"{v}_{op}"] = rows
    # G-mesh (N20 t14 / N30 t14 for 0.5 - 0.8 R and the N20 number at 0.95 R) and G-mesh-fine (N30s / N40s for the N30 number at 0.95 R): both reported at every radius, both operators
    res["gates"].update(mesh_gates(res["A"]))
    for (v, op) in stored:
        if v in PAIR:
            continue
        for f in RADII:
            r = res["A"][f"{v}_{op}"].get(str(f))
            if not isinstance(r, dict) or "G-sc-A" not in r:
                continue
            gg = row_gates(v, op, f, res["A"], res["gates"])
            r["gates"], r["status"], r["failed_gates"] = gg, status_label(gg), [g for g, ok in gg.items() if not ok]
    for key, rows in res["A"].items():  # the pair members are information (common load, common F40x prisms), never a number of record
        if key.split("_")[0] in PAIR:
            for r in rows.values():
                if isinstance(r, dict) and "A_K_tau" in r:
                    r["status"] = "INFORMATION (pair member under the common load and the F40x prisms)"
    # information: the rerun against T113's stored values (determinism of the shell solve), T113's A_K beside
    old = json.loads((T113 / "result.json").read_text())["A"] if (T113 / "result.json").exists() else {}
    res["info"]["rerun_minus_T113_A_K_deg"] = {k: {r: (x["A_K"] - old[k][r]["A_K"]) if k in old and r in old[k] and isinstance(x, dict) and "A_K" in x else None for r, x in rows.items()} for k, rows in res["A"].items()}
    (d / a.result).write_text(json.dumps(res, indent=1, default=float) + "\n")
    short = {k: {r: (round(x["A_K"], 4), x.get("status")) for r, x in v.items() if isinstance(x, dict) and "status" in x} for k, v in res["A"].items()}
    print(json.dumps({"gates": {g: (v.get("pass") if isinstance(v, dict) and "pass" in v else "see json") for g, v in res["gates"].items()}, "A": short}, default=str))
    return 0


def _g(x, nd=4):
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{nd}f}"


def render_tables(res: dict) -> str:
    """Markdown tables of ``result.json`` (RESULT.md quotes them)."""
    out = []
    g = res["gates"]
    out.append("### Gates other than the per-radius ones\n\n| gate | observed | verdict |\n|---|---|---|")
    out.append(f"| G-T | {g['G-T']['n_prisms']} prisms, failed {g['G-T']['failed']} | {'PASS' if g['G-T']['pass'] else 'FAIL'} |")
    out.append(f"| G-box-F | fractions {[round(x, 3) for x in g['G-box-F']['fraction']]} (band 0.80 - 0.98) | {'PASS' if g['G-box-F']['pass'] else 'FAIL'} |")
    out.append(f"| G-ctl | max diff {g['G-ctl'].get('max_abs_diff_deg')} deg over {g['G-ctl'].get('n_strips')} strips | {'PASS' if g['G-ctl']['pass'] else 'FAIL'} |")
    out.append(f"| G-proof | per station {({e: v['pass'] for e, v in g['G-proof']['per_station'].items()})} | {'PASS' if g['G-proof']['pass'] else 'FAIL'} |")
    out.append(f"| G-cfg (F40x rings vs the J1 scan, 5 %) | failed stations {g['G-cfg']['failed_stations']} | {'PASS' if g['G-cfg']['pass'] else 'FAIL'} |")
    gc = g["G-conserve"]
    out.append(f"| G-conserve (N40s vs N30s load; force <= 1e-9, moment <= 1e-4) | force {gc.get('force_rel')}, moment {gc.get('moment_rel')} | {'PASS' if gc['pass'] else 'FAIL'} |")
    out.append("\n### G-store-BE (normwise backward error, infinity norm; threshold 1e-12)\n\n| run | eta | ||K|| | work rel. diff | sha256 | verdict |\n|---|---|---|---|---|---|")
    for k, v in g["G-store-BE"].items():
        out.append(f"| {k} | {'n/a' if v['eta'] is None else format(v['eta'], '.3e')} | {'n/a' if v['k_norm'] is None else format(v['k_norm'], '.4e')} | {v['work_rel_diff']:.1e} | {v['sha256_matches']} | {'PASS' if v['pass'] else 'FAIL'} |")
    out.append("\n### G-sc-A: the A_K error implied by the finer-level prism (total = sum of the station terms, deg; tolerance 0.012), K load of each run; signed change in brackets\n\n| variant / operator | " + " | ".join(f"{f} R" for f in RADII) + " |\n|---|" + "---|" * len(RADII))
    for key, rows in res["A"].items():
        if key.split("_")[0] in PAIR:
            continue
        cells = []
        for f in RADII:
            x = rows.get(str(f), {}).get("G-sc-A")
            cells.append("n/a" if not x else (f"{_g(x['total_deg'], 5)} ({x['delta_A_deg']:+.5f}) {'PASS' if x['pass'] else 'FAIL'}" if x["total_deg"] is not None else f"NOT EVALUABLE at {x['not_evaluable']}"))
        out.append(f"| {key} | " + " | ".join(cells) + " |")
    out.append("\n### G-sc-A, the parameter split of the total (c_sc / h_sc / GJ, deg), N20 `t14` and N30 `t14`, K\n\n| mesh | R | c_sc | h_sc | GJ |\n|---|---|---|---|---|")
    for key in ("N20_t14_K", "N30_t14_K"):
        for f in RADII:
            x = res["A"].get(key, {}).get(str(f), {}).get("G-sc-A")
            if x and x["per_station"]:
                tot = {p: sum(r[p] for r in x["per_station"].values()) for p in ("c_sc", "h_sc", "GJ")}
                out.append(f"| {key.split('_')[0]} | {f} | {tot['c_sc']:.5f} | {tot['h_sc']:.5f} | {tot['GJ']:.5f} |")
    out.append("\n### G-mesh (N20 t14 / N30 t14) and G-mesh-fine (N30s / N40s, common load, F40x prisms): |dA| deg, tolerance 0.05\n\n| gate / operator | " + " | ".join(f"{f} R" for f in RADII) + " |\n|---|" + "---|" * len(RADII))
    for gn in ("G-mesh", "G-mesh-fine"):
        for op in OPS:
            out.append(f"| {gn} {op} | " + " | ".join((f"{g[gn][op][str(f)]['dA']:.4f} {'PASS' if g[gn][op][str(f)]['pass'] else 'FAIL'}" if "dA" in g[gn][op][str(f)] else "n/a") for f in RADII) + " |")
    out.append("\n### A_K and A_K,tau, deg (+ = less nose-down); A_K,tau with the arclength factor, the committed form beside; status as pre-set\n\n| run | R | A_K | A_K,tau | A_K,tau (committed form) | status | failed gates |\n|---|---|---|---|---|---|---|")
    for key, rows in res["A"].items():
        for f in RADII:
            r = rows.get(str(f))
            if not r or "A_K_tau" not in r:
                out.append(f"| {key} | {f} | n/a | | | {r.get('reason') if r else 'missing'} | |")
                continue
            out.append(f"| {key} | {f} | {r['A_K']:+.4f} | {r['A_K_tau']:+.4f} | {r['A_K_tau_committed_form']:+.4f} | {r['status']} | {', '.join(r.get('failed_gates', []))} |")
    return "\n".join(out) + "\n"


def cmd_tables(a) -> int:
    res = json.loads((a.out / a.result).read_text())
    txt = render_tables(res)
    (a.out / "tables.md").write_text(txt)
    print(txt[:300])
    return 0


def check_preset() -> str:
    """README.md and every ``README_addendum*.md`` of T115 must match their recorded hashes (exit 3 otherwise); returns the README's hash."""
    import l5tw_t115 as D

    return D.check_preset()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("read")
    s.add_argument("--out", type=Path, default=T115)
    s.add_argument("--result", default="result.json")
    s.set_defaults(fn=cmd_read)
    s = sub.add_parser("tables")
    s.add_argument("--out", type=Path, default=T115)
    s.add_argument("--result", default="result.json")
    s.set_defaults(fn=cmd_tables)
    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
