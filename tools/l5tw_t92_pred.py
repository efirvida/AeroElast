"""L5 T92 (logs/l5_twoway/t92/README.md): the pre-set prediction arithmetic of the resampled-master `cutoff_style` 0 reference ("style 0R"), from stored products only (no SONATA, no OpenFAST).

* ``blend_tc`` / ``tc_ratio``: the relative thickness of SONATA c067e7a's blend of the two neighbouring master airfoils (the numpy statement ``l5tw_t90_blend.index_blend``), on the yaml as it is and on the yaml with
  every master resampled to a common parametrisation (``l5tw_t90_blend.derive_yaml``); their ratio is the thickness change the resampling makes at a station.
* ``fit_exponent`` / ``predicted_ratio``: ``B / A = (tc_B / tc_A) ** p`` per stiffness entry, ``p`` fitted by least squares through the origin in the logarithms on the four stations T90b measured.
* ``scale_table``: a stored table with those diagonal ratios applied inside the band; ``eb_ratio``: the Euler-Bernoulli tip deflection ratio of two tables under the production strip loads
  (``l5tw_t79_eb.tip_deflection``, the recipe of ``odd/tasks/l5-causal-study.md`` section J).
* ``scaled_change`` / ``hit``: a row's reference change predicted by scaling the measured style 2 -> style 0 change with a driver ratio, and the pre-set hit rule.

    scripts/aeroenv.sh python -I tools/l5tw_t92_pred.py predict --out logs/l5_twoway/t92/pred     # writes pred.json and pred.md; every input is a stored file
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t79_eb as EB  # noqa: E402
import l5tw_t90_blend as B  # noqa: E402

BAND = (0.25, 0.65)  # the band of the task and of T84's band means
FIT_ETAS = (0.25, 0.40, 0.50, 0.60)  # the four stations T90b built with resampled masters
QUANTITIES = {"EA": ("K", 2), "EI_edge": ("K", 3), "EI_flap": ("K", 4), "GJ": ("K", 5), "mass": ("M", 0)}  # diagonal entries of the deck frame, T84's definitions
HIT_SHARE = 0.5  # pre-set (README section 4): a predicted change is a hit when the measured one has its sign and is within 50 % of its size


# --------------------------------------------------------------------------------------------- blend thickness
def master_xy(doc: dict, name: str) -> np.ndarray:
    """``Airfoil.read_yaml_airfoil``: the coordinates in LIST order, y shifted so that the first and last y average to 0."""
    a = next(a for a in doc["airfoils"] if a["name"] == name)
    xy = np.stack([a["coordinates"]["x"], a["coordinates"]["y"]], 1).astype(float)
    xy[:, 1] -= (xy[0, 1] + xy[-1, 1]) / 2.0
    return xy


def master_pair(doc: dict, eta: float) -> tuple[str, str, float]:
    """``interp_airfoil_position``: ``(name_lo, name_hi, k)``, the blend being LINEAR in the span position of the yaml's ``outer_shape.airfoils`` list; a master station gives ``(name, name, 0.0)``."""
    spec = doc["components"]["blade"]["outer_shape"]["airfoils"]
    pos, names = [s["spanwise_position"] for s in spec], [s["name"] for s in spec]
    for p, n in zip(pos, names, strict=True):
        if abs(p - eta) < 1e-12:
            return n, n, 0.0
    mi = int(np.argmin([abs(p - eta) for p in pos]))
    lo, hi = (mi, mi + 1) if eta > pos[mi] else (mi - 1, mi)
    if lo < 0 or hi >= len(pos):
        raise ValueError(f"eta {eta} is outside the airfoil list")
    return names[lo], names[hi], (eta - pos[lo]) / (pos[hi] - pos[lo])


def blend_tc(doc: dict, eta: float) -> float:
    """Maximum thickness / chord of SONATA's airfoil at ``eta`` (the master itself on a master station)."""
    lo, hi, k = master_pair(doc, eta)
    xy = master_xy(doc, lo) if lo == hi else B.index_blend(master_xy(doc, lo), master_xy(doc, hi), k)
    return B.outline_tc(xy)


def tc_ratio(doc_a: dict, doc_b: dict, eta: float) -> float:
    """``tc(B) / tc(A)`` at ``eta``: A = the yaml as it is, B = the yaml with resampled masters."""
    return blend_tc(doc_b, eta) / blend_tc(doc_a, eta)


# --------------------------------------------------------------------------------------------- the exponent law
def fit_exponent(tc_ratios, q_ratios) -> float:
    """``p`` minimising ``sum (ln q - p ln r_t)^2``: through the origin, because no thickness change is no stiffness change."""
    r, q = np.log(np.asarray(tc_ratios, float)), np.log(np.asarray(q_ratios, float))
    if r.shape != q.shape:
        raise ValueError("the thickness ratios and the stiffness ratios must have the same length")
    d = float(r @ r)
    if d < 1e-18:
        raise ValueError("no thickness change in the fit set: the exponent is not defined")
    return float(r @ q / d)


def predicted_ratio(tc_r, p: float):
    return np.asarray(tc_r, float) ** p


# --------------------------------------------------------------------------------------------- tables
def scale_table(eta, K, M, ratios: dict, band=BAND):
    """Copies of ``K`` (n,6,6) and ``M`` (n,6,6) with the diagonal entries of ``QUANTITIES`` multiplied by ``ratios[q]`` (n,) at the stations inside ``band`` (inclusive); nothing else changes."""
    eta, K2, M2 = np.asarray(eta, float), np.array(K, float), np.array(M, float)
    inside = (eta >= band[0] - 1e-9) & (eta <= band[1] + 1e-9)
    for q, (which, i) in QUANTITIES.items():
        arr = K2 if which == "K" else M2
        arr[inside, i, i] = arr[inside, i, i] * np.asarray(ratios[q], float)[inside]
    return K2, M2


def band_mean(eta, values, band=BAND) -> float:
    eta = np.asarray(eta, float)
    sel = (eta >= band[0] - 1e-9) & (eta <= band[1] + 1e-9)
    return float(np.mean(np.asarray(values, float)[sel]))


# --------------------------------------------------------------------------------------------- Euler-Bernoulli driver
def eb_ratio(z, K_a, K_b, kind: str, zs, w, f_np, f_tp) -> float:
    """``tip(K_b) / tip(K_a) - 1`` of the EB tip deflection: flap = K[4][4] under ``Np``, edge = K[3][3] under ``Tp``, line loads on the strips at ``zs`` of widths ``w``."""
    if kind not in ("flap", "edge"):
        raise ValueError(f"kind must be 'flap' or 'edge', not {kind!r}")
    i, load = (4, f_np) if kind == "flap" else (3, f_tp)
    z = np.asarray(z, float)
    a = EB.tip_deflection(z, np.asarray(K_a, float)[:, i, i], zs, load, w)
    b = EB.tip_deflection(z, np.asarray(K_b, float)[:, i, i], zs, load, w)
    return b / a - 1.0


# --------------------------------------------------------------------------------------------- scaled row change and the hit rule
def scaled_change(delta_cal: float, d_new: float, d_cal: float) -> float:
    """The predicted change of a row's reference between two blades: the change measured on a calibration step (style 2 -> style 0) times the ratio of the driver (an EB tip ratio) of the new step to the calibration's."""
    if abs(d_cal) < 1e-15:
        raise ValueError("the calibration driver is zero: no scaling is defined")
    return delta_cal * d_new / d_cal


def hit(pred: float, meas: float, resolution: float, share: float = HIT_SHARE) -> bool:
    """A prediction is a hit when it and the measurement are both inside the resolution (``no change`` held), or have the same sign and the measurement is within ``share`` of the predicted size."""
    if abs(pred) <= resolution and abs(meas) <= resolution:
        return True
    if abs(pred) <= resolution or abs(meas) <= resolution:
        return False
    return bool(np.sign(pred) == np.sign(meas) and abs(meas - pred) <= share * abs(pred))


# --------------------------------------------------------------------------------------------- the reading rule per row (README section 4; the same function reads the measured and the predicted rows)
BAND_ROWS = ("P1", "P2", "P3", "R1", "R2", "R3", "F1", "E1", "W3")  # S5: 5 % on power / torque / thrust, tip deflections and tip twist (W3 = the 0.95 R production-estimator row, L137)
D_ROWS = ("D1", "D2", "D3")  # S5 (L185 (1)): attribution, gap in pp of rigid, <= 0.2 pp not resolved
D_RESOLUTION_PP = 0.2
BAND_PCT = 5.0


def row_class(row_id: str, diagnostic: bool, rel_pct: float, gap: float) -> str:
    """The class of one row against one reference.  Band rows: ``PASS`` or ``RED+`` / ``RED-`` (sign of the relative difference).  D rows: ``resolved+`` / ``resolved-`` / ``not resolved`` by the gap in pp
    (the CCBlade-integral diagnostic rows by the same rule; the 5 % colour of a delta plays no part).  W1 / W2 are not S5-judged rows: their colour is printed as ``diag PASS`` / ``diag RED+-``."""
    if row_id in D_ROWS:
        if abs(gap) <= D_RESOLUTION_PP:
            return "not resolved"
        return "resolved+" if gap > 0 else "resolved-"
    colour = "PASS" if abs(rel_pct) <= BAND_PCT else ("RED+" if rel_pct > 0 else "RED-")
    return colour if row_id in BAND_ROWS else f"diag {colour}"


# --------------------------------------------------------------------------------------------- predicted references of the 0R blade
def _kind(key: str) -> tuple[str, str]:
    """``(unit, driver)`` of a ``q0_table`` key: deltas in pp driven by the flap ratio, rigid quantities by the mass ratio, the flexible tip edge by the edge ratio, everything else by the flap ratio."""
    if key.startswith("delta_"):
        return "pp", "flap"
    if key.endswith("/rigid"):
        return "%", "mass"
    if key == "tip_edge_m/flex":
        return "%", "edge"
    return "%", "flap"


def predict_refs(old: dict, s0: dict, drivers: dict) -> dict:
    """Per key of ``s0`` (``{key: {q0, unc}}``): the change measured from ``old`` (style 2) to ``s0`` (style 0) is the calibration step; the predicted change to the 0R blade is that step scaled by
    ``drivers[kind] = (d_new, d_cal)`` (EB tip ratios or the mass ratio of the 0 -> 0R step and of the 2 -> 0 step).  ``resolution`` = twice the stored uncertainty in the unit of the row."""
    out = {}
    for key, v in s0.items():
        if key not in old:
            continue
        unit, kind = _kind(key)
        cal = 100.0 * (v["q0"] / old[key]["q0"] - 1.0) if unit == "%" else v["q0"] - old[key]["q0"]
        d_new, d_cal = drivers[kind]
        change = 0.0 if cal == 0.0 else scaled_change(cal, d_new, d_cal)
        q0p = v["q0"] * (1.0 + change / 100.0) if unit == "%" else v["q0"] + change
        res = 2.0 * v["unc"] if unit == "pp" else 100.0 * 2.0 * v["unc"] / abs(v["q0"])
        out[key] = {"unit": unit, "driver": kind, "cal": cal, "pred_change": change, "q0_style0": v["q0"], "q0_pred": q0p, "resolution": res}
    return out


# --------------------------------------------------------------------------------------------- the stored inputs and the predict command
SCRATCH = Path(__import__("os").environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
YAML_A = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
YAML_B = SCRATCH / "l5_twoway/t90/IEA-15-240-RWT_resampled.yaml"
YAML_B_SHA = "5f92514aea2abb45d115bdb648678576f64f29ff08ea6a43551654499fd9324d"  # T90b derive.out
TABLE_S0 = REPO / "logs/l5_twoway/t84/sonata_style0_table.json"  # the blade of T84's flexible q0 ladder (the style-0 reference column)
TABLE_S2 = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
STATIONS_B = SCRATCH / "l5_twoway/t90/tables_B"  # T90b: the resampled-master build at the four stations
STATIONS_A = REPO / "logs/l5_twoway/t84/sonata_style0"  # the stored style-0 station files (T84)
DAT = "IEA-15-240-RWT_BeamDyn_Blade.dat"
Q0_S2 = REPO / "logs/l5_twoway/t44/dt_refs5.json"
Q0_S0 = REPO / "logs/sonata_style0/t3/reads.json"
COUPLED = REPO / "logs/l5_twoway/t68/coupled.json"
MESH = REPO / "logs/l5_twoway/t69/mesh_table.json"


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_table(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = json.loads(Path(path).read_text())
    return np.array(d["eta"], float), np.array(d["K"], float), np.array(d["M"], float)


def station_ratios(root_b: Path, root_a: Path, etas) -> dict:
    """``{quantity: [B / A at each station]}`` of the diagonal entries of the station files of two builds."""
    import twist_p1 as tp

    out = {q: [] for q in QUANTITIES}
    for e in etas:
        _, kb, mb = tp.parse_blade(Path(root_b) / f"eta_{e:.6f}" / DAT)
        _, ka, ma = tp.parse_blade(Path(root_a) / f"eta_{e:.6f}" / DAT)
        for q, (which, i) in QUANTITIES.items():
            a, b = (ka[0], kb[0]) if which == "K" else (ma[0], mb[0])
            out[q].append(float(b[i, i] / a[i, i]))
    return out


def ours_rows() -> list[dict]:
    """The production rows of the stored N20 run 11790528 (``coupled.json``) paired by (id, definition) with the stored N30 run 11791945 (``mesh_table.json``), with the S6 mesh reading as stored."""
    coupled = json.loads(COUPLED.read_text())["rows"]["production"]
    mesh = {(r["id"], r["definition"]): r for r in json.loads(MESH.read_text())["rows"]}
    out = []
    for s in coupled:
        m = mesh[(s["id"], s["definition"])]
        if abs(m["ours_n20"] - s["ours"]) > 1e-12 * max(1.0, abs(s["ours"])):
            raise ValueError(f"{s['id']}: the N20 value of mesh_table.json is not the one of coupled.json")
        out.append({"id": s["id"], "definition": s["definition"], "diagnostic": "diagnostic" in s["definition"], "ours_n20": s["ours"], "ours_n30": m["ours_n30"],
                    "s6_change": m["s6_change"], "s6_unit": m["s6_unit"], "s6_inside": m["s6_inside"]})
    return out


def row_reading(row: dict, q0: float) -> dict:
    """The class of a row against a reference value at N20 and at N30 (same rule), with the relative difference and the gap."""
    out = {}
    for tag in ("n20", "n30"):
        ours = row[f"ours_{tag}"]
        rel = 100.0 * (ours / q0 - 1.0)
        gap = ours - q0
        out[tag] = {"rel": rel, "gap": gap, "class": row_class(row["id"], row["diagnostic"], rel, gap)}
    return out


def reading_label(read: dict, s6_inside: bool) -> str:
    """The class at N20 with its mesh standing: ``mesh-stable`` when N20 and N30 give the same class and the S6 band holds, else ``mesh-open`` with the reason."""
    c20, c30 = read["n20"]["class"], read["n30"]["class"]
    if c20 != c30:
        return f"{c20} / mesh-open (N30 {c30})"
    return f"{c20} / mesh-stable" if s6_inside else f"{c20} / mesh-open (S6 outside)"


def cmd_predict(out: Path) -> int:
    import sonata_style0_t3 as S3

    out.mkdir(parents=True, exist_ok=True)
    if _sha(YAML_B) != YAML_B_SHA:
        raise SystemExit(f"{YAML_B} is not the derived yaml of T90b")
    doc_a, doc_b = (yaml.safe_load(p.read_text()) for p in (YAML_A, YAML_B))
    eta, K0, M0 = load_table(TABLE_S0)
    eta2, K2, M2 = load_table(TABLE_S2)
    if not np.array_equal(eta, eta2):
        raise SystemExit("the style-0 and style-2 tables do not share their stations")
    # 1 thickness ratio at every deck station; 2 the four measured B / A (T90b) and the exponent law
    r_t = {float(e): tc_ratio(doc_a, doc_b, float(e)) for e in eta}
    meas = station_ratios(STATIONS_B, STATIONS_A, FIT_ETAS)
    p = {q: fit_exponent([r_t[e] for e in FIT_ETAS], meas[q]) for q in QUANTITIES}
    fit_resid_pp = {q: [100.0 * (predicted_ratio(r_t[e], p[q]) - m) for e, m in zip(FIT_ETAS, meas[q], strict=True)] for q in QUANTITIES}
    ratios = {q: np.array([predicted_ratio(r_t[float(e)], p[q]) for e in eta]) for q in QUANTITIES}
    K0R, M0R = scale_table(eta, K0, M0, ratios, BAND)
    band_e = [float(e) for e in eta if BAND[0] - 1e-9 <= e <= BAND[1] + 1e-9]
    band = {q: {f"{e:.3f}": float(ratios[q][list(eta).index(e)]) for e in band_e} for q in QUANTITIES}
    band_mean_pred = {q: band_mean(eta, ratios[q], BAND) for q in QUANTITIES}
    (out / "table_0R_predicted.json").write_text(json.dumps({"eta": eta.tolist(), "K": K0R.tolist(), "M": M0R.tolist(), "note": "style-0 table (T84) with the predicted diagonal ratios inside 0.25-0.65; NOT a measurement"}))
    # 3 Euler-Bernoulli drivers under the production strip loads (N20 field t64)
    zs, w, f_np, f_tp = EB._strips(EB.MEANS)
    z = eta * EB.BLADE_LENGTH
    d = {"flap_2to0": eb_ratio(z, K2, K0, "flap", zs, w, f_np, f_tp), "flap_0to0R": eb_ratio(z, K0, K0R, "flap", zs, w, f_np, f_tp),
         "edge_2to0": eb_ratio(z, K2, K0, "edge", zs, w, f_np, f_tp), "edge_0to0R": eb_ratio(z, K0, K0R, "edge", zs, w, f_np, f_tp),
         "mass_2to0": band_mean(eta, M0[:, 0, 0] / M2[:, 0, 0] - 1.0, BAND), "mass_0to0R": band_mean_pred_minus_one(ratios["mass"], eta)}
    drivers = {"flap": (d["flap_0to0R"], d["flap_2to0"]), "edge": (d["edge_0to0R"], d["edge_2to0"]), "mass": (d["mass_0to0R"], d["mass_2to0"])}
    old = S3.ref_summary(json.loads(Q0_S2.read_text())["table"])
    s0 = S3.ref_summary(json.loads(Q0_S0.read_text())["q0_style0"])
    refs = predict_refs(old, s0, drivers)
    # 3b the same band-mean read as T84's report (vs style 2 / style 0, deck, T79 thin-wall integral) on the predicted table and on the stored style 0
    import l5tw_t84_gate as G

    rd = lambda path: json.loads(Path(path).read_text())  # noqa: E731
    deck, clt, yml = rd(REPO / "logs/l3v2/bd_variants/deck_table.json"), rd(REPO / "logs/l5_twoway/t79/clt_stations.json"), G.load_yaml(YAML_A)
    t0, t2, tp_ = rd(TABLE_S0), rd(TABLE_S2), {"eta": eta.tolist(), "K": K0R.tolist(), "M": M0R.tolist()}
    reports = {"pred_vs_style0": G.report(tp_, t0, deck, clt, yml), "pred_vs_style2": G.report(tp_, t2, deck, clt, yml), "style0_vs_style2": G.report(t0, t2, deck, clt, yml)}
    # 4 the predicted rows
    rows = []
    for r in ours_rows():
        key = S3.ROW_KEY[r["id"]]
        rows.append({"id": r["id"], "definition": r["definition"], "key": key, "unit": refs[key]["unit"], "ours_n20": r["ours_n20"], "ours_n30": r["ours_n30"], "s6_inside": r["s6_inside"],
                     "q0_style2": old[key]["q0"], "q0_style0": s0[key]["q0"], "q0_pred": refs[key]["q0_pred"], "pred_change": refs[key]["pred_change"], "resolution": refs[key]["resolution"],
                     "read_style2": row_reading(r, old[key]["q0"]), "read_style0": row_reading(r, s0[key]["q0"]), "read_pred": row_reading(r, refs[key]["q0_pred"])})
    res = {"inputs": {"yaml_A": _sha(YAML_A), "yaml_B": _sha(YAML_B), "table_style0": _sha(TABLE_S0), "table_style2": _sha(TABLE_S2), "q0_style2": _sha(Q0_S2), "q0_style0": _sha(Q0_S0), "coupled": _sha(COUPLED), "mesh_table": _sha(MESH)},
           "tc_ratio_B_over_A": {f"{e:.3f}": v for e, v in r_t.items()}, "fit_etas": list(FIT_ETAS), "measured_B_over_A_T90b": meas, "exponent": p, "fit_residual_pp": fit_resid_pp,
           "predicted_B_over_A_band": band, "predicted_band_mean": band_mean_pred, "reports": reports, "drivers": d, "refs": refs, "rows": rows}
    (out / "pred.json").write_text(json.dumps(res, indent=1) + "\n")
    (out / "pred.md").write_text(render_pred(res))
    print((out / "pred.md").read_text())
    return 0


def band_mean_pred_minus_one(ratio, eta) -> float:
    return band_mean(eta, np.asarray(ratio, float) - 1.0, BAND)


def render_pred(res: dict) -> str:
    L = ["# T92 predictions (stored products only; generated by `tools/l5tw_t92_pred.py predict`)", "", "## 1 thickness ratio tc_B / tc_A of the blend at every deck station", "", "| eta | tc_B / tc_A |", "|---|---|"]
    L += [f"| {e} | {v:.5f} |" for e, v in res["tc_ratio_B_over_A"].items()]
    L += ["", "## 2 exponent law B / A = (tc_B / tc_A)^p fitted on the four T90b stations (0.25 / 0.40 / 0.50 / 0.60)", "", "| quantity | p | measured B/A (T90b) | in-sample residual (pp) |", "|---|---|---|---|"]
    for q, v in res["exponent"].items():
        L.append(f"| {q} | {v:.3f} | {', '.join(f'{x:.4f}' for x in res['measured_B_over_A_T90b'][q])} | {', '.join(f'{x:+.2f}' for x in res['fit_residual_pp'][q])} |")
    L += ["", "## 3 predicted B / A in the band 0.25-0.65 (the five stations 0.30 / 0.35 / 0.45 / 0.55 / 0.65 are out of sample) and the band mean", "", "| quantity | " + " | ".join(next(iter(res["predicted_B_over_A_band"].values())).keys()) + " | band mean |", "|---|" + "---|" * 10]
    for q, v in res["predicted_B_over_A_band"].items():
        L.append(f"| {q} | " + " | ".join(f"{x:.4f}" for x in v.values()) + f" | {res['predicted_band_mean'][q]:.4f} |")
    L += ["", "## 4 Euler-Bernoulli drivers (production strip loads, N20 field t64) and the calibration", "", "| driver | value |", "|---|---|"] + [f"| {k} | {v:+.5f} |" for k, v in res["drivers"].items()]
    L += ["", "## 5 predicted references (change from style 0 to 0R = the measured style 2 -> style 0 change scaled by the driver ratio)", "", "| key | unit | calibration step 2 -> 0 | predicted change 0 -> 0R | q0 style 0 | q0 0R predicted | resolution |", "|---|---|---|---|---|---|---|"]
    for k, v in res["refs"].items():
        L.append(f"| {k} | {v['unit']} | {v['cal']:+.4f} | {v['pred_change']:+.4f} | {v['q0_style0']:.6g} | {v['q0_pred']:.6g} | {v['resolution']:.3g} |")
    L += ["", "## 5b band means of the diagonal ratios (T84's `report`): predicted 0R vs style 0 / style 2, and the stored style 0 vs style 2; vs the deck and vs the T79 thin-wall integral", "",
          "| report | band | reference | EA | EI_edge | EI_flap | GJ |", "|---|---|---|---|---|---|---|"]
    for name, rep in res["reports"].items():
        for b in ("band_mean_0.25_0.65", "band_mean_0.20_0.85"):
            for ref, key in (("table", "vs_old"), ("deck", "vs_deck"), ("thin-wall integral", "vs_clt")):
                v = rep[key][b]
                L.append(f"| {name} | {b[10:]} | {ref} | {v['EA']:.4f} | {v['EI_edge']:.4f} | {v['EI_flap']:.4f} | {v['GJ']:.4f} |")
    L += ["", "## 6 predicted rows (production run, class under the reading rule)", "", "| id | definition | S6 N20 vs N30 | style 2: rel N20 / N30 (%): class | style 0: rel N20 / N30: class | 0R predicted: rel N20 / N30: class |", "|---|---|---|---|---|---|"]
    for r in res["rows"]:
        c = lambda x: f"{x['n20']['rel']:+.2f} / {x['n30']['rel']:+.2f}: {reading_label(x, r['s6_inside'])}"  # noqa: E731
        L.append(f"| {r['id']} | {r['definition'][:12]} | {'inside' if r['s6_inside'] else 'OUTSIDE'} | {c(r['read_style2'])} | {c(r['read_style0'])} | {c(r['read_pred'])} (gap N20 {r['read_pred']['n20']['gap']:+.4g}) |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("predict")
    p.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_predict(a.out)


if __name__ == "__main__":
    raise SystemExit(main())
