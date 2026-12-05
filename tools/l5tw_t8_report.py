"""L5 two-way T8: tables of ``tools/l5tw_t8_run.py`` JSONs (pure post-processing, no ``aeroelast`` import).

    python3 tools/l5tw_t8_report.py <run.json> <out_dir>      # writes <out_dir>/summary.json and <out_dir>/tables.md

All shell and BeamDyn numbers are per unit load (aero increment over the centrifugal state, divided by the scale), twist in deg at r/R
0.6 / 0.8 / 0.95 by the production strip read, tip flap / edge in m.  "Linear limit" = the smallest nonlinear scale against the one-solve linear
shell of the same run; "captured fraction" = shell (nl(1) - nl(smallest)) over BeamDyn (nl(1) - nl(smallest)) per station.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

FRACTIONS = (0.6, 0.8, 0.95)


def _arr(v) -> np.ndarray:
    return np.array([np.nan if x is None else x for x in v], float)


def _interp(x, y, x0):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    return float(np.interp(x0, x[ok], y[ok]))


def at_stations(doc: dict, shell_deg, bd_z, bd_deg, fractions=FRACTIONS) -> dict:
    """Shell and BeamDyn twist (deg) at span z of r = frac R (strip ``r``, ``z`` of the run)."""
    r, z = np.asarray(doc["strips"]["r"], float), np.asarray(doc["strips"]["z"], float)
    sh = _arr(shell_deg)
    out = {}
    for f in fractions:
        r0 = f * float(r[-1])
        z0 = _interp(r, z, r0)
        out[f] = {"z_m": z0, "shell_deg": _interp(r, sh, r0), "bd_deg": _interp(bd_z, bd_deg, z0)}
    return out


def _bd_tip(bd_entry: dict) -> dict:
    u = np.asarray(bd_entry["u"], float)
    return {"tip_flap": float(u[-1, 1]), "tip_edge": float(u[-1, 0])}


def _scale_key(s: float) -> str:
    return f"{s:g}"


def summarise_one(doc: dict, state: str, ch: str, key: str = "nl") -> dict:
    nl = doc.get(key, {}).get(state, {}).get(ch)
    out: dict = {"converged": bool(nl and nl.get("converged"))}
    if not nl or not nl["scales"]:
        return out
    bd = doc.get("bd", {}).get(state, {}).get(ch)
    lin = doc["linear"][state][ch]
    scales = sorted(float(k) for k in nl["scales"])
    s_min, s_max = scales[0], scales[-1]
    rows = {}
    for s in scales:
        e = nl["scales"][_scale_key(s)]
        row = {"shell": {"tip_flap": e["tip_flap_y_m"], "tip_edge": e["tip_edge_x_m"], "iterations": e["iterations"], "residual": e["residual"],
                         "twist": {f: v for f, v in at_stations(doc, e["production_deg"], doc["strips"]["z"], e["production_deg"]).items()}}}
        if bd and _scale_key(s) in bd:
            b = bd[_scale_key(s)]
            st = at_stations(doc, e["production_deg"], bd["z"], b["twist_deg"])
            row["shell"]["twist"] = {f: v["shell_deg"] for f, v in st.items()}
            row["bd"] = {**_bd_tip(b), "twist": {f: v["bd_deg"] for f, v in st.items()}}
        else:
            row["shell"]["twist"] = {f: v["shell_deg"] for f, v in at_stations(doc, e["production_deg"], doc["strips"]["z"], e["production_deg"]).items()}
        rows[s] = row
    out["scales"] = rows
    out["shell_linear_solve"] = {"tip_flap": lin["tip_flap_y_m"], "tip_edge": lin["tip_edge_x_m"],
                                 "twist": {f: v for f, v in ((f, _interp(doc["strips"]["r"], _arr(lin["production_deg"]), f * float(doc["strips"]["r"][-1]))) for f in FRACTIONS)}}
    # linear limit: smallest nonlinear scale against the one-solve linear shell
    e0 = nl["scales"][_scale_key(s_min)]
    d = _arr(e0["production_deg"]) - _arr(lin["production_deg"])
    out["linear_limit"] = {"scale": s_min, "tip_flap_rel": abs(e0["tip_flap_y_m"] - lin["tip_flap_y_m"]) / abs(lin["tip_flap_y_m"]),
                           "tip_edge_rel": abs(e0["tip_edge_x_m"] - lin["tip_edge_x_m"]) / abs(lin["tip_edge_x_m"]),
                           "twist_max_abs_deg": float(np.nanmax(np.abs(d))),
                           "twist_at": {f: _interp(doc["strips"]["r"], d, f * float(doc["strips"]["r"][-1])) for f in FRACTIONS}}
    if s_max > s_min:
        sh_d = {f: rows[s_max]["shell"]["twist"][f] - rows[s_min]["shell"]["twist"][f] for f in FRACTIONS}
        out["shell_nl_minus_lin_deg"] = sh_d
        out["shell_nl_minus_lin_m"] = {"tip_flap": rows[s_max]["shell"]["tip_flap"] - rows[s_min]["shell"]["tip_flap"],
                                       "tip_edge": rows[s_max]["shell"]["tip_edge"] - rows[s_min]["shell"]["tip_edge"]}
        if "bd" in rows[s_max] and "bd" in rows[s_min]:
            bd_d = {f: rows[s_max]["bd"]["twist"][f] - rows[s_min]["bd"]["twist"][f] for f in FRACTIONS}
            out["bd_nl_minus_lin_deg"] = bd_d
            out["bd_nl_minus_lin_m"] = {k: rows[s_max]["bd"][k] - rows[s_min]["bd"][k] for k in ("tip_flap", "tip_edge")}
            out["captured_fraction"] = {f: (sh_d[f] / bd_d[f] if abs(bd_d[f]) > 1e-12 else None) for f in FRACTIONS}
            out["gap_nl_deg"] = {f: rows[s_max]["shell"]["twist"][f] - rows[s_max]["bd"]["twist"][f] for f in FRACTIONS}
            out["gap_lin_deg"] = {f: rows[s_min]["shell"]["twist"][f] - rows[s_min]["bd"]["twist"][f] for f in FRACTIONS}
    return out


def summarise(doc: dict, key: str = "nl") -> dict:
    """``key`` = ``nl`` (total-Lagrangian Newton) or ``kg`` (initial-stress fixed-point update); both carry the same per-scale fields."""
    return {state: {ch: summarise_one(doc, state, ch, key) for ch in doc.get(key, {}).get(state, {})} for state in doc.get(key, {})}


def _f(v, p=3):
    return "n/a" if v is None else f"{v:+.{p}f}"


def tables(doc: dict, summ: dict, key: str = "nl", title: str = "total-Lagrangian Newton") -> str:
    L = [f"# L5 T8 tables, {title} (per unit load; twist deg at r/R 0.6 / 0.8 / 0.95)", ""]
    for state, chs in summ.items():
        for ch, s in chs.items():
            L += [f"## {state} / {ch}", ""]
            if not s.get("scales"):
                L += [f"nonlinear march not converged ({doc[key][state][ch]})", ""]
                continue
            L += ["| source | scale | tip flap [m] | tip edge [m] | tw 0.6 | tw 0.8 | tw 0.95 | its |", "|---|---|---|---|---|---|---|---|"]
            sl = s["shell_linear_solve"]
            L.append(f"| shell linear solve | - | {_f(sl['tip_flap'])} | {_f(sl['tip_edge'])} | " + " | ".join(_f(sl["twist"][f]) for f in FRACTIONS) + " | - |")
            for sc, row in s["scales"].items():
                sh = row["shell"]
                L.append(f"| shell NL | {sc:g} | {_f(sh['tip_flap'])} | {_f(sh['tip_edge'])} | " + " | ".join(_f(sh["twist"][f]) for f in FRACTIONS) + f" | {sh['iterations']} |")
                if "bd" in row:
                    b = row["bd"]
                    L.append(f"| BeamDyn | {sc:g} | {_f(b['tip_flap'])} | {_f(b['tip_edge'])} | " + " | ".join(_f(b["twist"][f]) for f in FRACTIONS) + " | - |")
            ll = s["linear_limit"]
            L += ["", f"linear limit (NL scale {ll['scale']:g} vs the linear solve): tip flap {ll['tip_flap_rel']:.2e} rel, tip edge {ll['tip_edge_rel']:.2e} rel, "
                  f"twist max {ll['twist_max_abs_deg']:.4f} deg, at stations " + " / ".join(_f(ll["twist_at"][f], 4) for f in FRACTIONS)]
            if "shell_nl_minus_lin_deg" in s:
                L.append("shell nl - lin (deg): " + " / ".join(_f(s["shell_nl_minus_lin_deg"][f]) for f in FRACTIONS)
                         + "; tip flap/edge (m): " + " / ".join(_f(s["shell_nl_minus_lin_m"][k]) for k in ("tip_flap", "tip_edge")))
            if "bd_nl_minus_lin_deg" in s:
                L.append("BeamDyn nl - lin (deg): " + " / ".join(_f(s["bd_nl_minus_lin_deg"][f]) for f in FRACTIONS)
                         + "; tip flap/edge (m): " + " / ".join(_f(s["bd_nl_minus_lin_m"][k]) for k in ("tip_flap", "tip_edge")))
                L.append("captured fraction: " + " / ".join(_f(s["captured_fraction"][f], 2) for f in FRACTIONS))
                L.append("gap shell - BD at scale min (deg): " + " / ".join(_f(s["gap_lin_deg"][f]) for f in FRACTIONS)
                         + "; at scale max: " + " / ".join(_f(s["gap_nl_deg"][f]) for f in FRACTIONS))
            L.append("")
    return "\n".join(L) + "\n"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit(__doc__)
    doc = json.loads(Path(argv[0]).read_text())
    out = Path(argv[1])
    out.mkdir(parents=True, exist_ok=True)
    summ, summ_kg = summarise(doc, "nl"), summarise(doc, "kg")
    head = {k: doc[k] for k in ("N", "mesh", "n_nodes", "rpm", "omega_rad_s", "hub_radius", "scales", "rtol", "f_cf_vs_ksp_rel", "load_F_total", "elapsed_s") if k in doc}
    (out / "summary.json").write_text(json.dumps({"task": "l5-two-way T8", "run": head, "cf": doc.get("cf", {}), "diag": doc.get("diag"), "summary_tl": summ, "summary_kg": summ_kg}, indent=1, default=str) + "\n")
    (out / "tables.md").write_text(tables(doc, summ, "nl", "total-Lagrangian Newton") + "\n" + tables(doc, summ_kg, "kg", "initial-stress (K_G) fixed-point update"))
    print(f"wrote {out / 'summary.json'} and {out / 'tables.md'}")


if __name__ == "__main__":
    main()
