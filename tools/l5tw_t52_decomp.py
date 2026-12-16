"""L5 two-way T52 H-E1a: closed decomposition of the tip-edge gap (ours vs the artefact-free OpenFAST q0), one metric definition, one mesh.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l5tw_t52_decomp.py --cross logs/l5_twoway/t52/cross_t51.json \
        --coupled-table logs/l5_twoway/t51/table.json --refs logs/l5_twoway/t44/dt_refs5.json --of-run <OpenFAST run.out> --out logs/l5_twoway/t52/decomp

Metric: the tip edge displacement (BeamDyn frame, tool sign, m), axis read at z = 117.  Quantities (see ``logs/l5_twoway/t52/README.md`` section 1, written before the measurement):
O ours coupled, S shell static under our mean loads, B BeamDyn SONATA nonlinear under our loads, A BeamDyn nonlinear under the AeroDyn loads, P OpenFAST BeamDyn profile read at z 117,
T OpenFAST tip node, Q the artefact-free reference q0.  Gap G = O - Q; the six telescoping terms t0..t5 sum to G exactly; the closure residual is t0 + t3 + t4 + t5.
No number is computed by hand: every input is read from a stored file and every output is arithmetic on them.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

EDGE_ROW = "tip edge m, axis read z 117"
REF_KEY = "tip_edge_m/flex"
Z_TIP = 117.0
LIMIT = 0.01  # pre-set, README section 1: closure residual <= 1 % of the reference magnitude
TERMS = ("t0_coupled_vs_static", "t1_structure", "t2_loads", "t3_static_vs_openfast_profile", "t4_read_definition", "t5_dt_vs_q0")


def telescope(O, S, B, A, P, T, Q) -> dict:
    """Terms ``O - S``, ``S - B``, ``B - A``, ``A - P``, ``P - T``, ``T - Q``; their sum is the gap ``O - Q`` identically."""
    t = dict(zip(TERMS, (O - S, S - B, B - A, A - P, P - T, T - Q), strict=True))
    gap = O - Q
    ref = abs(Q)
    closure = t["t0_coupled_vs_static"] + t["t3_static_vs_openfast_profile"] + t["t4_read_definition"] + t["t5_dt_vs_q0"]
    structure_u, loads_u = t["t0_coupled_vs_static"] + t["t1_structure"], B - Q
    return {"inputs_m": {"O": O, "S": S, "B": B, "A": A, "P": P, "T": T, "Q": Q}, "gap": gap, "gap_pct_of_ref": gap / ref * 100.0,
            "terms_m": t, "terms_pct_of_ref": {k: v / ref * 100.0 for k, v in t.items()},
            "arithmetic_check_m": gap - sum(t.values()),
            "closure_residual_m": closure, "closure_residual_pct_of_ref": closure / ref * 100.0,
            "user_form_m": {"structure": structure_u, "loads": loads_u, "residual": gap - structure_u - loads_u},
            "reading": closure_reading(closure, Q)}


def closure_reading(residual: float, ref: float) -> str:
    """The pre-set reading: |residual| <= 1 % of |ref| is bookkeeping, otherwise an unexplained share of the stated size."""
    if abs(residual) <= LIMIT * abs(ref):
        return "bookkeeping"
    return f"unexplained share of {residual:+.4f} m ({residual / abs(ref) * 100.0:+.2f} % of the reference, limit {LIMIT * 100:.0f} %)"


def l77_ratios(S: float, B: float, S_ad: float) -> dict:
    """The L77 / L124 definitions: structure = shell / BeamDyn nl at our loads - 1; load = the SAME shell, our loads over AeroDyn loads, - 1 (not additive terms of the telescope)."""
    return {"structure_pct": (S / B - 1.0) * 100.0, "load_pct": (S / S_ad - 1.0) * 100.0}


def structure_split(S: float, B_lin: float, B_nl: float) -> dict:
    """Structure share ``S - B_nl`` as the linear part ``S - B_lin`` plus the BeamDyn geometric nonlinearity ``B_lin - B_nl`` (the shell has none)."""
    return {"linear": S - B_lin, "nonlinear": B_lin - B_nl, "total": S - B_nl}


def of_profile_read(z_qp, edge, zq: float = Z_TIP) -> float:
    """OpenFAST BeamDyn edge profile at z ``zq``: the BeamDyn read of ``l5tw_t5d_core.extrapolate_to`` (linear continuation of the last two points past the last)."""
    z, v = np.asarray(z_qp, float), np.asarray(edge, float)
    if zq <= z[-1]:
        return float(np.interp(zq, z, v))
    return float(v[-1] + (zq - z[-1]) * (v[-1] - v[-2]) / (z[-1] - z[-2]))


def _need(d: dict, *path):
    cur = d
    for k in path:
        if not isinstance(cur, dict) or k not in cur:
            raise SystemExit(f"missing key {'/'.join(path)} (stopped at {k!r})")
        cur = cur[k]
    return cur


def read_cross(doc: dict) -> dict:
    """The five numbers of a T5f cross-application json (coned shell and BeamDyn up 4)."""
    return {"S": _need(doc, "shell", "cone-4_ours", "tip_edge"), "B_nl": _need(doc, "bd", "up4_ours_nl", "tip_edge"), "B_lin": _need(doc, "bd", "up4_ours_lin", "tip_edge"),
            "A": _need(doc, "bd", "up4_ad_nl", "tip_edge"), "S_ad": _need(doc, "shell", "cone-4_ad", "tip_edge")}


def of_read_from_run(run_out: Path) -> dict:
    """``{z_qp, edge, tip}`` of an OpenFAST run (last whole revolution means), through the T5d reader."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import l5tw_t5d_defs as D  # noqa: PLC0415

    m = D.of_means(Path(run_out))
    return {"z_qp": m["z_qp"], "edge": m["bd"]["edge"], "tip": m["tip"]["TDyr"]}


def chain(label: str, O: float, cross: dict, of_read: dict, Q: float) -> dict:
    c = read_cross(cross)
    P, T = of_profile_read(of_read["z_qp"], of_read["edge"]), float(of_read["tip"])
    out = telescope(O=O, S=c["S"], B=c["B_nl"], A=c["A"], P=P, T=T, Q=Q)
    out["label"] = label
    out["l77_ratios"] = l77_ratios(c["S"], c["B_nl"], c["S_ad"])
    out["structure_split_m"] = structure_split(c["S"], c["B_lin"], c["B_nl"])
    out["shell_under_ad_loads_m"] = c["S_ad"]
    return out


def render_md(doc: dict) -> str:
    lines = ["# T52 H-E1a: closed decomposition of the tip-edge gap (m; % of |q0|; positive = our magnitude smaller)", ""]
    for key in ("t51", "stored"):
        if key not in doc:
            continue
        d = doc[key]
        lines += [f"## {d['label']}", "", "inputs (m): " + ", ".join(f"{k} {v:+.5f}" for k, v in d["inputs_m"].items()), "",
                  "| term | m | % of ref |", "|---|---|---|"]
        lines += [f"| {k} | {v:+.5f} | {d['terms_pct_of_ref'][k]:+.3f} |" for k, v in d["terms_m"].items()]
        lines += [f"| gap G = O - Q | {d['gap']:+.5f} | {d['gap_pct_of_ref']:+.3f} |",
                  f"| closure residual R = t0 + t3 + t4 + t5 | {d['closure_residual_m']:+.5f} | {d['closure_residual_pct_of_ref']:+.3f} |", "",
                  f"reading (pre-set): {d['reading']}", f"arithmetic check (G - sum of terms): {d['arithmetic_check_m']:.2e} m", "",
                  "user three-term form (m): " + ", ".join(f"{k} {v:+.5f}" for k, v in d["user_form_m"].items()),
                  "structure split (m): " + ", ".join(f"{k} {v:+.5f}" for k, v in d["structure_split_m"].items()),
                  "L77 ratio definitions (%): " + ", ".join(f"{k} {v:+.3f}" for k, v in d["l77_ratios"].items()), ""]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cross", type=Path, required=True)
    ap.add_argument("--coupled-table", type=Path, required=True, help="T51 table.json (row 'tip edge m, axis read z 117', column new)")
    ap.add_argument("--refs", type=Path, required=True, help="logs/l5_twoway/t44/dt_refs5.json")
    ap.add_argument("--of-run", type=Path, default=None, help="OpenFAST run.out whose AeroDyn loads fed the cross-application")
    ap.add_argument("--of-read", type=Path, default=None, help="json {z_qp, edge, tip} instead of --of-run (tests)")
    ap.add_argument("--stored-cross", type=Path, default=None, help="cross json of the stored run 11780239 (provenance chain)")
    ap.add_argument("--stored-of-run", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True, help="prefix of the .json and .md products")
    a = ap.parse_args(argv)
    if (a.of_run is None) == (a.of_read is None):
        raise SystemExit("give exactly one of --of-run / --of-read")
    refs = json.loads(a.refs.read_text())
    Q = float(_need(refs, "table", REF_KEY, "richardson", "q0_last"))
    rows = {r["name"]: r for r in json.loads(a.coupled_table.read_text())["rows"]}
    O = float(_need(rows, EDGE_ROW, "new"))
    of_read = json.loads(a.of_read.read_text()) if a.of_read else of_read_from_run(a.of_run)
    doc = {"definition": "tip edge, BeamDyn frame, axis read z 117; gap = ours - q0", "q0_source": str(a.refs), "ours_source": f"{a.coupled_table} row {EDGE_ROW!r} column new",
           "t51": chain(f"T51 run 11786724 (N20, edge channel on): AeroDyn loads and OpenFAST profile / tip node from {a.of_run or a.of_read}, reference q0", O, json.loads(a.cross.read_text()), of_read, Q)}
    if a.stored_cross is not None:
        if a.stored_of_run is None:
            raise SystemExit("--stored-cross needs --stored-of-run")
        sread = of_read_from_run(a.stored_of_run)
        O_s = float(_need(refs, "table", REF_KEY, "ours"))
        doc["stored"] = chain(f"stored run 11780239 (N20): AeroDyn loads and OpenFAST from {a.stored_of_run}, reference q0 (t5 carries that run's DT artefact)", O_s, json.loads(a.stored_cross.read_text()), sread, Q)
        doc["stored"]["openfast_tip_dt001_source"] = str(a.stored_of_run)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1) + "\n")
    a.out.with_suffix(".md").write_text(render_md(doc))
    print(render_md(doc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
