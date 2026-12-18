"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md 2.3): the per-row verdict of the re-diagnosis from the measured terms of B2 (profiles), B3 (instrument) and B5 (loads).

    scripts/aeroenv.sh python tools/l5tw_t68_verdicts.py --out logs/l5_twoway/t68

Terms (README 2.3: a term counts only if it is a measured, named cause of the row; a residual that is not a measured cause is reported beside it and is NOT a term):
* D1-D3: gap = ours - reference (nodal definition, replay V0); terms = ``deformation`` (V0 - V5: what feeding OpenFAST's deformation removes) and ``aero response`` (V5 - reference); gates = G-B3a / b / c of the set.
* W1-W3: gap = production ring read - OpenFAST RDzr at the station; term = ``read definition`` (ring - box_skin read); the remainder (box_skin - OpenFAST) is beside it; gate = G-B0a.
* F1 / E1: relative gap as a log ratio of the tip deflections; terms = ``loads`` (log of the root-moment ratio of the common-weight loads) and ``compliance`` (log of the load-normalised compliance ratio: structure,
  centrifugal and nonlinear terms together, NOT separated); gate = G-B0b.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t68_span as SP  # noqa: E402


def log_terms(deflection_ratio: float, moment_ratio: float) -> dict:
    """``ln(deflection ratio) = ln(moment ratio) + ln(compliance ratio)``: the relative gap of a tip deflection split into the load part and the load-normalised compliance part."""
    gap = math.log(deflection_ratio)
    loads = math.log(moment_ratio)
    return {"gap": gap, "loads": loads, "compliance": gap - loads}


def twist_terms(ring: float, box: float, ref: float) -> dict:
    """Gap of the production ring read to the reference, the read-definition term (ring - box_skin) and what remains of the gap under the box_skin read (box_skin - reference)."""
    return {"gap": ring - ref, "read definition": ring - box, "remainder": box - ref}


def _passed(gate) -> bool:
    return isinstance(gate, dict) and gate.get("pass") is True


def gates_b3(instrument: dict, sname: str) -> bool:
    """The guarding gates of the D rows of one OpenFAST set: G-B3a, G-B3c and every G-B3b gate of the set.  A gate that is missing (``None``, absent, without a ``pass`` field, or no G-B3b gate at all) does not pass: the rule
    says CAUSE MEASURED needs "a decomposition whose pipeline gates all passed" (README 2.3), and an unevaluated gate has not."""
    gates, b3b = instrument.get("gates", {}), instrument["sets"][sname].get("gates_B3b") or {}
    return bool(_passed(gates.get("G-B3a replay closure")) and _passed(gates.get("G-B3c rigid twin against T65")) and b3b and all(_passed(g) for g in b3b.values()))


def build(reading: dict, instrument: dict, profiles: dict, loads: dict) -> dict:
    out: dict = {"rows": {}}
    for sname, rows in reading.items():
        for k, r in rows.items():
            terms = {"deformation (V0 - V5)": r["ours"] - r["V5_all"], "aero response (V5 - reference)": r["V5_all"] - r["ref"]}
            v = SP.row_verdict(terms, r["gap"], gates_b3(instrument, sname))
            out["rows"][f"{k} / {sname}"] = {"gap_pp": r["gap"], "terms_pp": terms, "channel_effects_pp": r["singles"], **v}
    st = profiles["stations"]["twist"]
    ring, box = profiles["twist"]["ours"]["production ring (skin_arc)"], profiles["twist"]["ours"]["box_skin (skin_between_arc)"]
    for rid, x in (("W1", 0.6), ("W2", 0.8), ("W3", 0.95)):
        i = st.index(x)
        for sname in ("stored", "carrier_fo"):
            t = twist_terms(ring[i], box[i], profiles["twist"]["of"][sname][i])
            v = SP.row_verdict({"read definition (ring - box_skin)": t["read definition"]}, t["gap"], profiles["gate_B0a"]["pass"])
            out["rows"][f"{rid} / {sname}"] = {"gap_deg": t["gap"], "terms_deg": {"read definition (ring - box_skin)": t["read definition"]}, "remainder_deg": t["remainder"], **v}
    for rid, tag in (("F1", "flap"), ("E1", "edge")):
        for sname in ("stored", "carrier_fo"):
            m = loads["sets"][sname]["moments"][tag]
            t = log_terms(m["deflection_ratio"], m["moment_ratio"])
            v = SP.row_verdict({"compliance (load-normalised)": t["compliance"]}, t["gap"], bool(profiles["gate_B0b"]["flap (F1)" if tag == "flap" else "edge (E1)"]["pass"]))
            out["rows"][f"{rid} / {sname}"] = {"gap_log": t["gap"], "terms_log": {"loads": t["loads"], "compliance (load-normalised)": t["compliance"]}, "moment_ratio": m["moment_ratio"], "deflection_ratio": m["deflection_ratio"], **v}
    return out


def render(doc: dict) -> str:
    L = ["# L5 T68: per-row verdict classes (README 2.3) from the measured terms\n", "| row / OpenFAST set | gap | terms | best term | share | class | overshoot / cancellation (flag; the class is the pre-set rule's) |", "|---|---|---|---|---|---|---|"]
    for k, r in doc["rows"].items():
        gap = r.get("gap_pp", r.get("gap_deg", r.get("gap_log")))
        terms = r.get("terms_pp", r.get("terms_deg", r.get("terms_log")))
        L.append(f"| {k} | {gap:+.4f} | " + "; ".join(f"{n} {v:+.4f}" for n, v in terms.items()) + f" | {r['term']} | {r['share']:+.2f} | {r['class']} | {'OVERSHOOT: ' + r['overshoot_reason'] if r.get('overshoot') else '-'} |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    j = lambda n: json.load(open(a.out / n))  # noqa: E731
    doc = build(j("instrument_reading.json"), j("instrument_all.json"), j("profiles.json"), j("loads.json"))
    (a.out / "verdicts.json").write_text(json.dumps(doc, indent=1))
    (a.out / "verdicts.md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
