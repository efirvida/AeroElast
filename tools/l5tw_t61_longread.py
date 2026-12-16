"""L5 T61 long-run read, the parts the T51 pipeline does not do (odd/tasks/l5-two-way.md S5 S11; README_run.md section 6): on the four-snapshot mean field of the T61 run (N20, ``bem.twist_estimator: box_skin``)

    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t61_longread.py --snap $SNAP --run <T61 run> --means logs/l5_twoway/t61/long/means.npz --out-dir logs/l5_twoway/t61/long

* proves that ``aeroelast`` is imported from ``--snap`` (prints ``aeroelast.__file__``, exit 5 otherwise: the working tree may carry another writer's uncommitted edits);
* every strip read of T53 (``tools/l5tw_t53_reads.py``: production ring ``skin_arc``, ``box`` with the webs, ``skin_between_arc`` = the ``box_skin`` definition) on that field -> ``reads_t61.json``;
* the participant of the run's case (``tools/l5tw_t61_onepass.py`` ``run``): ring and ``box_skin`` reads, the construction-time fallback strips, the run-time fallback counter on the mean field, gates against the
  T53 tool's reads of the same field, and the static one-pass BEM (information only) -> ``onepass_t61field.json``;
* the 0.95 R twist under each read against OpenFAST's artefact-free q0 and the stored DT 0.01 value -> ``twist095.json`` / ``twist095.md`` (the "as fed" value is the run's own per-window csv mean).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

Q0, STORED = -3.67061, -3.67158  # OpenFAST 0.95 R twist: artefact-free (T47) and the stored DT 0.01 value (T53 table.md header)
S5_TOL_PCT = 5.0


def error_pct(value: float, ref: float) -> float:
    """``100 (value - ref) / ref`` (both nose-down negative: a larger magnitude is positive), the sign of the stored tables and of L148."""
    return 100.0 * (value - ref) / ref


def colour(value: float, ref: float) -> str:
    return "PASS" if abs(error_pct(value, ref)) <= S5_TOL_PCT + 1e-12 else "RED"


def twist_rows(values: dict, q0: float = Q0, stored: float = STORED) -> list[dict]:
    """One row per read: value, gap [deg] and error [%] against q0 and against the stored reference, S5 colours (5 %)."""
    return [
        {
            "name": n, "value_deg": v, "gap_q0_deg": v - q0, "err_q0_pct": error_pct(v, q0), "colour_q0": colour(v, q0),
            "gap_stored_deg": v - stored, "err_stored_pct": error_pct(v, stored), "colour_stored": colour(v, stored),
        }
        for n, v in values.items()
    ]


def render(rows: list[dict]) -> str:
    L = ["# L5 T61 long run: the 0.95 R twist under each read against OpenFAST (mesh sense, deg, nose-down negative; S5 band 5 %)", "",
         f"OpenFAST: artefact-free q0 {Q0}, stored DT 0.01 {STORED}.", "",
         "| read | value | gap q0 | err q0 % | colour | gap stored | err stored % | colour |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['name']} | {r['value_deg']:.4f} | {r['gap_q0_deg']:+.4f} | {r['err_q0_pct']:+.2f} | {r['colour_q0']} | {r['gap_stored_deg']:+.4f} | {r['err_stored_pct']:+.2f} | {r['colour_stored']} |")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--snap", type=Path, required=True)
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    a = ap.parse_args(argv)
    import aeroelast

    print(f"IMPORT PROOF aeroelast {aeroelast.__file__}", flush=True)
    if not str(Path(aeroelast.__file__).resolve()).startswith(str(a.snap.resolve())):
        print("aeroelast is not imported from the snapshot: not reading")
        return 5
    import l5tw_t33_twist_diag as T33

    T33.use_snapshot(a.snap)
    import l5tw_t53_reads as R53
    import l5tw_t61_onepass as O

    T33.FIELDS["t61"] = ("n20", a.means)  # same mesh and node order as the N20 fields (T53 checked it for T51), own means
    R53.FIELD_TAGS["t61"] = "t61"
    a.out_dir.mkdir(parents=True, exist_ok=True)
    reads = R53.build("t61")
    (a.out_dir / "reads_t61.json").write_text(json.dumps(reads, indent=1) + "\n")
    st = reads["station"]
    values = {
        "production ring (skin_arc re-read on this field)": st["skin_arc"]["value"],
        "box_skin as fed (run csv, per-window mean)": reads["closure"]["csv_station_value"],
        "box_skin re-read on the mean field (skin_between_arc)": st["skin_between_arc"]["value"],
        "T53 box (webs, not coupled)": st["box"]["value"],
    }
    rows = twist_rows(values)
    (a.out_dir / "twist095.json").write_text(json.dumps({"q0": Q0, "stored": STORED, "rows": rows, "station_strips": {k: [v["strip_lo"], v["strip_hi"]] for k, v in st.items()}}, indent=1) + "\n")
    (a.out_dir / "twist095.md").write_text(render(rows))
    print(render(rows), flush=True)
    ns = argparse.Namespace(run=a.run, snap=a.snap, means=a.means, t53_reads=a.out_dir / "reads_t61.json", rigid_record=None)
    import l5tw_t43_region_swap as T43

    ns.rigid_record = T43.RECORD
    doc = O.run(ns)
    (a.out_dir / "onepass_t61field.json").write_text(json.dumps(doc, indent=1) + "\n")
    (a.out_dir / "onepass_t61field.md").write_text(O.render(doc))
    print(O.render(doc), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
