"""L5 T76 (logs/l5_twoway/t76/README.md 2-3): the BeamDyn side of the flap-stiffness reconciliation, a SLURM job (needs the BeamDyn driver of the conda env ``openfast`` and the nodal load fields of ``tools/l5tw_t76_shell.py``).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t76_bd.py run --fields-dir $SCRATCH/l5_twoway/t76/m5 --work $SCRATCH/l5_twoway/t76/bd --out logs/l5_twoway/t76/bd_m5.json

The recipe is T53's / T68's unchanged (``tools/l5tw_t53_bd.py``: root coned up 4 deg, the nodal field binned onto 0.5 m point-load rows by ``bin_rows``, linear = load scale 0.01), with two blades (the SONATA blade of L5 and the
official DECK blade of L3's S-1 / S-2) and two states (rotating 7.56 rpm and parked, omega 0).  Per (blade, state, load case) the job stores the INCREMENT ``(loaded - base) / scale`` of flap, edge, axial and ``RDzr`` at the
quadrature points, and the no-load base of every (blade, state).  The REPRODUCTION GATE (G-R R2) runs first: SONATA, rotating, the run's mean loads (``c``): the total tip flap ``base + increment`` equals L180's stored
``BDlin`` to 1e-6; on a failure nothing else runs (exit 4).  G-A3 / G-A3b (T68's own functions) are evaluated on every nodal field.  Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t76_core as CORE  # noqa: E402

LIN_SCALE = 0.01
STORED_BD_READ = REPO / "logs/l5_twoway/t68/bd_read.json"
FIELD_C = REPO / "logs/l5_twoway/t64/long/means.npz"
BLADES = ("sonata", "deck")


def increment(base, loaded, scale: float) -> np.ndarray:
    """The response per unit load of a linear run at load ``scale``: ``(loaded - base) / scale``."""
    return (np.asarray(loaded, float) - np.asarray(base, float)) / float(scale)


def stored_bd_lin_tip() -> float:
    """L180's stored BeamDyn linear TOTAL tip flap (``bd_read.json`` rows['tip flap'].values.BDlin)."""
    return float(json.load(open(STORED_BD_READ))["rows"]["tip flap"]["values"]["BDlin"])


def bd_run(h: dict, B, work: Path, name: str, rows, omega: float, blade: str) -> dict:
    """``l5tw_t53_bd.bd_run_full`` with the blade (``sonata`` = the SONATA properties spliced into the deck, ``deck`` = the official deck as converted) and the rotor speed ``omega`` [rad/s] as arguments."""
    bp, tp, L7C, T2 = h["bp"], h["tp"], h["L7C"], h["T2"]
    import diagnose_radii_beamdyn as dmr

    L7C.CFG["up"] = B.UP
    old = tp.write_driver
    tp.write_driver = L7C._coned_write_driver
    try:
        tp.HUB_RADIUS = B.HUB
        ctx = {"work": Path(work), "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": T2._SonataDeck(dmr, h["sonata_text"]) if blade == "sonata" else dmr, "hashes": {}}
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=omega, rows=rows)
    finally:
        tp.write_driver = old
    td, rd = tp.node_fields(names, tp.pick_row(data, True), len(deck.eta))
    return {"z": deck.qp[:, 2].copy(), "td": td, "rd": rd, "tangent": np.asarray(deck.tangent, float).copy(), "sha256": ctx["hashes"][name]}


def state_arrays(B, run: dict) -> dict:
    """flap, edge, axial translations and ``RDzr`` [deg] at the quadrature points of one run."""
    d = B.angles(run)
    return {"flap": np.asarray(d["flap"], float), "edge": np.asarray(d["edge"], float), "axial": np.asarray(run["td"][:, 2], float), "rdzr": np.asarray(d["rdzr"], float)}


def cmd_run(a) -> int:
    import l5tw_t53_bd as B
    import l5tw_t68_bd as T68

    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    h = B.harness()
    a.work.mkdir(parents=True, exist_ok=True)
    fields = {"c": FIELD_C, "a": a.fields_dir / "loadcase_a.npz", "b": a.fields_dir / "loadcase_b.npz"}
    for k, p in fields.items():
        if not p.exists():
            raise SystemExit(f"load field {k}: {p} is missing (run tools/l5tw_t76_shell.py first)")
        B.MEANS[f"t76{k}"] = p
    doc: dict = {"config": {"deck_dir": str(h["bp"].DECK_DIR), "beamdyn": h["bp"].BEAMDYN, "sonata": str(B.SONATA), "up_deg": B.UP, "omega_rad_s": B.OMEGA, "lin_scale": LIN_SCALE, "fields": {k: str(v) for k, v in fields.items()}},
                 "gates": {}, "base": {}, "cases": {}, "z": None}

    def save():
        doc["elapsed_s"] = time.time() - t0
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")

    rows = {k: B.load_rows(h, f"t76{k}") for k in fields}
    kp = h["kp_bd"]
    for k in fields:
        doc["gates"][f"G-A3 {k}"] = T68.load_identity_of_field(B, h, f"t76{k}")
        doc["gates"][f"G-A3b {k}"] = T68.rows_identity_of_field(B, h["bp"], kp, f"t76{k}")
        log(f"G-A3 {k}: {doc['gates'][f'G-A3 {k}']['pass']}  G-A3b {k}: {doc['gates'][f'G-A3b {k}']['pass']}")
    states = (("rot", B.OMEGA), ("parked", 0.0))

    def one(blade: str, state: str, omega: float, case: str) -> dict:
        key = (blade, state)
        if key not in cache:
            run0 = bd_run(h, B, a.work, f"{blade}_{state}_noload", None, omega, blade)
            cache[key] = (run0, state_arrays(B, run0))
            doc["z"] = run0["z"].tolist()
            doc["base"].setdefault(blade, {})[state] = {k: v.tolist() for k, v in cache[key][1].items()}
        base = cache[key][1]
        r = rows[case].copy()
        r[:, 1:] *= LIN_SCALE
        run = bd_run(h, B, a.work, f"{blade}_{state}_{case}", r, omega, blade)
        if not np.array_equal(run["z"], cache[key][0]["z"]):
            raise RuntimeError("quadrature points differ between runs")
        arr = state_arrays(B, run)
        inc = {k: increment(base[k], arr[k], LIN_SCALE) for k in base}
        rec = {"inc": {k: v.tolist() for k, v in inc.items()}, "tip_flap_inc": float(inc["flap"][-1]), "tip_flap_total": float(base["flap"][-1] + inc["flap"][-1]), "z_tip": float(run["z"][-1]), "sha256": run["sha256"]}
        doc["cases"].setdefault(blade, {}).setdefault(state, {})[case] = rec
        return rec

    cache: dict = {}
    first = one("sonata", "rot", B.OMEGA, "c")
    stored = stored_bd_lin_tip()
    doc["gates"]["G-R R2 BeamDyn SONATA rotating linear total tip flap vs L180"] = CORE.repro_gate(first["tip_flap_total"], stored)
    log(f"G-R R2: {first['tip_flap_total']:.9f} vs stored {stored:.9f}: {doc['gates']['G-R R2 BeamDyn SONATA rotating linear total tip flap vs L180']}")
    save()
    gate_ids = [k for k in doc["gates"] if k.startswith("G-A3")]
    if not (doc["gates"]["G-R R2 BeamDyn SONATA rotating linear total tip flap vs L180"]["pass"] and all(doc["gates"][k]["pass"] for k in gate_ids)):
        log("A GATE FAILED (G-R R2 or G-A3): nothing else is run")
        return 4
    for blade in BLADES:
        for state, omega in states:
            for case in ("a", "b", "c"):
                if (blade, state, case) == ("sonata", "rot", "c"):
                    continue
                rec = one(blade, state, omega, case)
                log(f"{blade} {state} {case}: tip flap increment {rec['tip_flap_inc']:.6f}")
            save()
    log("done")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="BeamDyn linear, deck and SONATA, parked and rotating, three load cases (a job)")
    r.add_argument("--fields-dir", type=Path, required=True)
    r.add_argument("--work", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_run(a)


if __name__ == "__main__":
    sys.exit(main())
