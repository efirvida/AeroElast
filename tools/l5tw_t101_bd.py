"""L5 two-way T101 (pre-set ``logs/l5_twoway/t101/README.md`` sections 3, 4; hashed addendum 1 before the job): BeamDyn standalone on the style-0R blade.

* ``fields``: the T68 chain (SONATA 0R blade spliced into the converted deck, root coned 4 deg, q0's discretisation = T82's V0) on the N20 loads (field t64, run 11790528: the CONTROL, it must
  reproduce ``logs/l5_twoway/t92/bd_R.json``) and on the N30 loads (``logs/l5_twoway/t69/long/means.npz``, run 11791945), each with the rotor at 7.56 rpm and with the rotor speed 0 (the preload off, the cone
  kept): base, linear (scale 0.01) and nonlinear totals at r/R 0.6 / 0.8 / 0.95.  The preload effect of BeamDyn's own tangent is the difference of the load-induced linear twist with and without rotation.
* ``floor``: T82's discretisation variants on the 0R blade (``l5tw_t82_disc`` imported with the blade, the stored reference of its gate G-D2 and nothing else changed).

Existing tools are imported, never edited.  A job, ``scripts/slurm/l5_t101_bd.sbatch``; the pure parts are tested (``tools/tests/test_l5tw_t101_bd.py``).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
os.environ.setdefault("IEA15_DECK_DIR", str(REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"))  # read by l5_oneway_bd_parity at import
LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t101"
BLADE_0R = LOGS / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
BD_R = LOGS / "t92/bd_R.json"
FIELDS = {"n20": LOGS / "t64/long/means.npz", "n30": LOGS / "t69/long/means.npz"}
STATIONS = ("0.6", "0.8", "0.95")
CONTROL_TOL = 1.0e-6  # the G-A2 limit of T68 / G-D2 of T82
FLOOR_VARIANTS = ("V0", "O14", "O14R4", "R4", "R8", "G2", "G3", "G4")  # README 4, J2
PRESETS = (OUT / "README.md", OUT / "preset_sha256.txt")


# ---------------------------------------------------------------------------------------------------------------- pure parts
def terms(rec: dict) -> dict:
    """Per station: base twist, linear and nonlinear totals, the load-induced linear twist and ``nl_term = BDlin - BDnl`` (the T93 F-nl)."""
    out = {}
    for s in STATIONS:
        base, lin, nl = rec["base"][s]["rdzr"], rec["lin"][s]["rdzr"], rec["nl"][s]["rdzr"]
        out[s] = {"base": base, "BDlin": lin, "BDnl": nl, "lin_induced": lin - base, "nl_term": lin - nl}
    return out


def preload_effect(with_rotation: dict, without_rotation: dict) -> dict:
    """README J1': load-induced linear twist with the rotor at speed minus the one with the rotor stopped, per station."""
    a, b = terms(with_rotation), terms(without_rotation)
    return {s: a[s]["lin_induced"] - b[s]["lin_induced"] for s in STATIONS}


def mesh_delta(first: dict, second: dict) -> dict:
    """README section 3: every term of two field records, first minus second, per station."""
    a, b = terms(first), terms(second)
    return {s: {k: a[s][k] - b[s][k] for k in ("base", "BDlin", "BDnl", "nl_term")} for s in STATIONS}


def check_interval(value: float, lo: float, hi: float) -> dict:
    """A prediction written as a closed interval: hit iff ``lo <= value <= hi``; ``excess`` = the distance outside it (0 inside)."""
    excess = value - hi if value > hi else (value - lo if value < lo else 0.0)
    return {"value": value, "lo": lo, "hi": hi, "hit": bool(lo <= value <= hi), "excess": excess}


def control_ok(max_rel: float, tol: float = CONTROL_TOL) -> bool:
    return bool(max_rel <= tol)


@contextlib.contextmanager
def use_omega(value: float):
    """``l5tw_t53_bd.OMEGA`` (read by ``l5tw_t82_disc.run_state`` at every call) set to ``value`` inside the block."""
    import l5tw_t53_bd as B

    old = B.OMEGA
    B.OMEGA = value
    try:
        yield
    finally:
        B.OMEGA = old


@contextlib.contextmanager
def use_blade(path: Path):
    """``l5tw_t53_bd.SONATA`` (the blade file the chain splices into the deck) set to ``path`` inside the block."""
    import l5tw_t53_bd as B

    old = B.SONATA
    B.SONATA = Path(path)
    try:
        yield
    finally:
        B.SONATA = old


# ---------------------------------------------------------------------------------------------------------------- the BeamDyn runs
def check_preset() -> str:
    """The README and every addendum of T101 must match their hashes (exit 3 otherwise)."""
    pairs = [PRESETS] + [(p, OUT / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(OUT.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T101 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(PRESETS[0].read_bytes()).hexdigest()


def record(v, work: Path, rows) -> dict:
    """base, nonlinear (s = 1) and linear (s = 0.01) totals ``base + (loaded - base)/s`` of one variant at the three stations (T82 ``variant_record`` without its D3 gate; the base twist kept)."""
    import l5tw_t53_bd as B
    import l5tw_t53_core as C
    import l5tw_t82_disc as T82

    def prof(run):
        return {"flap": run["td"][:, 0], "edge": run["td"][:, 1], "rdzr": C.rdzr_deg(run["rd"]), "axial": run["td"][:, 2]}

    base = T82.run_state(v, work, None)
    bp = prof(base)
    out = {"variant": v.id, "z": base["z"].tolist(), "base": T82.station_values(v, base["z"], bp, base["kp"])}
    for kind, s in (("nl", 1.0), ("lin", T82.LIN_SCALE)):
        run = T82.run_state(v, work, rows if s == 1.0 else B.scaled(rows, s), f"{v.id}_{kind}")
        if run["n_nodes"] != base["n_nodes"] or not np.array_equal(run["z"], base["z"]):
            raise RuntimeError(f"{v.id}: node set differs between the base and the {kind} run")
        tot = B.total(bp, prof(run), s)
        out[kind] = T82.station_values(v, base["z"], tot, base["kp"])
        out[f"{kind}_tips"] = {"F1": float(tot["flap"][-1]), "E1": float(tot["edge"][-1])}
    return out


def control_against_stored(rec: dict) -> dict:
    """The N20 / 7.56 rpm record against the stored 0R run of T92 (``bd_R.json`` ``t64_all_nl`` / ``t64_all_lin`` stations), every station, every key, relative."""
    import l5tw_t68_bd as T68

    stored = json.loads(BD_R.read_text())["cases"]
    out = {}
    for kind in ("nl", "lin"):
        new = {s: {q: rec[kind][s][q] for q in ("rdzr", "flap", "edge", "axial")} for s in STATIONS}
        out[kind] = T68.station_gate(new, stored[f"t64_all_{kind}"]["stations"], ("rdzr", "flap", "edge", "axial"), CONTROL_TOL)
    out["max_rel"] = max(out["nl"]["max_rel"], out["lin"]["max_rel"])
    out["pass"] = control_ok(out["max_rel"])
    return out


def cmd_fields(a) -> int:
    import l5tw_t53_bd as B
    import l5tw_t68_bd as T68
    import l5tw_t82_disc as T82

    preset = check_preset()
    B.MEANS["t64"], B.MEANS["n30"] = T68.FIELD_T64, FIELDS["n30"]
    a.work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    doc: dict = {"preset_sha256": preset, "blade": str(BLADE_0R), "blade_sha256": hashlib.sha256(BLADE_0R.read_bytes()).hexdigest(), "fields": {k: str(v) for k, v in FIELDS.items()}, "omega_rated_rad_s": B.OMEGA, "records": {}}

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")

    v0 = T82.VARIANTS[0]
    with use_blade(BLADE_0R):
        h = B.harness()
        rows = {"n20": B.load_rows(h, "t64"), "n30": B.load_rows(h, "n30")}
        for field, omega, tag in (("n20", B.OMEGA, "w"), ("n30", B.OMEGA, "w"), ("n20", 0.0, "0"), ("n30", 0.0, "0")):
            with use_omega(omega):
                rec = record(v0, a.work / f"{field}_{tag}", rows[field])
            rec["omega_rad_s"], rec["field"] = omega, field
            doc["records"][f"{field}_{tag}"] = rec
            print(f"[{time.time() - t0:6.0f}s] {field} omega {omega:.4f}: BDlin W2 {rec['lin']['0.8']['rdzr']:+.5f} BDnl W2 {rec['nl']['0.8']['rdzr']:+.5f} W3 {rec['lin']['0.95']['rdzr']:+.5f} {rec['nl']['0.95']['rdzr']:+.5f}", flush=True)
            if (field, tag) == ("n20", "w"):
                doc["control"] = control_against_stored(rec)
                print("control against bd_R.json:", doc["control"]["pass"], doc["control"]["max_rel"], flush=True)
                save()
                if not doc["control"]["pass"]:
                    print("control failed: nothing else is run (README 4, stop rules)", flush=True)
                    return 3
            save()
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


def cmd_floor(a) -> int:
    """T82's ``run`` on the 0R blade: its gate G-D2 reads ``BD_T64`` (set to the stored 0R run), its blade is ``B.SONATA`` (set), the variants are the README's list."""
    import l5tw_t82_disc as T82

    check_preset()
    old = T82.BD_T64
    T82.BD_T64 = BD_R
    try:
        with use_blade(BLADE_0R):
            return T82.main(["run", "--work", str(a.work), "--out", str(a.out), "--variants", *FLOOR_VARIANTS])
    finally:
        T82.BD_T64 = old


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fields", help="N20 / N30 loads, rotor at speed / stopped (a job)")
    f.add_argument("--work", type=Path, required=True)
    f.add_argument("--out", type=Path, required=True)
    f.set_defaults(fn=cmd_fields)
    g = sub.add_parser("floor", help="T82 variants on the 0R blade (a job)")
    g.add_argument("--work", type=Path, required=True)
    g.add_argument("--out", type=Path, required=True)
    g.set_defaults(fn=cmd_floor)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
