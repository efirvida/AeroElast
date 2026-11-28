"""P7c S37 (a), full-code cross-check: the L5 OpenFAST flexible deck (BeamDyn) with ElastoDyn PreCone -4 and 0.

Independent arbiter for ``tools/l7c_cone_beamdyn.py``: same generator (``tools/l5_twoway_openfast_deck.py``: 10.59 m/s
uniform, 7.56 rpm fixed, pitch 0, tilt -6, gravity off, tower off, UA_Mod 3), run twice with PreCone = -4 (deck) and 0.
Two flavours per cone: ``noaero`` (CompAero 0, centrifugal only: the BeamDyn driver no-load case) and ``aero`` (the rated
run: the aerodynamic load follows the cone, so this is the whole step-5 effect, not the structural one alone).

``--run`` runs OpenFAST (login node: about 100 CPU-s per aero deck once stable, L9 of thesis-validation-plan); without it the
decks are only written.  Means are over the last 3 whole revolutions.  Output: JSON under ``logs/l3v2/p7c/``.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5_twoway_openfast_deck as dk  # noqa: E402
import l7c_loads as L  # noqa: E402

OPENFAST = dk.DEFAULT_OPENFAST
ENV_LIB = OPENFAST.parent.parent / "lib"
CHANNELS = ["Time", "RotSpeed", "RotThrust", "RotTorq", "RotPwr", "B1TipTDxr", "B1TipTDyr", "B1TipTDzr", "B1TipRDzr", "B1RootFxr",
            "B1RootFyr", "B1RootFzr", "B1RootMxr", "B1RootMyr", "B1RootMzr"]


def wm_angle_deg(c):
    return float(np.rad2deg(4.0 * np.arctan(c / 4.0)))


def make_variant(out: Path, name: str, precone: float, aero: bool, tmax: float):
    """Copy ``out/flex`` to ``out/<name>`` with ElastoDyn PreCone(1..3) = ``precone`` and CompAero on/off."""
    src, dst = out / "flex", out / name
    dst.mkdir(parents=True, exist_ok=True)
    for f in dk.DECK_FILES:
        (dst / f).write_text((src / f).read_text())
    ed = (dst / "ElastoDyn.dat").read_text()
    for k in ("PreCone(1)", "PreCone(2)", "PreCone(3)"):
        ed = dk.set_key(ed, k, f"{precone}")
    (dst / "ElastoDyn.dat").write_text(ed)
    fst = (dst / "run.fst").read_text()
    fst = dk.set_key(fst, "CompAero", "2" if aero else "0")
    fst = dk.set_key(fst, "TMax", f"{tmax}")
    (dst / "run.fst").write_text(fst)
    return dst


def run_deck(d: Path):
    env = dict(os.environ, LD_LIBRARY_PATH=f"{ENV_LIB}:{os.environ.get('LD_LIBRARY_PATH', '')}")
    t0 = time.time()
    p = subprocess.run([str(OPENFAST), "run.fst"], cwd=d, capture_output=True, text=True, env=env)
    (d / "run.log").write_text(p.stdout + p.stderr)
    if p.returncode != 0 or not (d / "run.out").exists():
        raise RuntimeError(f"openfast failed in {d}: {(p.stdout + p.stderr)[-1500:]}")
    return time.time() - t0


def summarize(d: Path, tmax: float):
    df = L.read_out_columns(d / "run.out", CHANNELS)
    w = (df.Time >= tmax - 3 * L.T_REV) & (df.Time <= tmax)
    m = {c: float(df[c][w].mean()) for c in CHANNELS[1:]}
    last, prev = (df.Time >= tmax - L.T_REV), (df.Time >= tmax - 2 * L.T_REV) & (df.Time < tmax - L.T_REV)
    drift = {c: float(df[c][last].mean() / df[c][prev].mean() - 1.0) if df[c][prev].mean() else None for c in ("RotThrust", "B1TipTDxr", "B1TipRDzr")}
    return {"means_last_3_revs": m, "tip_flap_m": m["B1TipTDxr"], "tip_edge_m": -m["B1TipTDyr"], "tip_twist_deg": wm_angle_deg(m["B1TipRDzr"]),
            "root_flap_moment_MNm": m["B1RootMyr"] / 1e6, "RotThrust_kN": m["RotThrust"], "RotTorq_kNm": m["RotTorq"], "RotPwr_kW": m["RotPwr"],
            "std_RotThrust_kN": float(df["RotThrust"][w].std()), "drift_last_vs_prev_rev": drift}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True, help="deck directory (outside the repository)")
    ap.add_argument("--json", type=Path, default=L.REPO / "logs/l3v2/p7c/cone_openfast.json")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--summarize", action="store_true", help="summarise existing run.out files (no OpenFAST run, decks regenerated only if --run)")
    ap.add_argument("--tmax-aero", type=float, default=60.0)
    ap.add_argument("--tmax-noaero", type=float, default=30.0)
    a = ap.parse_args()

    if a.run or not a.summarize:
        subprocess.run([sys.executable, str(Path(dk.__file__)), "--out", str(a.out), "--tmax", str(a.tmax_aero)], check=True)
    cases = {}
    for flav, aero, tmax in (("noaero", False, a.tmax_noaero), ("aero", True, a.tmax_aero)):
        for cone in (-4.0, 0.0):
            name = f"{flav}_pc{cone:g}"
            cases[name] = (make_variant(a.out, name, cone, aero, tmax) if not a.summarize else a.out / name, tmax)
    doc = {"precone_deg": {"deck": -4.0}, "openfast": str(OPENFAST), "T_rev_s": L.T_REV, "runs": {}}
    if a.run or a.summarize:
        for name, (d, tmax) in cases.items():
            dt = run_deck(d) if a.run else None
            doc["runs"][name] = {**summarize(d, tmax), "wall_s": dt, "tmax_s": tmax, "sha256_fst": dk.sha256(d / "run.fst"), "sha256_ed": dk.sha256(d / "ElastoDyn.dat")}
            print(name, json.dumps({k: v for k, v in doc["runs"][name].items() if k != "means_last_3_revs"}), flush=True)
        for flav in ("noaero", "aero"):
            c4, c0 = doc["runs"][f"{flav}_pc-4"], doc["runs"][f"{flav}_pc0"]
            doc[f"{flav}_cone_effect_pc-4_minus_pc0"] = {k: {"pc-4": c4[k], "pc0": c0[k], "diff": c4[k] - c0[k], "rel": (c4[k] - c0[k]) / c0[k]} for k in
                                                         ("tip_flap_m", "tip_edge_m", "tip_twist_deg", "root_flap_moment_MNm", "RotThrust_kN", "RotTorq_kNm", "RotPwr_kW")}
        a.json.parent.mkdir(parents=True, exist_ok=True)
        a.json.write_text(json.dumps(doc, indent=1) + "\n")
        for k in ("noaero_cone_effect_pc-4_minus_pc0", "aero_cone_effect_pc-4_minus_pc0"):
            print(k, json.dumps(doc[k], indent=1))


if __name__ == "__main__":
    main()
