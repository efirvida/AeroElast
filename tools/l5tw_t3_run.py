"""L5 two-way T3 / S3: OpenFAST two-way decks with the SONATA BeamDyn blade, and the means over the settled revolution (as thesis plan L9).

``decks``: under ``<work>`` (default ``$SCRATCH/l5_twoway/t3``) writes ``common/`` (copy of the L9 common deck files, untouched) and ``flex/`` ``rigid/``, the L9 decks of
``tools/l5_twoway_openfast_deck.py`` (UA_Mod 3, DBEMT 0, tower and wake off, 10.59 m/s, 7.56 rpm, DT 0.01, 60 s) with ONLY the BeamDyn blade file replaced by the SONATA blade
(``tools/l5tw_t3_blade.py``); ``rigid`` has that stiffness x ``--rigid-scale`` (1e3, mass unchanged), the same construction as the deck twin.

``means``: for each given run (``label=<run.out>``) the mean and std of the last whole revolution and of the previous one (T_rev = 60 / 7.56 s, ending at the last output
time), channels RtAeroPwr, RtAeroFxh (thrust), RtAeroMxh (LSS torque), B1TipTDxr (tip flap), B1TipTDyr (tip edge), B1TipRDzr (tip rotation, WM parameter; angle = 4 atan(c/4)), plus
the drift last/prev revolution and the Welch-free stability indicator (std of the last revolution / mean).

    python tools/l5tw_t3_run.py decks [--work DIR] [--rigid-scale 1e3]
    python tools/l5tw_t3_run.py means <out.json> label=<run.out> [label=<run.out> ...]
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
L9 = SCRATCH / "l5_twoway" / "openfast"  # the L9 decks (flex, rigid, common)
T_REV = 60.0 / D.RPM_RATED
CHANNELS = ["RtAeroPwr", "RtAeroFxh", "RtAeroMxh", "B1TipTDxr", "B1TipTDyr", "B1TipRDzr"]


def decks(work: Path, blade: Path, rigid_scale: float) -> None:
    shutil.copytree(L9 / "common", work / "common", dirs_exist_ok=True)
    for flavour in ("flex", "rigid"):
        d = work / flavour
        d.mkdir(parents=True, exist_ok=True)
        for f in ("run.fst", "ElastoDyn.dat", "AeroDyn15.dat", "BeamDyn.dat"):
            shutil.copy2(L9 / flavour / f, d / f)
        text = blade.read_text()
        if flavour == "rigid":
            text = D.scale_bd_stiffness(text, rigid_scale)
        (d / "IEA-15-240-RWT_BeamDyn_blade.dat").write_text(text)
    man = {"blade": str(blade), "blade_sha256": D.sha256(blade), "rigid_scale": rigid_scale, "base_decks": str(L9),
           "generated": {f"{fl}/{f.name}": D.sha256(f) for fl in ("flex", "rigid") for f in sorted((work / fl).glob("*.dat")) + [work / fl / "run.fst"]}}
    (work / "manifest.json").write_text(json.dumps(man, indent=1, sort_keys=True))
    print(f"decks under {work}")


def read_out(path: Path):
    with open(path) as fh:
        lines = fh.readlines()
    ih = next(i for i, ln in enumerate(lines) if ln.startswith("Time"))
    names = lines[ih].split()
    data = np.array([[float(v) for v in ln.split()] for ln in lines[ih + 2 :] if ln.strip()])
    return names, data


def wm_deg(c: float) -> float:
    return float(np.degrees(4.0 * np.arctan(c / 4.0)))


def rev_stats(names, data, t_end: float, t_rev: float = T_REV) -> dict:
    t = data[:, 0]
    col = {n: i for i, n in enumerate(names)}
    out = {}
    for tag, (t0, t1) in {"last": (t_end - t_rev, t_end), "prev": (t_end - 2 * t_rev, t_end - t_rev)}.items():
        m = (t > t0 + 1e-9) & (t <= t1 + 1e-9)
        out[tag] = {ch: [float(data[m, col[ch]].mean()), float(data[m, col[ch]].std())] for ch in CHANNELS} | {"n": int(m.sum()), "t0": float(t0), "t1": float(t1)}
    return out


def summarize(path: Path) -> dict:
    names, data = read_out(path)
    t_end = float(data[-1, 0])
    s = rev_stats(names, data, t_end)
    last, prev = s["last"], s["prev"]
    s["drift_last_over_prev_pct"] = {ch: 100.0 * (last[ch][0] - prev[ch][0]) / prev[ch][0] if prev[ch][0] != 0 else None for ch in CHANNELS}
    s["rel_std_last_pct"] = {ch: 100.0 * last[ch][1] / abs(last[ch][0]) if last[ch][0] != 0 else None for ch in CHANNELS}
    s["tip_rotation_deg_last"] = wm_deg(last["B1TipRDzr"][0])
    s["t_end"] = t_end
    # settling indicator: power std over the whole 10-s windows of the run, to flag the L7-L8 torsion-flap limit cycle
    t = data[:, 0]
    p = data[:, names.index("RtAeroPwr")]
    s["power_window_std_MW"] = {f"{a}-{a + 10}": float(p[(t > a) & (t <= a + 10)].std() / 1e6) for a in range(0, int(t_end), 10)}
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    pd = sub.add_parser("decks")
    pd.add_argument("--work", type=Path, default=SCRATCH / "l5_twoway" / "t3")
    pd.add_argument("--blade", type=Path, default=REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat")
    pd.add_argument("--rigid-scale", type=float, default=1.0e3)
    pm = sub.add_parser("means")
    pm.add_argument("out", type=Path)
    pm.add_argument("runs", nargs="+")
    a = ap.parse_args()
    if a.cmd == "decks":
        decks(a.work, a.blade, a.rigid_scale)
    else:
        res = {}
        for item in a.runs:
            label, path = item.split("=", 1)
            res[label] = summarize(Path(path))
            res[label]["source"] = path
        a.out.write_text(json.dumps(res, indent=1) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
