"""IEA Wind Task 47 benchmark, case V2.2: the flexible IEA 15 MW rotor in steady uniform wind (7.5 m/s, 5.33 rpm, pitch 0, no tilt, cone or yaw, prebend kept).

Source: Schepers et al. 2025, IEA Wind TCP Task 47 Final Technical Report Phase I, section 4.2 (doi 10.5281/zenodo.17897185, CC BY 4.0); summary paper Boorsma et al. 2026 (doi 10.1088/1742-6596/3224/4/042046).

    python tools/task47_v22.py digitise PDF    # curves of figures 4.8 and 4.9 -> logs/task47/digitised.json
    python tools/task47_v22.py decks           # OpenFAST: flexible, flexible with weight, rigid -> $SCRATCH/task47/<case>
    sbatch scripts/slurm/task47_openfast.sbatch
    python tools/task47_v22.py openfast        # reads them -> logs/task47/openfast.json

The report does not say whether weight was included, hence the case with it.
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
OUT, RUNS = REPO / "logs/task47", SCRATCH / "task47"
WIND, RPM = 7.5, 5.33
FLEX = SCRATCH / "l5_twoway/t114/table0r_flex"  # style 0R sections, the reference of the coupled comparison
RIGID = SCRATCH / "l5_twoway/t118/ref0r/table0r_rigid"  # the same with every stiffness x1000
CASES = {"flex": (FLEX, False), "flex_weight": (FLEX, True), "rigid": (RIGID, False)}

# figure: (page, image on the page, pixels and values of two horizontal grid lines, pixels and values of two vertical grid lines).  Major grid lines are 4 pixels wide.
FIGURES = {
    "torsion_deg": (35, 2, (696.5, -1.0), (1684.5, -3.0), (224.5, 0.0), (1962.5, 125.0)),
}


def set_key(text: str, key: str, value: str) -> str:
    new, n = re.subn(rf"(?m)^\s*\S+(\s+{re.escape(key)}\s)", lambda m: value + m.group(1), text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def decks() -> None:
    RUNS.mkdir(parents=True, exist_ok=True)
    if not (RUNS / "common").exists():  # tower, airfoils: shared by every deck of this model
        (RUNS / "common").symlink_to((FLEX.parent / "common").resolve())
    for name, (base, weight) in CASES.items():
        d = RUNS / name
        d.mkdir(parents=True, exist_ok=False)
        for f in ("AeroDyn15.dat", "BeamDyn.dat", "ElastoDyn.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "InflowFile.dat", "run.fst"):
            t = (base / f).read_text()
            if f == "ElastoDyn.dat":
                for k, v in {"RotSpeed": f"{RPM}", "ShftTilt": "0.0", "PreCone(1)": "0.0", "PreCone(2)": "0.0", "PreCone(3)": "0.0"}.items():
                    t = set_key(t, k, v)
            elif f == "InflowFile.dat":
                t = set_key(t, "HWindSpeed", f"{WIND}")
            elif f == "run.fst" and not weight:
                t = set_key(t, "Gravity", "0.0")
            (d / f).write_text(t)
        print(d)


def openfast() -> None:
    sys.path.insert(0, str(REPO / "tools"))
    import l5tw_t114_trigaux_stepa as S

    rec: dict = {"wind_m_s": WIND, "rpm": RPM, "cases": {}}
    nodes = [f"AB1N{k:03d}Theta" for k in range(1, 51)]
    for name in CASES:
        path = RUNS / name / "run.out"
        t, ch, units = S.read_out(path, [*S.BASE_CH, *nodes])
        q = S._quantities(ch, units, False)
        q.update({n: ch[n] for n in nodes})
        end, turn = float(t[-1]), 60.0 / RPM
        last = {k: S.window_mean(t, v, end - 2 * turn, end) for k, v in q.items()}
        prev = {k: S.window_mean(t, v, end - 4 * turn, end - 2 * turn) for k, v in q.items()}
        rec["cases"][name] = {"t_end": end, **{k: last[k] for k in q if not k.startswith("AB1N")}, "theta_deg": [last[n] for n in nodes],
                              "change_from_previous_two_turns": {k: last[k] - prev[k] for k in ("flap", "edge", "torsion", "thrust_N", "power_W")}}
    r = rec["cases"]["rigid"]
    for name in ("flex", "flex_weight"):
        c = rec["cases"][name]
        # AeroDyn's section angle in the rotor plane, positive nose-down as the pitch: elastic part = flexible - rigid, given nose-up positive
        c["elastic_twist_deg"] = [-(a - b) for a, b in zip(c["theta_deg"], r["theta_deg"], strict=True)]
        c["thrust_change_pct"], c["power_change_pct"] = 100 * (c["thrust_N"] / r["thrust_N"] - 1), 100 * (c["power_W"] / r["power_W"] - 1)
        print(name, {k: round(c[k], 4) for k in ("flap", "edge", "torsion", "thrust_change_pct", "power_change_pct")}, c["change_from_previous_two_turns"])
    (OUT / "openfast.json").write_text(json.dumps(rec, indent=1) + "\n")


def digitise(pdf: str) -> None:
    import fitz

    doc = fitz.open(pdf)
    page, k, (y0, v0), (y1, v1), (x0, r0), (x1, r1) = FIGURES["torsion_deg"]
    pix = fitz.Pixmap(doc, doc[page - 1].get_images()[k][0])
    a = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].astype(int)
    out = {"source": "Task 47 final report, figure 4.9 left", "reading_error_deg": 0.01, "deg_per_pixel": abs((v1 - v0) / (y1 - y0)), "stations": {}}
    for r in (40, 50, 60, 70, 80, 90, 100, 110, 115, 118, 120):
        c = int(round(x0 + (r - r0) * (x1 - x0) / (r1 - r0)))
        col = a[125:1790, c]
        ink = (col.max(1) - col.min(1) > 25) | (col.max(1) < 120)
        ys = np.where(ink)[0] + 125
        groups = np.split(ys, np.where(np.diff(ys) > 1)[0] + 1) if len(ys) else []
        rows = []
        for g in groups:
            v = v0 + (g.mean() - y0) * (v1 - v0) / (y1 - y0)
            rows.append([round(float(v), 3), len(g), a[int(g.mean()), c].tolist()])
        out["stations"][r] = rows
        print(r, rows)
    (OUT / "digitised.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    {"digitise": digitise, "decks": decks, "openfast": openfast}[sys.argv[1]](*sys.argv[2:])
