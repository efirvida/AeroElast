"""Mean axial movement of the blade tip over the last revolution: current coupled runs and their OpenFAST reference.  scripts/aeroenv.sh python logs/tip_axial/read.py
The solver writes the displacement in fixed axes, so the rotation (about y, angle omega t) is undone first; a constant result (small sd) proves the reading."""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path[:0] = ["tools"]
import l5tw_t114_trigaux_stepa as S
B = Path(os.environ["SCRATCH"]) / "l5_twoway"; W = 7.56 * 2 * np.pi / 60; out = {}
for name, d, cone in (("N20", "t126/cut_n20-11800099", 4.0), ("N30", "t126/cut_n30-11800097", 4.0)):
    a = np.genfromtxt(B / d / "precice-Solid-watchpoint-tip.log", skip_header=1); a = a[a[:, 0] > a[-1, 0] - 2 * np.pi / W]
    c, s, e = np.cos(W * a[:, 0]), np.sin(W * a[:, 0]), np.radians(cone)
    edge, z = c * a[:, 7] - s * a[:, 9], s * a[:, 7] + c * a[:, 9]
    ax = z * np.cos(e) - a[:, 8] * np.sin(e)
    out[name] = {"run": d, "point_m": a[0, 1:4].tolist(), "axial_m": float(ax.mean()), "axial_sd_m": float(ax.std()), "flap_m": float((a[:, 8] * np.cos(e) + z * np.sin(e)).mean())}
t, ch, _ = S.read_out(B / "t92/runs/flex_dt00125/flex/run.out", ["B1TipTDxr", "B1TipTDzr"])
out["OpenFAST"] = {"run": "t92/runs/flex_dt00125", "axial_m": float(S.window_mean(t, ch["B1TipTDzr"], float(t[-1]) - 60 / 7.56, float(t[-1]))), "flap_m": float(S.window_mean(t, ch["B1TipTDxr"], float(t[-1]) - 60 / 7.56, float(t[-1])))}
Path("logs/tip_axial/result.json").write_text(json.dumps(out, indent=1) + "\n"); print(json.dumps(out, indent=1))
