"""L5 two-way T120, POST HOC description (written after the pre-set's verdicts were seen; no verdict, no gate): what the ring residuals look like along the span, and how T119's strip spread splits into a smooth part and a
ring part.  Reads ``logs/l5_twoway/t120/{result.json,profiles.npz}``; writes ``posthoc.json``.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l5tw_t120_read.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t120 as D  # noqa: E402

HUB = D.T119.HUB


def correlation_length(z, r, step: float = 0.05, max_lag: float = 6.0) -> dict:
    """First lag [m] where the autocorrelation of ``r`` (resampled every ``step`` m) falls below 0.5, and its first zero crossing."""
    g = np.arange(z.min(), z.max(), step)
    q = np.interp(g, z, r)
    q = q - q.mean()
    ac = np.array([1.0] + [float(q[k:] @ q[:-k] / (q @ q)) for k in range(1, int(max_lag / step))])
    first = lambda lim: float(np.argmax(ac < lim) * step) if np.any(ac < lim) else float("nan")  # noqa: E731
    return {"half_m": first(0.5), "zero_m": first(0.0)}


def main() -> int:
    doc, p = json.loads((D.T120 / "result.json").read_text()), np.load(D.T120 / "profiles.npz")
    out: dict = {"label": "POST HOC, descriptive", "correlation_length": {}, "decomposition": {}, "same_z_profile_difference": {}}
    for n in D.T119.MESHES:
        z = p[f"{n}_z"] - HUB
        sel = (z >= D.ASSOC_Z[0]) & (z <= D.ASSOC_Z[1])
        out["correlation_length"][n] = {op: correlation_length(z[sel], p[f"{n}_{op}_residual"][sel]) for op in D.OPS}
    for key, c in doc["cells"].items():
        s, m = np.array(c["values"]["strip"]), np.array(c["values"]["smooth"])
        out["decomposition"][key] = {"d_strip": np.diff(s).tolist(), "d_smooth": np.diff(m).tolist(), "d_ring_residual": np.diff(s - m).tolist()}
    for op in D.OPS:
        for fr in (0.8, 0.95):
            c = D.T112.z_of_frac(fr)
            g = np.arange(c - D.W, c + D.W, 0.05)
            for fam, _k in D.FAMILIES.values():
                for a, b in zip(fam[:-1], fam[1:], strict=True):
                    d = np.interp(g, p[f"{b}_z"] - HUB, p[f"{b}_{op}_profile"]) - np.interp(g, p[f"{a}_z"] - HUB, p[f"{a}_{op}_profile"])
                    out["same_z_profile_difference"][f"{op}|{fr}|{a} -> {b}"] = {"mean_deg": float(d.mean()), "std_deg": float(d.std())}
    (D.T120 / "posthoc.json").write_text(json.dumps(out, indent=1) + "\n")
    for k in ("correlation_length", "same_z_profile_difference", "decomposition"):
        print(k)
        for a, b in out[k].items():
            print("  ", a, {x: (np.round(y, 4).tolist() if not isinstance(y, dict) else {i: round(j, 3) for i, j in y.items()}) for x, y in b.items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
