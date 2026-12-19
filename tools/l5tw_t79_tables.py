"""L5 T79 (logs/l5_twoway/t79/README.md section 2): the three stored section tables read in ONE definition.

``load`` reads a ``logs/l3v2`` table (26 stations, 6x6 K in the BeamDyn section frame).  ``edge`` / ``flap`` / ``torsion_raw`` are the diagonal entries about the reference axis (the definition of
``odd/tasks/l5-causal-study.md`` section J, primary); ``decompose`` is the reduction to EA, the elastic-centre offset, the principal bending values and the shear-centre GJ (secondary), the same
arithmetic as ``tools/l3v2_beamdyn.py::decompose`` (re-implemented here so that this tool stands alone; the test pins the two together).  Pure numpy: no aeroelast, no PETSc.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def load(path: str | Path) -> dict:
    d = json.loads(Path(path).read_text())
    d["K"] = [np.asarray(k, float) for k in d["K"]]
    d["M"] = [np.asarray(m, float) for m in d["M"]]
    return d


def edge(K: np.ndarray) -> float:
    """K[3][3]: bending with the chordwise lever (the larger one), about the reference axis."""
    return float(K[3, 3])


def flap(K: np.ndarray) -> float:
    """K[4][4]: bending with the thickness lever, about the reference axis."""
    return float(K[4, 4])


def torsion_raw(K: np.ndarray) -> float:
    return float(K[5, 5])


def decompose(K: np.ndarray) -> dict:
    """EA, elastic-centre offset k / EA, Schur bending block S = K[3:5,3:5] - k k^T / EA and its eigen-decomposition (lo = flap, hi = edge), GJ about the shear centre."""
    ea = float(K[2, 2])
    k = np.array(K[3:5, 2], float)
    s_blk = K[3:5, 3:5] - np.outer(k, k) / ea
    lam, vec = np.linalg.eigh(s_blk)
    ks, c = K[0:2, 0:2], K[0:2, 5]
    gj_sc = float(K[5, 5] - c @ np.linalg.solve(ks, c))
    angle = float(np.degrees(np.arctan2(vec[1, 1], vec[0, 1])))
    return {"ea": ea, "offset": k / ea, "V": vec, "lo": float(lam[0]), "hi": float(lam[1]), "gj_sc": gj_sc, "c": c, "Ks": ks, "angle_deg": angle}


def band(eta, lo: float, hi: float) -> list[int]:
    """Indices of the stations with lo <= eta <= hi (closed range, 1e-9 slack)."""
    return [i for i, e in enumerate(eta) if lo - 1e-9 <= e <= hi + 1e-9]
