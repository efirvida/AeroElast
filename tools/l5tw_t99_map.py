"""L5 T99 (logs/l5_twoway/t99/README.md sections 2, 7, 8): the 6x6 of a solid 2D section solve -> the decision quantities, and the pre-set decision rule.  Pure numpy; no solver, no mesh.

``K`` is the b3_secfem 6x6 [Fx, Fy, Fz, Mx, My, Mz] of a mesh fed in (x, y) = (-h, c) (``l5tw_t99_mesh.to_secfem_xy``): it IS the BeamDyn-frame 6x6 of ``l5tw_t79_tables`` / ``l5tw_t97_shear_centre``, so
the same functions are called for the stored tables and for the solid solution (T79 ``decompose`` for EI about the elastic centre and GJ about the shear centre, T97 ``shear_centre_from_6x6`` for
c_sc = C61 / C66 and h_sc = C62 / C66).  Frame: c toward the TE, h toward the suction side, origin on the reference axis.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t79_tables as TB  # noqa: E402
import l5tw_t97_shear_centre as SC  # noqa: E402

TIE = 1e-12


def quantities_from_K(K: np.ndarray) -> dict:
    """Every quantity of README section 2 from one 6x6 about the reference axis."""
    K = np.asarray(K, float)
    d = TB.decompose(K)
    c_sc, h_sc = SC.shear_centre_from_6x6(K)
    e16, e26 = SC.stiffness_offsets(K)
    return {
        "EA": float(K[2, 2]),
        "EI_flap_ref": TB.flap(K),
        "EI_edge_ref": TB.edge(K),
        "EI_flap_ec": float(d["lo"]),
        "EI_edge_ec": float(d["hi"]),
        "GJ": float(d["gj_sc"]),
        "GJ_raw": TB.torsion_raw(K),
        "ec_c": float(K[3, 2] / K[2, 2]),
        "ec_h": float(K[4, 2] / K[2, 2]),
        "c_sc": c_sc,
        "h_sc": h_sc,
        "K11": float(K[0, 0]),
        "K22": float(K[1, 1]),
        "K12": float(K[0, 1]),
        "K16": float(K[0, 5]),
        "K26": float(K[1, 5]),
        "e16": e16,
        "e26": e26,
    }


def translate_reference_axis(K: np.ndarray, dc: float, dh: float) -> np.ndarray:
    """The 6x6 about a reference axis moved to (dc, dh) of the old frame.  Moments about the new axis: M' = M - d x F with d = (dx, dy) = (-dh, dc) in the (x, y) = (-h, c) frame, so
    Mx' = Mx - dy Fz, My' = My + dx Fz, Mz' = Mz - dx Fy + dy Fx; K' = P K P^T (the congruence b3_secfem's ``K_elastic_center`` uses)."""
    dx, dy = -dh, dc
    P = np.eye(6)
    P[3, 2], P[4, 2] = -dy, dx
    P[5, 0], P[5, 1] = dy, -dx
    Kn = P @ np.asarray(K, float) @ P.T
    return 0.5 * (Kn + Kn.T)


# ---------------------------------------------------------------------------------------------------- the decision rule (README section 8)
def eps_total(ver: float, conv: float, sens) -> float:
    """eps = eps_ver + eps_conv + eps_sens, eps_sens = the largest single sensitivity (0 if none)."""
    return float(ver) + float(conv) + (max(abs(float(s)) for s in sens) if len(sens) else 0.0)


def classify_station(x: float, hyp: dict, eps: float) -> dict:
    """C = {H : |x - x_H| <= eps}: empty -> NEITHER, one -> '<H> SUPPORTED', more -> NOT DECIDED.  ``members`` is the sorted list of C."""
    members = sorted(k for k, v in hyp.items() if abs(x - v) <= eps + TIE)
    if not members:
        cls = "NEITHER"
    elif len(members) == 1:
        cls = f"{members[0]} SUPPORTED"
    else:
        cls = "NOT DECIDED"
    return {"class": cls, "members": members, "distances": {k: abs(x - v) for k, v in hyp.items()}}


def classify_band(classes: list[str]) -> str:
    """X holds for the band if it is the station class at >= 3 of 4 stations (two thirds) and no station supports a different hypothesis (NEITHER: none supports any); else NOT DECIDED."""
    n = len(classes)
    supported = [c for c in classes if c.endswith(" SUPPORTED")]
    for cand in sorted(set(supported)):
        if 3 * classes.count(cand) >= 2 * n and not any(c != cand for c in supported):
            return cand
    if 3 * classes.count("NEITHER") >= 2 * n and not supported:
        return "NEITHER"
    return "NOT DECIDED"
