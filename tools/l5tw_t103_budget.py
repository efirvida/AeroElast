"""L5 T103 (README logs/l5_twoway/t103/README.md, addendum 1 section 7): the budget helpers.

* :func:`positions_handed`: the geometry the BEM / AeroDyn is handed (``r_def``, prebend, presweep) as ``p``-system node positions (``l5tw_t80_reverse_swap.p_frame_positions``);
* :func:`cell`: the C-family resultant of ours' strip loads on that geometry with CCBlade's weights (``l5tw_t103_def.strip_resultants``), the direction and the moment axis being separate angles;
* :func:`telescope`, :func:`cancelling_pairs`, :func:`gate`: the exact term list of an ordered list of cells, the cancelling-pair test of the decision rule, and the gate record.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t103_def as K  # noqa: E402
import l5tw_t80_reverse_swap as T80  # noqa: E402


def positions_handed(r_def, prebend, presweep, hub: float, precone_deg: float) -> np.ndarray:
    """``p``-system positions of the strip points the BEM is handed: ``zb = r_def`` along the coned axis (CCBlade's ``r`` includes the hub radius), ``BlCrvAC = prebend``, ``BlSwpAC = presweep``."""
    return T80.p_frame_positions(np.asarray(r_def, float) - float(hub), prebend, presweep, float(hub), float(precone_deg))


def cell(s: dict, theta_dir, theta_axis, s_m: float = 1.0, mp_on: bool = True) -> dict:
    """The resultants (``thrust``, ``torque_force``, ``torque_full``, per blade) of the strip loads ``s['np'], s['tp'], s['mp']`` with weights ``s['w']`` at ``s['pos']``: normal load perpendicular to the axis at ``theta_dir``, moment
    about the axis at ``theta_axis`` (radians from the rotor plane, downwind positive)."""
    mp = np.asarray(s["mp"], float)
    f, m = K.p_loads(s["np"], s["tp"], mp if mp_on else np.zeros_like(mp), theta_dir, theta_axis, s_m)
    return K.strip_resultants(s["pos"], f, m, s["w"])


def telescope(cells: list) -> dict:
    """``cells = [(label, D), ...]`` in the order of the budget -> the terms ``D_i+1 - D_i`` labelled ``"a -> b"`` and the identity error ``sum(terms) - (D_last - D_first)`` (exact by construction, kept as a check)."""
    terms = [(f"{a[0]} -> {b[0]}", float(b[1]) - float(a[1])) for a, b in zip(cells[:-1], cells[1:], strict=True)]
    start, end = float(cells[0][1]), float(cells[-1][1])
    return {"terms": terms, "start": start, "end": end, "identity_error": float(sum(t[1] for t in terms) - (end - start))}


def cancelling_pairs(terms: list, resolution: float = 0.2, sum_limit: float = 0.2) -> list:
    """Pairs ``(a, b, a_value, b_value)`` of terms of opposite sign, each ``>= resolution`` in magnitude, whose sum is below ``sum_limit``: README section 4's cancelling pair."""
    out = []
    big = [(n, float(v)) for n, v in terms if abs(float(v)) >= resolution]
    for i, (na, va) in enumerate(big):
        for nb, vb in big[i + 1 :]:
            if va * vb < 0.0 and abs(va + vb) < sum_limit:
                out.append((na, nb, va, vb))
    return out


def gate(value: float, ref: float, limit: float, kind: str = "rel") -> dict:
    """``kind='rel'``: ``|value / ref - 1| <= limit``; ``kind='abs'``: ``|value - ref| <= limit``."""
    err = abs(float(value) / float(ref) - 1.0) if kind == "rel" else abs(float(value) - float(ref))
    return {"value": float(value), "ref": float(ref), "error": err, "limit": float(limit), "kind": kind, "pass": bool(err <= limit)}
