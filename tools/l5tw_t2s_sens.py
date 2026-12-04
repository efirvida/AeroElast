"""L5 two-way T2 follow-up (S5): the rated torque / power / thrust sensitivity of the shell-minus-BeamDyn elastic twist difference.

Pure logic (no ``aeroelast`` import); the evaluator is injected, see ``tools/l5tw_t2s_run.py`` for the production BEM one.

Definitions, fixed before reading the result:

* rigid = the reference twist; ``shell`` / ``bd`` = reference twist + the elastic twist of that source (mesh sense, nose-up positive,
  deg) converted with the production factor ``theta_BEM = theta_ref - omega_mesh`` (``MESH_TO_BEM_SENSE``, ``fsi_participant.py:824``).
  Twist-only: no deformed radius, no flap channel (a sensitivity of the rotor integrals to the twist, as ``l5_twist_torque_sensitivity``).
* ``pct_of_rigid`` = 100 (q(shell) - q(BD)) / q(rigid) for q in thrust, torque, power.  The flexible-minus-rigid delta of a twist-only
  run is 100 (q(twist) - q(rigid)) / q(rigid); replacing the shell twist by the BeamDyn one changes it by
  ``delta_change_pp`` = 100 (q(BD) - q(shell)) / q(rigid) = -``pct_of_rigid`` (pp, same unit as the delta).
* regions of r/R: inboard < 0.6, mid 0.6-0.95 (inclusive), tip > 0.95.  A region split starts from the BeamDyn twist and puts the shell
  twist in that region only; ``without_tip`` puts the shell twist at r/R <= 0.95 only.  ``interaction_pp`` = total - sum of regions
  (zero for a linear response).
"""

from __future__ import annotations

import numpy as np

MESH_TO_BEM_SENSE = -1.0  # fsi_participant.py:824, factor from :863 (deck frame); same constant as l5_twist_torque_sensitivity
QUANTITIES = ("thrust", "torque", "power")
EDGES = (0.6, 0.95)


def region_masks(r_over_R) -> dict[str, np.ndarray]:
    r = np.asarray(r_over_R, float)
    return {"inboard": r < EDGES[0], "mid": (r >= EDGES[0]) & (r <= EDGES[1]), "tip": r > EDGES[1]}


def bem_theta(ref_rad, omega_mesh_deg) -> np.ndarray:
    """BEM twist [rad] = reference + production-converted elastic twist (mesh sense, deg)."""
    return np.asarray(ref_rad, float) + MESH_TO_BEM_SENSE * np.deg2rad(np.asarray(omega_mesh_deg, float))


def mix(shell_deg, bd_deg, mask) -> np.ndarray:
    return np.where(np.asarray(mask, bool), np.asarray(shell_deg, float), np.asarray(bd_deg, float))


def sample_to_stations(z_stations, z_nodes, values) -> np.ndarray:
    """Linear interpolation onto the stations, end values held, non-finite nodes dropped."""
    z, v = np.asarray(z_nodes, float), np.asarray(values, float)
    ok = np.isfinite(z) & np.isfinite(v)
    return np.interp(np.asarray(z_stations, float), z[ok], v[ok])


def _pct(a: dict, b: dict, rigid: dict) -> dict:
    return {q: 100.0 * (a[q] - b[q]) / rigid[q] for q in QUANTITIES}


def _block(pct: dict) -> dict:
    return {"pct_of_rigid": pct, "delta_change_pp": {q: -v for q, v in pct.items()}}


def analyse(evaluate, ref_rad, r_over_R, shell_deg, bd_deg) -> dict:
    """All cases for one (shell, BeamDyn) pair; ``evaluate(theta_rad) -> {thrust, torque, power}``."""
    masks = region_masks(r_over_R)
    rigid = evaluate(np.asarray(ref_rad, float))
    shell = evaluate(bem_theta(ref_rad, shell_deg))
    bd = evaluate(bem_theta(ref_rad, bd_deg))
    out = {"rigid": rigid, "shell_twist_only": shell, "beamdyn_twist_only": bd,
           "flex_minus_rigid_pct": {"shell": _pct(shell, rigid, rigid), "beamdyn": _pct(bd, rigid, rigid)},
           "total": _block(_pct(shell, bd, rigid)), "regions": {}}
    for name, m in masks.items():
        out["regions"][name] = _block(_pct(evaluate(bem_theta(ref_rad, mix(shell_deg, bd_deg, m))), bd, rigid))
    out["without_tip"] = _block(_pct(evaluate(bem_theta(ref_rad, mix(shell_deg, bd_deg, ~masks["tip"]))), bd, rigid))
    out["interaction_pp"] = {q: out["total"]["pct_of_rigid"][q] - sum(out["regions"][k]["pct_of_rigid"][q] for k in masks)
                             for q in QUANTITIES}
    return out


def compare(change_pp: dict, openfast_delta_pct: dict, band_pp: dict) -> dict:
    """The change of the delta (pp) as a fraction of the OpenFAST flexible-minus-rigid delta and of the L7 mesh band (where given)."""
    return {"fraction_of_openfast_delta": {q: change_pp[q] / openfast_delta_pct[q] for q in change_pp if q in openfast_delta_pct},
            "over_mesh_band": {q: change_pp[q] / band_pp[q] for q in change_pp if q in band_pp}}
