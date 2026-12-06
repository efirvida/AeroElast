"""L5 two-way T5 (odd/tasks/l5-two-way.md S5 S6 S7, L12): pure helpers of the settled-run analysis.

No PETSc, no mesh, no preCICE: windows over whole revolutions, drift between the last two revolutions, percent differences,
flexible-minus-rigid deltas, the 5 % verdict (S5) and the mesh band (S6: |q(N20) - q(N30)| <= 1 %, deltas <= 0.2 pp), the
elastic twist read from the production sectional csv, and the OpenFAST WM-parameter angle.  Nothing here widens a band: the
bands are arguments with the S5 / S6 values as defaults and the verdict functions only compare.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

BAND_PCT = 5.0  # S5
MESH_BAND_PCT = 1.0  # S6, quantity vs N30
MESH_BAND_PP = 0.2  # S6, flexible-minus-rigid deltas
DRIFT_TOL_PCT = 0.5  # settled: last revolution vs previous revolution, % of the last (declared here, never tuned per run)
R_ROTOR = 120.97  # m, hub datum 3.97 + blade 117 (l5-two-way L7)
R_HUB = 3.97


def rev_mask(t, t_end: float, t_rev: float, back: int = 0) -> np.ndarray:
    """Samples in the whole revolution ``(t_end - (back + 1) t_rev, t_end - back t_rev]`` (``back`` = 0 last, 1 previous)."""
    t = np.asarray(t, float)
    hi = t_end - back * t_rev
    lo = hi - t_rev
    return (t > lo + 1e-9) & (t <= hi + 1e-9)


def rev_mean(t, y, t_end: float, t_rev: float, back: int = 0) -> float:
    """Mean of ``y`` over one whole revolution; raises on an empty window."""
    m = rev_mask(t, t_end, t_rev, back)
    if not m.any():
        raise ValueError(f"empty revolution window (t_end {t_end}, t_rev {t_rev}, back {back})")
    return float(np.asarray(y, float)[m].mean())


def drift_pct(t, y, t_end: float, t_rev: float) -> float:
    """Last revolution mean vs the previous one, ``100 (last / prev - 1)``: the settled indicator."""
    last = rev_mean(t, y, t_end, t_rev, 0)
    prev = rev_mean(t, y, t_end, t_rev, 1)
    return pct(last, prev)


def pct(x: float, ref: float) -> float:
    """``100 (x / ref - 1)``."""
    if ref == 0.0:
        raise ZeroDivisionError("reference is zero")
    return 100.0 * (x / ref - 1.0)


def delta_pct(flex: float, rigid: float) -> float:
    """Flexible minus rigid in percent of rigid."""
    return pct(flex, rigid)


def verdict(rel_pct: float, band: float = BAND_PCT) -> str:
    """``PASS`` when ``|rel| <= band`` else ``RED`` (S5: 5 %; the band is never an input of the result)."""
    return "PASS" if abs(rel_pct) <= band else "RED"


def mesh_band(q_n: float, q_ref: float, tol_pct: float = MESH_BAND_PCT) -> tuple[float, str]:
    """``(100 (q_n / q_ref - 1), CONVERGED | NOT CONVERGED)`` against the finest mesh (S6: 1 %)."""
    d = pct(q_n, q_ref)
    return d, ("CONVERGED" if abs(d) <= tol_pct else "NOT CONVERGED")


def delta_band(d_n: float, d_ref: float, tol_pp: float = MESH_BAND_PP) -> tuple[float, str]:
    """``(d_n - d_ref [pp], CONVERGED | NOT CONVERGED)`` for flexible-minus-rigid deltas (S6: 0.2 pp)."""
    d = d_n - d_ref
    return d, ("CONVERGED" if abs(d) <= tol_pp else "NOT CONVERGED")


def wm_angle_deg(c) -> np.ndarray:
    """OpenFAST BeamDyn rotation parameter (Wiener-Milenkovic ``c``) to angle in degrees: ``4 atan(c / 4)`` [rad] -> deg."""
    return np.degrees(4.0 * np.arctan(np.asarray(c, float) / 4.0))


def elastic_twist_mesh_deg(twist_def_deg, twist_ref_deg, sense: float) -> np.ndarray:
    """Section rotation in the MESH sense from the sectional csv.

    The participant feeds ``twist_def = twist_ref + sense * omega_mesh`` (``_compute_deformed_geometry``; ``sense`` =
    ``_twist_mesh_to_bem``, +-1), so ``omega_mesh = (twist_def - twist_ref) / sense``; the OpenFAST ``RDzr`` and the shell twists of
    l5-two-way L7-L11 are in this sense.
    """
    if sense not in (1.0, -1.0):
        raise ValueError(f"twist sense must be +-1, got {sense}")
    return (np.asarray(twist_def_deg, float) - np.asarray(twist_ref_deg, float)) / sense


def at_rR(r, values, rR: float, R: float = R_ROTOR) -> float:
    """Linear interpolation of a strip quantity at ``r = rR R`` (hub-datum radius, as l5-two-way L7); ``r`` must increase."""
    r = np.asarray(r, float)
    if not np.all(np.diff(r) > 0):
        raise ValueError("strip radii must be strictly increasing")
    x = rR * R
    if not (r[0] <= x <= r[-1]):
        raise ValueError(f"r/R {rR} (r = {x:.2f} m) outside the strips [{r[0]:.2f}, {r[-1]:.2f}]")
    return float(np.interp(x, r, np.asarray(values, float)))


def read_csv_columns(path: Path | str) -> dict[str, np.ndarray]:
    """A header-first numeric csv (``bem_report.csv``, ``bem_sectional.csv``) as ``{column: array}``."""
    path = Path(path)
    with open(path) as fh:
        names = [c.strip() for c in fh.readline().strip().split(",")]
    data = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1))
    if data.shape[1] != len(names):
        raise ValueError(f"{path}: {data.shape[1]} columns for {len(names)} names")
    return {n: data[:, i] for i, n in enumerate(names)}


def window_dir_name(time: float) -> str:
    """Directory name of a window's output: the participant writes ``f"{time:.6g}"`` (fsi_participant._write_timestep_output)."""
    return f"{time:.6g}"


def finite(x) -> bool:
    return bool(np.all(np.isfinite(np.asarray(x, float))))

