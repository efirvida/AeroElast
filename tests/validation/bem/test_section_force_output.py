"""The sectional outputs of a window carry the load the structure was handed (L5 T64, S5 S11; verifier defect 3).

``bem_sections.vtu`` writes, per strip, ``Force_section``: the integrated strip force.  Until T64 it was ``Np * strip.dr`` (the radial width of the
strip band) while the projector applies ``Np * L_k`` with CCBlade's path weight ``L_k`` (``_integration_lengths``), so the written section force
differed from the applied one by 0.2-0.9 % (the end strips by a factor of two) and T63's conservation gate, which read it back, broke.

Contract pinned here, through the participant's own writers after ``_compute_forces`` on the official IEA 15 MW blade (prescribed parabolic flap
of 14 m, ``deformed_precurve`` on, so the applied lengths are the deformed path's and differ from the reference radial widths), key
``deformed_load_direction`` on and off, and at rest:

1. the magnitude of ``Force_section`` of every strip equals the magnitude of the resultant the projector handed that strip's nodes (the
   normal / tangential pair is orthonormal in both frames, so the magnitude is ``L_k sqrt(Np^2 + Tp^2)`` whatever the frame; the direction of
   the written vector is the participant's configured frame and is NOT part of this statement);
2. the new column ``L_applied[m]`` of ``bem_sectional.csv`` and the point field ``L_applied_m`` of ``bem_sections.vtu`` are the lengths
   applied in that window (``_integration_lengths`` on the deformed arrays), and differ from the strip radial width;
3. the existing ``dr[m]`` column and ``dr_m`` field keep their meaning (the reference radial width of the strip) and every pre-existing column
   keeps its position: ``L_applied[m]`` is the LAST column.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")
meshio = pytest.importorskip("meshio")

from aeroelast.core.mesh.cone import cone_directions  # noqa: E402
from tests.validation.bem import test_deformed_precurve as pc  # noqa: E402
from tests.validation.bem.test_load_integration_length import _official_participant  # noqa: E402


def _written_window(tmp_path, follow: bool, deformed: bool):
    cfg = {**pc.BASE_CFG, "deformed_precurve": True, "deformed_load_direction": follow}
    p, u = _official_participant(cfg)
    if not deformed:
        u = np.zeros_like(u)
    # the frame a real participant carries (coned normal, configured tangential default): orthonormal, as the projector's
    _span, normal = cone_directions(pc.PRECONE_DEG)
    p._normal_dir = np.asarray(normal, dtype=float)
    p._tangential_dir = np.array([1.0, 0.0, 0.0])
    forces, res = p._compute_forces(u)
    p._write_sections_vtu(res, tmp_path)
    p._write_sectional_csv(res, tmp_path)
    if deformed:  # the lengths of the window, rebuilt here from the participant's own geometry methods, as ``_compute_forces`` does
        r_def, twist_def = p._compute_deformed_geometry(u)
        _solver, aero = p._rebuild_bem_solver(r_def, twist_def, prebend=p._compute_deformed_prebend(u))
    else:
        aero = p._blade_aero
    return p, forces, res, p._integration_lengths(aero)


@pytest.mark.parametrize("deformed", [True, False])
@pytest.mark.parametrize("follow", [True, False])
def test_written_section_force_equals_the_projected_strip_resultant(tmp_path, follow, deformed):
    p, forces, _res, applied = _written_window(tmp_path, follow, deformed)
    section = meshio.read(tmp_path / "bem_sections.vtu").point_data["Force_section"]
    strips = p._projector._strips
    resultant = np.array([forces[s.node_indices].sum(axis=0) for s in strips])
    np.testing.assert_allclose(np.linalg.norm(section, axis=1), np.linalg.norm(resultant, axis=1), rtol=1e-9, atol=1e-9)
    if deformed:  # the deformed path is longer than the radial width: the old product is visibly off
        dr = np.array([s.dr for s in strips])
        assert not np.allclose(applied, dr, rtol=1e-3)


@pytest.mark.parametrize("deformed", [True, False])
def test_applied_length_is_written_after_every_existing_column(tmp_path, deformed):
    p, _forces, _res, applied = _written_window(tmp_path, True, deformed)
    with open(tmp_path / "bem_sectional.csv") as fh:
        names = fh.readline().strip().split(",")
    table = np.loadtxt(tmp_path / "bem_sectional.csv", delimiter=",", skiprows=1)
    assert names[:3] == ["r[m]", "dr[m]", "chord[m]"]
    assert names[-1] == "L_applied[m]"
    assert names.count("L_applied[m]") == 1 and table.shape[1] == len(names)
    dr = np.array([s.dr for s in p._projector._strips])
    np.testing.assert_allclose(table[:, 1], dr, rtol=1e-12)  # dr[m] keeps its meaning
    np.testing.assert_allclose(table[:, -1], applied, rtol=1e-12)
    point = meshio.read(tmp_path / "bem_sections.vtu").point_data
    np.testing.assert_allclose(point["L_applied_m"], table[:, -1], rtol=1e-12)
    np.testing.assert_allclose(point["dr_m"], dr, rtol=1e-12)
