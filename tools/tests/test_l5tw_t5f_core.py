"""Pure helpers of the L5 two-way T5f analysis (tools/l5tw_t5f_core.py)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402


def test_kg_rebuilds_parses_step_and_def_ratio_from_the_rotor_fsi_log():
    log = ("[2026-12-06T00:54:24Z INFO  aeroelast_solvers::petsc::fsi::rotor_fsi] RotorFsi: K_G rebuilt at step 1, ω=0.7917 rad/s, K_G(u)=true, def_ratio=3.5806e-3, ||K_G||_F = 8.5e7\n"
           "noise line\n"
           "[...] RotorFsi: K_G rebuilt at step 4, ω=0.7917 rad/s, K_G(u)=true, def_ratio=1.4290e-2, ||K_G||_F = 8.4e7\n")
    assert F.kg_rebuilds(log) == [(1, 3.5806e-3), (4, 1.429e-2)]
    assert F.kg_rebuilds("no rebuild here") == []


def test_blade_frame_fields_undo_the_cone_about_the_hub_and_rotate_displacements():
    center = np.array([0.0, 0.0, -3.97])
    X = np.array([[0.1, -2.0, 50.0], [0.3, -3.7, 116.0]])
    U = np.array([[0.0, 1.0, 0.0], [0.2, 5.0, -0.1]])
    Xc = center + (X - center) @ C.cone_rotation(-4.0).T
    Uc = U @ C.cone_rotation(-4.0).T
    Xb, Ub = F.blade_frame_fields(Xc, Uc, -4.0)
    assert Xb == pytest.approx(X, abs=1e-12) and Ub == pytest.approx(U, abs=1e-12)


def test_stable_to_accepts_a_settled_run_and_rejects_growth_truncation_and_nan():
    t = np.arange(0.01, 60.0 + 1e-9, 0.01)
    settled = 13.0 + 0.2 * np.sin(2 * np.pi * t / 7.94)
    assert F.stable_to(t, settled, 60.0)["stable"]
    grow = settled * np.exp(np.maximum(t - 40.0, 0.0) / 4.0)
    assert not F.stable_to(t, grow, 60.0)["stable"]
    cut = t <= 56.4
    r = F.stable_to(t[cut], settled[cut], 60.0)
    assert not r["reached"] and not r["stable"]
    bad = settled.copy()
    bad[-3] = np.nan
    assert not F.stable_to(t, bad, 60.0)["finite"]


def test_coupling_mesh_reads_the_participant_mesh_line_not_the_gmsh_total():
    log = ("[INFO] GmshBladeMesh yaml=x sizing=chord-scaled chord_divisions=30 -> nodes=83953 elements=85687\n"
           "[INFO] [BEM-FSI] Filtered to node set 'allOuterShellNods': 70681 nodes, 70722 elements\n"
           "[INFO] [BEM-FSI] Mesh ready: 70681 nodes, 70722 elements\n")
    assert F.coupling_mesh(log) == (70681, 70722)
    with pytest.raises(ValueError):
        F.coupling_mesh("nothing")


def test_snapshot_times_cover_one_revolution_at_the_solid_write_interval():
    assert F.snapshot_times(60.0, 2.0) == [54.0, 56.0, 58.0, 60.0]  # round(7.937 / 2) = 4 snapshots
    assert F.snapshot_times(60.0, 4.0) == [56.0, 60.0]
    with pytest.raises(ValueError):
        F.snapshot_times(5.0, 2.0)


def test_sampling_error_is_zero_for_a_pure_1p_signal_sampled_at_quarter_revolution_and_bounds_the_rest():
    t = np.round(np.arange(0.01, 60.0 + 1e-9, 0.01), 6)
    w = 2 * np.pi / F.T_REV
    rep = {"Time [s]": t}
    for c, mean in zip("XYZ", (1.4, 14.0, 1.9), strict=True):
        rep[f"Tip Disp {c} [m]"] = mean + 0.15 * np.sin(w * t + 0.3)
    err = F.sampling_error(rep, F.snapshot_times(60.0, 2.0), 60.0)
    for c, mean in zip("XYZ", (1.4, 14.0, 1.9), strict=True):
        assert err[c]["revolution_mean_m"] == pytest.approx(mean, abs=2e-4)
        assert abs(err[c]["abs_m"]) < 0.01 * 0.15  # phase step 0.252 rev instead of 0.25 leaves < 1 % of the amplitude
    rep["Tip Disp Y [m]"] = 14.0 + 0.15 * np.sin(w * t + 0.3) + 0.05 * np.sin(4 * w * t)  # 4P is not cancelled by 4 samples
    assert abs(F.sampling_error(rep, F.snapshot_times(60.0, 2.0), 60.0)["Y"]["abs_m"]) > 0.03


def test_snapshot_mean_fields_recover_the_rotor_frame_force_from_inertial_snapshots(tmp_path):
    meshio = pytest.importorskip("meshio")
    pytest.importorskip("aeroelast")
    from aeroelast.solvers.fsi.corotational import CoordinateTransforms

    ct = CoordinateTransforms([0.0, 1.0, 0.0], [0.0, 0.0, -3.97])
    X0 = np.array([[0.0, 0.0, 0.0], [0.1, -1.0, 40.0], [0.2, -3.0, 117.0]])
    f_local = np.array([[0.0, 0.0, 0.0], [1.0, 5.0, 0.5], [2.0, 9.0, 0.25]])
    times = [54.0, 56.0]
    angles = {54.0: 2449.44, 56.0: 2540.16}
    (tmp_path / "results").mkdir()
    rows = ["Time [s],Angle [deg]"] + [f"{t:.6f},{a}" for t, a in angles.items()]
    (tmp_path / "results" / "rotor_performance.csv").write_text("\n".join(rows) + "\n")
    for k, t in enumerate(times):
        U = np.array([[0.0, 0.0, 0.0], [0.01, 0.5 + k, 0.0], [0.1, 10.0 + 2 * k, 0.05]])
        d = tmp_path / "results" / C5_name(t)
        d.mkdir()
        meshio.write(d / "fields.vtu", meshio.Mesh(X0 + U, [("vertex", np.arange(3)[:, None])], point_data={"U": U, "F_AERO": ct.to_inertial(f_local, np.radians(angles[t]))}))
    m = F.snapshot_mean_fields(tmp_path, times)
    assert m["X"] == pytest.approx(X0, abs=1e-12)
    assert m["F"] == pytest.approx(f_local, abs=1e-10)
    assert m["U"][2] == pytest.approx([0.1, 11.0, 0.05], abs=1e-12)


def C5_name(t):  # noqa: N802
    import l5tw_t5_core as C5

    return C5.window_dir_name(t)
