"""Arithmetic of ``tools/l5tw_t133_split.py`` (L5 T133): the load split, the shares, the band torque fit, the shift formula and the shear centre of a 6x6.  Written before the tool."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t133_split as T  # noqa: E402

RNG = np.random.default_rng(133)


def _cone(deg: float) -> np.ndarray:
    a = np.radians(deg)
    return np.array([[1.0, 0.0, 0.0], [0.0, np.cos(a), -np.sin(a)], [0.0, np.sin(a), np.cos(a)]])


def test_split_sums_to_the_total_and_separates_span_from_section():
    n = 40
    g_n, g_t, g_m, total = (RNG.normal(size=(n, 3)) * s for s in (1e3, 1e2, 5e1, 1e3))
    rot = _cone(-4.0)
    comp = T.split_components(
        g_n, g_t, g_m, total, to_blade=lambda v: v @ rot, from_blade=lambda v: v @ rot.T
    )
    assert set(comp) == {"F", "E", "M", "A", "R"}
    assert np.abs(sum(comp.values()) - total).max() <= 1e-12 * np.abs(total).max()
    for k in ("F", "E", "M", "R"):  # in-section parts carry no blade-frame span component
        assert np.abs((comp[k] @ rot)[:, 2]).max() <= 1e-9
    assert np.abs((comp["A"] @ rot)[:, :2]).max() <= 1e-9  # A is the span part only
    assert np.allclose((comp["F"] @ rot)[:, :2], (g_n @ rot)[:, :2])
    assert np.allclose((comp["R"] @ rot)[:, :2], ((total - g_n - g_t - g_m) @ rot)[:, :2])


def test_split_identity_gate_reports_the_residual():
    total = RNG.normal(size=(10, 3))
    comp = {"F": total * 0.6, "E": total * 0.4}
    assert T.sum_residual(comp, total) <= 1e-15
    comp["E"] = comp["E"] + 1e-3
    assert T.sum_residual(comp, total) > 1e-4


def test_shares_sum_to_one_and_keep_sign():
    s = T.shares({"F": 0.5, "M": -0.1, "E": 0.0})
    assert s["F"] == pytest.approx(1.25) and s["M"] == pytest.approx(-0.25) and s["E"] == 0.0
    assert sum(s.values()) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        T.shares({"F": 1.0, "M": -1.0})


def test_band_index_and_edges():
    assert [T.band_of(x) for x in (0.1, 0.5, 0.69, 0.7, 0.9, 1.0)] == [0, 1, 1, 2, 3, 3]
    with pytest.raises(ValueError):
        T.band_of(1.2)


def test_unit_torque_rows_carry_only_mz_in_the_band():
    z = np.arange(0.25, 117.0, 0.5)
    rows = np.column_stack([z / 117.0, RNG.normal(size=(len(z), 6))])
    out = T.unit_torque_rows(rows, z, band=2, amplitude=30.0, slab=0.5)
    r = (z + T.HUB) / T.R_ROTOR
    inside = (r >= 0.7) & (r < 0.9)
    assert np.array_equal(out[:, 0], rows[:, 0])
    assert np.all(out[:, 1:6] == 0.0)
    assert np.allclose(out[inside, 6], 15.0) and np.all(out[~inside, 6] == 0.0)


def _bar_response(z, lo, hi, gj):
    """Twist [deg] at ``z`` of a clamped uniform torsion bar under 1 N m / m between ``lo`` and ``hi``."""
    zz = np.clip(z, lo, hi)
    inner = (hi - lo) * np.minimum(z, lo) + (hi * (zz - lo) - 0.5 * (zz**2 - lo**2))
    return np.degrees(inner / gj)


def test_required_torque_and_shift_on_a_synthetic_bar():
    gj, z = 2.0e7, np.linspace(0.0, 100.0, 51)
    edges = [(0.0, 40.0), (40.0, 60.0), (60.0, 80.0), (80.0, 100.0)]
    G = np.column_stack([_bar_response(z, lo, hi, gj) for lo, hi in edges])
    p = np.array([4000.0, 6000.0, 8000.0, 5000.0])  # flap force per unit span in each band [N/m]
    dy_true = np.array(
        [0.02, -0.05, 0.10, 0.0]
    )  # displacement of the line of action along y_bd [m]
    t_true = -dy_true * p  # Mz = -dy Fx
    d = G @ t_true
    t, resid = T.required_torque(G, d)
    assert np.allclose(t, t_true, rtol=1e-9, atol=1e-9) and np.abs(resid).max() <= 1e-12
    sh = T.shift_from_torque(t, p, kind="flap")
    assert np.allclose(sh["dy_bd_m"], dy_true, atol=1e-12)
    assert np.allclose(sh["dx_mesh_m"], -dy_true, atol=1e-12)  # y_bd = -x_mesh
    se = T.shift_from_torque(t, p, kind="edge")  # Mz = +dx Fy
    assert np.allclose(se["dx_bd_m"], t_true / p)
    with pytest.raises(ValueError):
        T.shift_from_torque(t, p, kind="moment")


def test_shear_centre_of_a_6x6_with_a_known_offset():
    ga, ea, ei, gj, x_sc, y_sc = 3.0e8, 5.0e9, 4.0e9, 2.0e8, 0.31, -0.07
    S = np.diag([1 / ga, 1 / ga, 1 / ea, 1 / ei, 1 / ei, 1 / gj])
    T_shift = np.eye(
        6
    )  # loads at the reference point -> loads at the shear centre: Mz_sc = Mz - x_sc Fy + y_sc Fx
    T_shift[5, 1], T_shift[5, 0] = -x_sc, y_sc
    K = np.linalg.inv(T_shift.T @ S @ T_shift)
    sc = T.shear_centre(K)
    assert sc["x_sc"] == pytest.approx(x_sc, rel=1e-9) and sc["y_sc"] == pytest.approx(
        y_sc, rel=1e-9
    )


def test_parse_bd_blade_reads_every_station(tmp_path):
    k = np.arange(36, dtype=float).reshape(6, 6) + np.eye(6) * 1e3
    m = np.eye(6)
    lines = ["header", "2   station_total", "---", "DISTRIBUTED PROPERTIES---"]
    for eta in (0.0, 1.0):
        lines.append(f"\t {eta:.6f}")
        lines += ["\t".join(f"{v:.16e}" for v in row) for row in k * (1 + eta)]
        lines.append("")
        lines += ["\t".join(f"{v:.16e}" for v in row) for row in m]
        lines.append("")
    p = tmp_path / "blade.dat"
    p.write_text("\n".join(lines) + "\n")
    eta, K = T.parse_bd_blade(p)
    assert np.allclose(eta, [0.0, 1.0]) and K.shape == (2, 6, 6)
    assert np.allclose(K[0], k) and np.allclose(K[1], 2 * k)


def test_station_and_profile_interpolation():
    r = np.array([10.0, 60.0, 110.0])
    assert T.at_station(r, np.array([0.0, -1.0, -3.0]), 0.6, R=100.0) == pytest.approx(-1.0)
    assert np.allclose(
        T.shell_on_bd_points(r, np.array([0.0, -1.0, -3.0]), np.array([56.03 - 0.0]), hub=3.97),
        [-1.0],
    )


def test_rows_sum_residual_keys_slabs_by_floor():
    z = np.arange(0.25, 10.0, 0.5)  # slab centres: round(z / 0.5) would merge neighbours
    tot = np.column_stack([z / 10.0, RNG.normal(size=(len(z), 6))])
    rows = {"total": tot}
    for k, w in zip(T.AERO, (0.5, 0.2, 0.1, 0.15, 0.05), strict=True):
        rows[k] = np.column_stack([tot[:, 0], tot[:, 1:] * w])
    zr = dict.fromkeys(rows, z)
    assert T.rows_sum_residual(rows, zr, 0.5) <= 1e-14
    rows["E"] = rows["E"][:-1]  # a component without load in the last slab
    zr["E"] = z[:-1]
    assert T.rows_sum_residual(rows, zr, 0.5) > 1e-3


# ---- addendum 1 ---------------------------------------------------------------------------------------------------------
def _coupled_k():
    ga, ea, ei, gj = 3.0e8, 5.0e9, 4.0e9, 2.0e8
    S = np.diag([1 / ga, 1 / ga, 1 / ea, 1 / ei, 1.2 / ei, 1 / gj])
    S[5, 0] = S[0, 5] = -0.07 / gj
    S[5, 1] = S[1, 5] = -0.31 / gj
    S[5, 4] = S[4, 5] = 0.2 / np.sqrt(ei * gj)
    S[5, 2] = S[2, 5] = 0.05 / np.sqrt(ea * gj)
    return np.linalg.inv(S), S


def test_decouple_zeroes_the_named_compliances_and_keeps_the_direct_ones():
    K, S = _coupled_k()
    K1 = T.decouple(K, "V1")
    S1 = np.linalg.inv(K1)
    assert abs(S1[5, 4]) <= 1e-20 and abs(S1[5, 3]) <= 1e-20
    assert np.allclose(np.diag(S1), np.diag(S), rtol=1e-10) and S1[5, 0] == pytest.approx(
        S[5, 0], rel=1e-9
    )
    sc = T.shear_centre(T.decouple(K, "V2"))
    assert abs(sc["x_sc"]) <= 1e-9 and abs(sc["y_sc"]) <= 1e-9
    S4 = np.linalg.inv(T.decouple(K, "V4"))
    assert np.abs(S4[5, :5]).max() <= 1e-20 and S4[5, 5] == pytest.approx(S[5, 5], rel=1e-10)
    assert np.allclose(T.decouple(K, "V0"), K, rtol=0, atol=0)
    with pytest.raises(ValueError):
        T.decouple(K, "V9")


def test_modify_blade_rewrites_only_the_stiffness(tmp_path):
    K, _S = _coupled_k()
    m = np.eye(6) * 3.0
    lines = [
        "header",
        "2   station_total",
        " ---------------------- DISTRIBUTED PROPERTIES---------------------------------",
    ]
    for eta in (0.0, 1.0):
        lines.append(f"\t {eta:.6f} ")
        lines += ["\t " + " \t ".join(f"{v:.16e}" for v in row) for row in K * (1 + eta)]
        lines.append("")
        lines += ["\t " + " \t ".join(f"{v:.16e}" for v in row) for row in m]
        lines.append("")
    src = "\n".join(lines) + "\n"
    same = T.modify_blade(src, lambda k: k)
    p0, p1 = tmp_path / "a.dat", tmp_path / "b.dat"
    p0.write_text(same)
    eta, K0 = T.parse_bd_blade(p0)
    assert np.allclose(eta, [0.0, 1.0]) and np.allclose(K0[1], 2 * K, rtol=1e-15)
    p1.write_text(T.modify_blade(src, lambda k: 2.0 * k))
    assert np.allclose(T.parse_bd_blade(p1)[1], 2 * K0, rtol=1e-15)
    a, b = same.splitlines(), p1.read_text().splitlines()
    changed = [i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y]
    assert (
        len(changed) == 12 and src.splitlines()[10:16] == a[10:16]
    )  # six stiffness lines per station; the mass lines are the source's


def test_band_shift_from_sub_bands():
    edges = np.linspace(0.0, 1.0, 11)
    t = np.arange(10, dtype=float) * 100.0  # N m / m per sub-band
    length = np.full(10, 12.0)
    force = np.full(10, 6000.0 * 12.0)  # N per sub-band
    out = T.band_shift(t, length, force, edges, 0.5, 0.7, kind="flap")
    assert out["torque_N_m_per_m"] == pytest.approx(550.0) and out[
        "force_N_per_m"
    ] == pytest.approx(6000.0)
    assert out["dx_mesh_m"] == pytest.approx(550.0 / 6000.0)
    with pytest.raises(ValueError):
        T.band_shift(t, length, force, edges, 0.55, 0.7, kind="flap")


def test_offset_or_growth_labels():
    assert T.offset_or_growth(0.16, 0.35)["label"] == "distributed"
    assert T.offset_or_growth(0.19, 0.27)["label"] == "inboard offset"
    assert T.offset_or_growth(0.001, 0.01)["label"] == "small"
    r = T.offset_or_growth(-0.02, 0.36)
    assert r["offset"] == pytest.approx(-0.02) and r["growth"] == pytest.approx(0.38)
