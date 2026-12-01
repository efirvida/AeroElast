"""Pure functions of ``tools/l3xm_t16_ccx_gap.py``, ``l3xm_t16_ei_fields.py`` and ``l3xm_t16_ccx_s4.py`` on synthetic inputs: no mesh build, no FE solve, no CalculiX run
(odd/tasks/l3-cross-model-multiblade.md, T16, S13).  Run with ``scripts/aeroenv.sh python -m pytest tools/tests/test_l3xm_t16_ccx_gap.py``."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t16_ccx_gap as G  # noqa: E402
import l3xm_t16_ccx_s4 as S4  # noqa: E402
import l3xm_t16_ei_fields as E  # noqa: E402


def test_import_has_no_side_effect():
    r = subprocess.run([sys.executable, "-c", "import l3xm_t16_ccx_gap, l3xm_t16_ei_fields, l3xm_t16_ccx_s4"], cwd=str(TOOLS), capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert r.stdout == "" and r.stderr == ""


def test_tip_gap_by_band_sums_to_the_tip_difference_of_a_clamped_beam():
    # two clamped EB beams, curvature k_a = 1.0 and k_b = 0.9 (constant): w_tip = k L^2 / 2; the rotation theta(z) = k z
    L = 10.0
    z = np.linspace(0.1, L, 100)
    out = G.tip_gap_by_band(z, 1.0 * z, 0.9 * z)
    assert out["total_bend_m"] == pytest.approx((1.0 - 0.9) * L**2 / 2, rel=2e-3)
    assert sum(b["bend_m"] for b in out["bands"]) == pytest.approx(out["total_bend_m"], rel=1e-12)
    # uniform curvature: the share of a band is proportional to int (L - s) ds over it, i.e. the inboard bands weigh more
    shares = [b["share"] for b in out["bands"]]
    assert shares[0] > shares[-1] and sum(shares) == pytest.approx(1.0)


def test_tip_gap_localised_in_one_band():
    L = 10.0
    z = np.linspace(0.1, L, 100)
    th_b = 0.5 * z
    th_a = th_b + np.where(z > 2.0, 0.02, 0.0)  # an extra rotation of 0.02 rad appears at z = 2 and is carried to the tip
    out = G.tip_gap_by_band(z, th_a, th_b)
    assert out["total_bend_m"] == pytest.approx(0.02 * (L - 2.0), rel=0.02)
    big = max(out["bands"], key=lambda b: abs(b["bend_m"]))
    assert big["band"][0] <= 0.2 <= big["band"][1] and big["share"] > 0.9


def test_parse_deck_reads_sections_materials_elements_and_sets():
    inp = """*MATERIAL, NAME=M_P0
*ELASTIC, TYPE=ENGINEERING CONSTANTS
2.0E+10, 1.0E+10, 1.0E+10, 0.3, 0.2, 0.3, 5.0E+09, 5.0E+09
5.0E+09
*DENSITY
1.8E+03
**
*SHELL SECTION, ELSET=ESEC0, COMPOSITE
1.0E-02, , M_P0, ORI_P0_0
2.0E-03, , M_P0, ORI_P0_0
**
"""
    msh = """*NODE
1, 0., 0., 0.
*ELEMENT, TYPE=S8R, ELSET=ESEC0
       1, 1, 2, 3, 4, 5, 6, 7, 8
       2, 2, 9, 10, 3, 11, 12, 13, 14
*ELEMENT, TYPE=S6, ELSET=ESEC1
       3, 1, 2, 3, 4, 5, 6
"""
    elements, set_of, plies, mats = G.parse_deck(inp, msh)
    assert elements == {1: (1, 2, 3, 4), 2: (2, 9, 10, 3), 3: (1, 2, 3)}
    assert set_of == {1: "ESEC0", 2: "ESEC0", 3: "ESEC1"}
    assert plies == {"ESEC0": [(0.01, "M_P0"), (0.002, "M_P0")]}
    assert mats["M_P0"] == (2.0e10, 1.0e10, 1.0e10, 0.3, 0.2, 0.3, 5.0e9, 5.0e9, 5.0e9)


def test_compare_plies_reports_each_difference():
    mat = {"e1": 2.0e10, "e2": 1.0e10, "g12": 5.0e9, "nu12": 0.3}
    deck_mats = {"M": (2.0e10, 1.0e10, 1.0e10, 0.3, 0.2, 0.3, 5.0e9, 5.0e9, 5.0e9)}
    lam = [{"thickness": 0.01, "material": mat}]
    assert G.compare_plies([(0.01, "M")], deck_mats, lam) == []
    assert G.compare_plies([(0.011, "M")], deck_mats, lam)[0].startswith("ply 0 t:")
    assert G.compare_plies([(0.01, "M"), (0.01, "M")], deck_mats, lam) == ["ply count 2 != 1"]
    swapped = {"M": (1.0e10, 2.0e10, 1.0e10, 0.3, 0.2, 0.3, 5.0e9, 5.0e9, 5.0e9)}
    assert {d.split(":")[0] for d in G.compare_plies([(0.01, "M")], swapped, lam)} == {"ply 0 E1", "ply 0 E2"}


def test_raw_identity_flags_a_changed_array_and_a_shape_change(tmp_path):
    a = {"nodes": np.arange(6.0).reshape(2, 3), "layup_id": np.array([1, 2, 3]), "surfaces": np.array(["skin", "web"])}
    np.savez(tmp_path / "a.npz", **a)
    b = {**a, "nodes": a["nodes"] + np.array([[0, 0, 2e-3], [0, 0, 0]])}
    np.savez(tmp_path / "b.npz", **b)
    r = G.raw_identity(tmp_path / "a.npz", tmp_path / "b.npz")
    assert r["nodes"] == pytest.approx(2e-3) and r["layup_id"] == 0.0 and r["surfaces"] == 0.0
    np.savez(tmp_path / "c.npz", **{**a, "layup_id": np.array([1, 2])})
    assert G.raw_identity(tmp_path / "a.npz", tmp_path / "c.npz")["layup_id"] is None


# ------------------------------------------------------------------------------------------------ l3xm_t16_ei_fields
def test_moment_of_forces_matches_closed_forms():
    # a tip force F at z = L: M(z) = F (L - z); a uniform line load q on z in (0, L] sampled by nodes: M(z) ~ q (L - z)^2 / 2
    L, F = 10.0, 2.0
    z_st = np.array([0.0, 4.0, 9.0])
    assert E.moment_of_forces(z_st, np.array([L]), np.array([F])) == pytest.approx(F * (L - z_st))
    zn = np.linspace(0.005, L - 0.005, 1000)
    q = 3.0
    m = E.moment_of_forces(z_st, zn, np.full(zn.size, q * (L / 1000)))
    assert m == pytest.approx(q * (L - z_st) ** 2 / 2, rel=2e-3)


def test_ei_from_moment_recovers_constant_ei():
    pytest.importorskip("aeroelast.postprocess.sectional")
    L, F, EI = 60.0, 1.0e5, 2.0e9
    z = np.linspace(3.0, 57.0, 19)
    theta = F * (L * z - z**2 / 2) / EI
    np.testing.assert_allclose(E.ei_from_moment(z, theta, F * (L - z)), EI, rtol=1e-6)
    # a zero curvature gives NaN, never an infinite EI
    assert np.isnan(E.ei_from_moment(z, np.zeros_like(z), F * (L - z))).all()


def test_ei_fields_band_mean_skips_nan():
    b = E.band_mean(np.array([0.05, 0.08, 0.9, 1.0]), np.array([2.0, np.nan, 4.0, 6.0]))
    assert b[0]["n"] == 1 and b[0]["mean"] == 2.0 and b[4]["n"] == 2 and b[4]["mean"] == 5.0 and b[2]["mean"] is None


# ------------------------------------------------------------------------------------------------ l3xm_t16_ccx_s4
def test_tip_table_uses_the_dominant_component_and_magnitudes():
    a = {"LC1": [0.0, -1.02, 0.0], "LC3": [10.1, 0.0, 0.0]}
    b = {"LC1": [0.0, -1.00, 0.0], "LC3": [10.0, 0.0, 0.0]}
    t = S4.tip_table(a, b, {"LC1": 1, "LC3": 0})
    assert t["LC1"] == pytest.approx(2.0) and t["LC3"] == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------------ l3xm_t16_geometry
def test_principal_extents_of_a_rotated_ellipse_and_yaml_size():
    import l3xm_t16_geometry as Gm

    t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
    ang = np.deg2rad(30.0)
    pts = np.column_stack([2.0 * np.cos(t), 0.5 * np.sin(t)]) @ np.array([[np.cos(ang), np.sin(ang)], [-np.sin(ang), np.cos(ang)]])
    major, minor = Gm.principal_extents(pts)
    assert major == pytest.approx(4.0, rel=1e-3) and minor == pytest.approx(1.0, rel=1e-3)
    outer = {"chord": {"grid": [0.0, 1.0], "values": [4.0, 1.0]}, "rthick": {"grid": [0.0, 1.0], "values": [0.5, 0.2]}}
    assert Gm.yaml_size(outer, 0.5) == pytest.approx((2.5, 2.5 * 0.35))
