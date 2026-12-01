"""Pure functions of ``tools/l3xm_t16_ei_diag.py`` and ``tools/l3xm_t16_shell_variants.py`` on synthetic inputs: no mesh build, no FE solve, no result files
(odd/tasks/l3-cross-model-multiblade.md, T16, S13).  Run with ``scripts/aeroenv.sh python -m pytest tools/tests/test_l3xm_t16_ei_diag.py``."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t16_ei_diag as T  # noqa: E402
import l3xm_t16_shell_variants as V  # noqa: E402


def tube_polys(a=2.0, length=1.0, n_z=4, n_side=4):
    """Square tube of mid-line side ``a``: quads (n_side per side, n_z along z) as (4, 3) corner arrays, 4 * n_side * n_z of them."""
    corners = np.array([[-a / 2, -a / 2], [a / 2, -a / 2], [a / 2, a / 2], [-a / 2, a / 2], [-a / 2, -a / 2]])
    polys = []
    for s in range(4):
        for i in range(n_side):
            p0 = corners[s] + (corners[s + 1] - corners[s]) * i / n_side
            p1 = corners[s] + (corners[s + 1] - corners[s]) * (i + 1) / n_side
            for k in range(n_z):
                z0, z1 = length * k / n_z, length * (k + 1) / n_z
                polys.append(np.array([[*p0, z0], [*p1, z0], [*p1, z1], [*p0, z1]]))
    return polys


def test_import_has_no_side_effect():
    r = subprocess.run([sys.executable, "-c", "import l3xm_t16_ei_diag, l3xm_t16_shell_variants"], cwd=str(TOOLS), capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert r.stdout == "" and r.stderr == ""


def test_square_tube_section_properties():
    a, k = 2.0, 3.0e6
    polys = tube_polys(a)
    ei = T.section_ei(polys, np.full(len(polys), k), [0.37, 0.5])
    # EA = k * perimeter; EI = k (2 a (a/2)^2 + 2 a^3 / 12) = (2/3) k a^3 about either principal axis
    np.testing.assert_allclose(ei[:, 0], k * 4 * a, rtol=1e-12)
    np.testing.assert_allclose(ei[:, 1:], (2.0 / 3.0) * k * a**3, rtol=1e-12)


def test_rectangle_tube_flap_is_the_smaller_principal_value():
    # a wide, flat tube: width 4 (x), height 1 (y): the weak axis is x, so I about it (sum w y^2) is the smaller value
    k = 1.0e6
    w_, h_ = 4.0, 1.0
    corners = np.array([[-w_ / 2, -h_ / 2], [w_ / 2, -h_ / 2], [w_ / 2, h_ / 2], [-w_ / 2, h_ / 2], [-w_ / 2, -h_ / 2]])
    polys = []
    for s in range(4):
        for i in range(8):
            p0 = corners[s] + (corners[s + 1] - corners[s]) * i / 8
            p1 = corners[s] + (corners[s + 1] - corners[s]) * (i + 1) / 8
            polys.append(np.array([[*p0, 0.0], [*p1, 0.0], [*p1, 1.0], [*p0, 1.0]]))
    ea, lo, hi = T.section_ei(polys, np.full(len(polys), k), [0.5])[0]
    assert lo == pytest.approx(k * (2 * w_ * (h_ / 2) ** 2 + 2 * h_**3 / 12), rel=1e-12)
    assert hi == pytest.approx(k * (2 * h_ * (w_ / 2) ** 2 + 2 * w_**3 / 12), rel=1e-12)
    assert lo < hi and ea == pytest.approx(k * 2 * (w_ + h_))


def test_cut_segments_skips_nan_weight_and_elements_off_the_plane():
    polys = tube_polys(n_side=1, n_z=1)  # 4 walls, each one quad spanning z 0..1
    w = np.array([1.0, np.nan, 1.0, 1.0])
    seg_w, mid, vec = T.cut_segments(polys, w, 0.5)
    assert len(seg_w) == 3 and mid.shape == (3, 2) and vec.shape == (3, 2)
    seg_w2, _, _ = T.cut_segments(polys, np.ones(4), 1.5)  # above the tube: nothing
    assert len(seg_w2) == 0


def test_interp_ei_modes_and_hold_constant():
    z, ei = np.array([0.0, 1.0, 2.0]), np.array([100.0, 10.0, 1.0])
    assert T.interp_ei(0.5, z, ei, "lin") == pytest.approx(55.0)
    assert T.interp_ei(0.5, z, ei, "log") == pytest.approx(np.sqrt(1000.0))
    assert T.interp_ei(5.0, z, ei, "lin") == 1.0  # held constant beyond the last station
    with pytest.raises(ValueError, match="mode must be lin or log"):
        T.interp_ei(0.5, z, ei, "cubic")


def test_eb_tip_and_theta_closed_forms():
    L, F, EI = 10.0, 2.0e4, 5.0e7
    z, ei = np.array([0.0, L]), np.array([EI, EI])
    assert T.eb_tip_fine(z, ei, F, L, n=20001) == pytest.approx(F * L**3 / (3 * EI), rel=1e-6)
    th = T.eb_theta(np.array([L]), z, ei, F, L, n=20001)
    assert th[0] == pytest.approx(F * L**2 / (2 * EI), rel=1e-6)


def test_synthetic_extraction_recovers_a_constant_ei_exactly_and_a_steep_one_is_biased():
    pytest.importorskip("aeroelast.postprocess.sectional")
    L, F = 60.0, 1.0e5
    zs = np.linspace(3.0, 57.0, 19)
    z, ei = np.array([0.0, L]), np.array([2.0e9, 2.0e9])
    got = T.synthetic_extraction(zs, z, ei, F, L)
    np.testing.assert_allclose(got, 2.0e9, rtol=1e-5)  # theta is quadratic: the local quadratic fit is exact
    steep = np.exp(np.interp(np.linspace(0, L, 13), [0, 40, L], [np.log(1e9), np.log(1e7), np.log(1e4)]))
    zz = np.linspace(0, L, 13)
    bias = T.synthetic_extraction(zs, zz, steep, F, L, "log") / T.interp_ei(zs, zz, steep, "log")
    assert np.all(np.isfinite(bias)) and np.max(np.abs(bias - 1.0)) > 0.05  # a decaying EI is not read back faithfully near its steep part


def test_same_mesh_ignoring_key():
    a = "v2 mesh: gmsh nodes=10 elements=9 cache=0123456789abcdef env={}"
    assert T.same_mesh_ignoring_key(a, a.replace("0123456789abcdef", "fedcba9876543210"))
    assert not T.same_mesh_ignoring_key(a, a.replace("nodes=10", "nodes=11"))


def test_chain_is_an_exact_identity():
    rng = np.random.default_rng(3)
    shell, lin, fine, clt, syn = (rng.uniform(0.5, 2.0, 7) for _ in range(5))
    f = T.chain(shell, lin, fine, clt, syn)
    np.testing.assert_allclose(f["sampling"] * f["section"] * f["method"] * f["response"], f["total"], rtol=1e-13)
    np.testing.assert_allclose(f["total"], shell / lin, rtol=1e-13)


def test_band_means_geometric_arithmetic_and_skips():
    frac = np.array([0.05, 0.08, 0.15, 0.3, 0.9, 1.0])
    ratio = np.array([2.0, 8.0, np.nan, 1.0, -1.0, 4.0])
    b = T.band_means(frac, ratio)
    assert b[0]["n"] == 2 and b[0]["mean"] == pytest.approx(5.0) and b[0]["geomean"] == pytest.approx(4.0)
    assert b[1]["n"] == 0 and b[1]["mean"] is None  # the NaN station is skipped
    assert b[4]["n"] == 1 and b[4]["mean"] == pytest.approx(4.0)  # the non-positive one is skipped too


def test_load_sonata_stations_first_directory_wins(tmp_path):
    def station(d, eta, k44, k55, k35=0.0):
        k = np.zeros((6, 6))
        k[2, 2], k[3, 3], k[4, 4], k[5, 5], k[2, 4] = 1.0e9, k44, k55, 1.0e7, k35
        k[4, 2] = k35
        m = np.eye(6)
        fmt = lambda a: "\n".join("\t " + " \t ".join(f"{v:.16e}" for v in row) for row in a)  # noqa: E731
        p = Path(d) / f"eta_{eta:.6f}"
        p.mkdir(parents=True)
        (p / "blade_BeamDyn_Blade.dat").write_text(f"header\n DISTRIBUTED PROPERTIES\n\t {eta:.6f} \n{fmt(k)}\n\n{fmt(m)}\n")

    station(tmp_path / "a", 0.5, 8.0e7, 2.0e7)
    station(tmp_path / "b", 0.5, 1.0, 1.0)  # same eta, second directory: ignored
    station(tmp_path / "b", 0.25, 6.0e7, 3.0e7, k35=1.0e8)  # EI_flap = 3e7 - (1e8)^2 / 1e9 = 2e7
    eta, z, flap, edge, ea = T.load_sonata_stations([tmp_path / "a", tmp_path / "b"], 10.0)
    np.testing.assert_allclose(eta, [0.25, 0.5])
    np.testing.assert_allclose(z, [2.5, 5.0])
    np.testing.assert_allclose(flap, [2.0e7, 2.0e7], rtol=1e-9)
    np.testing.assert_allclose(edge, [6.0e7, 8.0e7], rtol=1e-9)  # station 0.5 comes from directory a, not from b
    np.testing.assert_allclose(ea, [1.0e9, 1.0e9])


# ------------------------------------------------------------------------------------------------ shell variants
def test_band_mean_ratio_percent_and_empty_band():
    z = np.linspace(0, 10, 11)
    b = V.band_mean_ratio(z, 1.02 * np.ones(11), np.ones(11), edges=(0.0, 0.5, 1.0), length=10.0)
    assert b == pytest.approx([2.0, 2.0])
    out = V.band_mean_ratio(z, np.ones(11), np.zeros(11), edges=(0.0, 1.0), length=10.0)
    assert np.isnan(out[0])  # zero reference mean: undefined, not infinite


def test_field_gap_is_scale_free():
    rng = np.random.default_rng(1)
    b = rng.normal(size=(50, 3))
    g = V.field_gap(1.01 * b, b)
    assert g["max_over_max"] == pytest.approx(0.01 * np.linalg.norm(b, axis=1).max() / np.linalg.norm(b, axis=1).max())
    assert g["max_node_rel"] == pytest.approx(0.01, rel=1e-9)
    assert V.field_gap(b, b)["max_over_max"] == 0.0


def test_shear_correction_wraps_and_restores_laminate():
    aeroelast = pytest.importorskip("_aeroelast")
    orig = aeroelast.Laminate
    ply = aeroelast.Ply(aeroelast.OrthotropicMaterial(4.0e10, 1.0e10, 1.0e10, 5.0e9, 5.0e9, 5.0e9, 0.3, 0.3, 0.3, 1900.0), 0.01, 0.0)
    with V.shear_correction(1.0):
        assert aeroelast.Laminate is not orig
        assert aeroelast.Laminate([ply], 5.0 / 6.0).shear_correction_factor == pytest.approx(1.0)  # the caller's factor is overridden
    assert aeroelast.Laminate is orig
    assert orig([ply], 5.0 / 6.0).shear_correction_factor == pytest.approx(5.0 / 6.0)
    with V.shear_correction(None):
        assert aeroelast.Laminate is orig
