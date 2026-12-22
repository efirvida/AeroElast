"""L5 T90b: the pure part of tools/l5tw_t90_blend.py (master resampling to a common parametrisation, the outline t/c read, the derived yaml).  SONATA itself is exercised by the job, not here."""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t90_blend as B  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def naca4(m: float, p: float, t: float, n_side: int, spacing: str = "cosine", closed_te: bool = False) -> np.ndarray:
    """Exact NACA 4-digit surface (open TE unless closed_te), listed TE (upper) -> LE -> TE (lower), n_side + 1 points per side sharing the LE; upper side first."""
    u = np.linspace(0.0, 1.0, n_side + 1)
    x = 0.5 * (1 - np.cos(np.pi * u)) if spacing == "cosine" else u**1.7
    a4 = -0.1036 if closed_te else -0.1015
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 + a4 * x**4)
    if m == 0.0:
        yc, dyc = np.zeros_like(x), np.zeros_like(x)
    else:
        yc = np.where(x < p, m / p**2 * (2 * p * x - x**2), m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * x - x**2))
        dyc = np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p) ** 2 * (p - x))
    th = np.arctan(dyc)
    xu, yu = x - yt * np.sin(th), yc + yt * np.cos(th)
    xl, yl = x + yt * np.sin(th), yc - yt * np.cos(th)
    upper = np.stack([xu, yu], 1)[::-1]  # TE -> LE
    lower = np.stack([xl, yl], 1)[1:]  # LE (shared, dropped) -> TE
    return np.vstack([upper, lower])


def exact_tc(t: float, closed_te: bool = False) -> float:
    """Maximum thickness / chord of the symmetric NACA 4-digit polynomial (2 max y_t), dense in x."""
    x = 0.5 * (1 - np.cos(np.pi * np.linspace(0.0, 1.0, 200001)))
    a4 = -0.1036 if closed_te else -0.1015
    return float(2 * np.max(5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 + a4 * x**4)))


def test_resample_gives_the_same_count_and_the_same_le_index_for_masters_of_different_lists():
    a = naca4(0.0, 0.4, 0.12, 99)  # 199 points, LE at 99
    b = naca4(0.04, 0.4, 0.30, 128, spacing="power")  # 257 points, LE at 128 and another x distribution
    ra, _ = B.resample_master(a, n=201, i_le=100)
    rb, _ = B.resample_master(b, n=201, i_le=100)
    assert ra.shape == rb.shape == (201, 2)
    assert int(np.argmin(ra[:, 0])) == int(np.argmin(rb[:, 0])) == 100
    np.testing.assert_allclose(ra[:, 0], rb[:, 0], atol=2e-3)  # the open TEs of the two NACA surfaces end at x = 1 - O(t^2): same distribution to the TE offset


def test_resample_common_chordwise_distribution_is_exact_for_equal_end_points():
    a = naca4(0.0, 0.4, 0.12, 99, closed_te=True)
    b = naca4(0.04, 0.4, 0.30, 128, spacing="power", closed_te=True)
    ra, _ = B.resample_master(a, n=201, i_le=100)
    rb, _ = B.resample_master(b, n=201, i_le=100)
    # camber moves the points of the lower / upper surface by up to t sin(theta): the LE x and TE x of b differ from a's at the 1e-3 level
    assert np.max(np.abs(ra[:, 0] - rb[:, 0])) < 2e-3


def test_resample_preserves_the_shape_to_the_level_of_the_point_spacing():
    a = naca4(0.02, 0.4, 0.15, 99)
    ra, info = B.resample_master(a, n=201, i_le=100)
    assert info["max_dev_new_to_old"] <= info["max_spacing_old"]
    assert info["max_dev_old_to_new"] <= info["max_spacing_new"]
    # against the exact surface (dense), the resampled points stay within 3e-4 of the chord
    dense = naca4(0.02, 0.4, 0.15, 20000)
    from scipy.spatial import cKDTree

    d, _ = cKDTree(dense).query(ra)
    assert d.max() < 3e-4


def test_index_pairing_of_unequal_lists_thins_the_blend_and_resampling_removes_it():
    a = naca4(0.0, 0.4, 0.30, 99)
    b = naca4(0.0, 0.4, 0.24, 128, spacing="power")
    mean = 0.5 * (exact_tc(0.30) + exact_tc(0.24))
    index_blend = B.index_blend(a, b, 0.5)
    ra, _ = B.resample_master(a, n=201, i_le=100)
    rb, _ = B.resample_master(b, n=201, i_le=100)
    fixed = B.index_blend(ra, rb, 0.5)
    assert B.outline_tc(index_blend) < mean * 0.99  # the mechanism of T90 section 5: unequal lists blend thinner than the mean thickness
    assert abs(B.outline_tc(fixed) - mean) < 0.002 * mean


@pytest.mark.parametrize("angle_deg,scale,reverse,shift", [(0.0, 1.0, False, 0), (17.0, 4.3, False, 0), (-33.0, 0.8, True, 57), (95.0, 2.0, True, 311)])
def test_outline_tc_is_invariant_to_rotation_scale_orientation_and_start_point(angle_deg, scale, reverse, shift):
    pts = naca4(0.0, 0.4, 0.12, 400, closed_te=True)
    th = np.radians(angle_deg)
    rot = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    q = (pts @ rot.T) * scale + np.array([3.0, -2.0])
    if reverse:
        q = q[::-1]
    q = np.roll(q, shift, axis=0)
    assert B.outline_tc(q) == pytest.approx(exact_tc(0.12, closed_te=True), abs=5e-4)


def test_outline_tc_blunt_trailing_edge_uses_the_chord_to_the_te_midpoint():
    pts = naca4(0.0, 0.4, 0.24, 400)  # open TE, thickness at x = 1 is about 0.0025
    assert B.outline_tc(pts) == pytest.approx(exact_tc(0.24), abs=5e-4)


def test_unit_chord_frame_puts_le_at_the_origin_and_te_midpoint_at_one():
    pts = naca4(0.04, 0.4, 0.15, 400)
    th = np.radians(25.0)
    rot = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    u, chord = B.unit_chord_frame((pts @ rot.T) * 3.0 + 5.0)
    assert chord == pytest.approx(3.0, rel=1e-3)
    assert u[:, 0].min() == pytest.approx(0.0, abs=1e-3) and u[:, 0].max() == pytest.approx(1.0, abs=2e-3)


def test_hausdorff_of_two_samplings_of_one_curve_is_small():
    a = naca4(0.02, 0.4, 0.15, 150)
    b = naca4(0.02, 0.4, 0.15, 90, spacing="power")
    assert B.hausdorff(a, b) < 3e-3


def test_derived_yaml_changes_only_the_airfoil_coordinates_and_leaves_the_source_untouched(tmp_path):
    sha = hashlib.sha256(YAML.read_bytes()).hexdigest()
    dst = tmp_path / "derived.yaml"
    rep = B.derive_yaml(YAML, dst, n=201, i_le=100)
    assert hashlib.sha256(YAML.read_bytes()).hexdigest() == sha
    a, b = yaml.safe_load(YAML.read_text()), yaml.safe_load(dst.read_text())
    for doc in (a, b):
        for af in doc["airfoils"]:
            af["coordinates"] = None
    assert a == b
    der = yaml.safe_load(dst.read_text())
    for af in der["airfoils"]:
        xy = np.stack([af["coordinates"]["x"], af["coordinates"]["y"]], 1)
        assert xy.shape == (201, 2) and int(np.argmin(xy[:, 0])) == 100
    names = {r["name"] for r in rep["masters"]}
    assert {"FFA-W3-330blend", "FFA-W3-270blend", "FFA-W3-241"} <= names
    for r in rep["masters"]:
        assert r["max_dev_new_to_old"] <= 2.0 * r["max_spacing_old"] and r["max_dev_old_to_new"] <= 2.0 * r["max_spacing_old"], r["name"]
    xs = np.array([af["coordinates"]["x"] for af in der["airfoils"] if af["name"] != "circular"])
    assert np.max(np.abs(xs - xs[0])) < 5e-4  # the common chordwise distribution of the real masters (ends differ by <= 5e-4)


def test_derive_yaml_refuses_to_overwrite_its_source(tmp_path):
    src = tmp_path / "s.yaml"
    src.write_text(YAML.read_text())
    with pytest.raises(ValueError, match="source"):
        B.derive_yaml(src, src, n=201, i_le=100)


def test_mesh_tc_of_a_node_cloud_inside_an_outline_equals_the_outline_tc():
    pts = naca4(0.02, 0.4, 0.21, 300, closed_te=True)
    th = np.radians(-12.0)
    rot = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    pts = (pts @ rot.T) * 4.0 + np.array([1.0, 7.0])
    rng = np.random.default_rng(3)
    c0 = pts.mean(0)
    inner = c0 + (pts[rng.integers(0, len(pts), 4000)] - c0) * rng.uniform(0.2, 1.0, (4000, 1))  # nodes strictly inside, on rays to the outline
    cloud = np.vstack([inner, pts[::7]])  # a few boundary nodes, as a mesh has
    assert B.mesh_tc(pts, cloud) == pytest.approx(B.outline_tc(pts), abs=4e-3)


def test_frame_params_reproduce_the_unit_chord_frame():
    pts = naca4(0.04, 0.4, 0.15, 400)
    le, u, v, c = B.frame_params(pts * 2.5 + 1.0)
    xy, c2 = B.unit_chord_frame(pts * 2.5 + 1.0)
    np.testing.assert_allclose(((pts * 2.5 + 1.0 - le) @ np.stack([u, v], 1)) / c, xy, atol=1e-12)
    assert c == pytest.approx(c2)


def test_sonata_driver_summary_and_arguments():
    import l5tw_t90_sonata as D

    pts = naca4(0.02, 0.4, 0.21, 300, closed_te=True) * 4.0 + np.array([1.0, 2.0])
    rng = np.random.default_rng(5)
    c0 = pts.mean(0)
    inner = c0 + (pts[rng.integers(0, len(pts), 3000)] - c0) * rng.uniform(0.3, 1.0, (3000, 1))
    rec = D.summarize(pts, np.vstack([inner, pts[::5]]))
    assert rec["chord_m"] == pytest.approx(4.0, rel=2e-3)
    assert rec["tc_outline"] == pytest.approx(B.outline_tc(pts))
    assert rec["tc_mesh"] == pytest.approx(rec["tc_outline"], abs=4e-3)
    assert D.parse_args(["outline", "a.yaml", "o.json", "0", "0.25,0.4", "400"]) == ("outline", "a.yaml", "o.json", 0, [0.25, 0.4], 400)
    with pytest.raises(SystemExit):
        D.parse_args(["outline", "a.yaml", "o.json", "7", "0.25"])  # not one of the four cutoff styles
