"""T123 pure functions: the flat cut as a linear functional, its panel split, the load weights, the convergence labels."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t122_read as R122
import l5tw_t123 as T

SPAN = np.array([0.0, 0.0, 1.0])


def tube(nc=24, nz=9, a=2.0, b=0.4, dz=0.2, wave=0.0):
    """Elliptic tube (skin) with crooked node rows (``wave`` [m]) and two flat webs at x = -0.5, +0.7."""
    th = 2 * np.pi * np.arange(nc) / nc
    X = np.array([[a * np.cos(t), b * np.sin(t), k * dz + wave * np.sin(3 * t)] for k in range(nz) for t in th])
    skin = np.array([[k * nc + i, k * nc + (i + 1) % nc, (k + 1) * nc + (i + 1) % nc, (k + 1) * nc + i] for k in range(nz - 1) for i in range(nc)])
    web = []
    n0 = len(X)
    pts = []
    for x in (-0.5, 0.7):
        y = b * np.sqrt(1 - (x / a) ** 2)
        s = n0 + len(pts)
        pts += [[x, yy, k * dz] for k in range(nz) for yy in (-y, y)]
        web += [[s + 2 * k, s + 2 * k + 1, s + 2 * k + 3, s + 2 * k + 2] for k in range(nz - 1)]
    return np.vstack([X, pts]), skin, np.array(web)


def rigid(X, th=0.01, t=(0.3, -0.2, 0.1)):
    return np.column_stack([-th * X[:, 1], th * X[:, 0], 0 * X[:, 0]]) + np.array(t)


def test_cut_reads_a_rigid_rotation_exactly_on_crooked_rows():
    X, skin, web = tube(wave=0.15)
    c = T.cut_operator(X, skin, SPAN, 0.77)
    assert np.degrees(0.01) == pytest.approx(T.cut_read(c, rigid(X)), abs=1e-12)


def test_cut_equals_t122_on_a_general_field():
    X, skin, web = tube(wave=0.1)
    U = np.random.default_rng(0).standard_normal(X.shape)
    for z in (0.33, 0.77, 1.21):
        assert T.cut_read(T.cut_operator(X, skin, SPAN, z), U) == pytest.approx(R122.cut_twist(X, U, skin, SPAN, [z])["deg"][0], abs=1e-9)


def test_cut_takes_triangles():
    X, skin, web = tube()
    tri = np.vstack([np.column_stack([skin[:, [0, 1, 2]], -np.ones(len(skin), int)]), np.column_stack([skin[:, [0, 2, 3]], -np.ones(len(skin), int)])])
    assert T.cut_read(T.cut_operator(X, tri, SPAN, 0.77), rigid(X)) == pytest.approx(np.degrees(0.01), abs=1e-12)


def test_split_is_exact_and_puts_a_te_bump_on_its_side():
    X, skin, web = tube(nc=60)
    c = T.cut_operator(X, skin, SPAN, 0.77)
    fr = T.cut_regions(c, X, web, SPAN, 0.77)
    U = rigid(X)
    s = T.split_twist(c, fr, U)
    assert s["box"] == pytest.approx(np.degrees(0.01), abs=1e-10)
    assert max(abs(s[k]) for k in T.PARTS[1:]) < 1e-10
    up = (X[:, 0] < -0.8) & (X[:, 1] > 0.05)
    U[up, 1] += 0.05
    s = T.split_twist(c, fr, U)
    assert abs(s["te_suction"]) > 1e-3 and abs(s["te_pressure"]) < 1e-9 and abs(s["le"]) < 1e-9
    assert sum(s[k] for k in T.PARTS) == pytest.approx(T.cut_read(c, U), abs=1e-10)
    assert s["te_suction_max_m"] == pytest.approx(0.05, rel=1e-6)


def test_regions_none_without_webs():
    X, skin, web = tube()
    c = T.cut_operator(X, skin, SPAN, 0.77)
    assert T.cut_regions(c, X, web[:0], SPAN, 0.77) is None


def test_projected_weights_drop_the_spanwise_part():
    X = np.array([[0, 0, 0], [1, 0, 1], [1, 1, 0], [0, 1, 0]], float)
    e = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
    w = T.projected_weights(np.arange(4), e, X, SPAN)
    assert np.allclose(w, 1.0)


def test_pressure_weight_is_front_loaded_and_bounded():
    xi = np.linspace(0, 1, 101)
    g = T.pressure_weight(xi)
    assert np.all(np.diff(g) <= 1e-12) and np.isfinite(g).all() and g[-1] == pytest.approx(0.0) and g[25] == pytest.approx(np.sqrt(3.0))


def test_height_labels():
    m = list(T.MESHES)
    q = dict.fromkeys(m, 2.0)
    assert T.height_label(q, 0.02)["label"] == "ALL MESHES"
    q["N15_S30"] = 2.5
    assert T.height_label(q, 0.02)["label"] == "FOUR FINEST"
    q["N40_S30"] = 2.1
    r = T.height_label(q, 0.02)
    assert r["label"] == "NOT CONVERGED" and r["d_chord"] == pytest.approx(0.1) and r["spread"] == pytest.approx(0.5)
    q["N20_S25"] = np.nan
    assert T.height_label(q, 0.02)["label"] == "NOT EVALUABLE"


def test_finest_label_also_need_the_fine_meshes_together():
    q = dict.fromkeys(T.MESHES, 2.0)
    q["N20_S25"] = q["N20_S30"] = 2.1  # both last differences vanish, but the c/20 and c/30 meshes disagree
    assert T.height_label(q, 0.02)["label"] == "NOT CONVERGED"


def test_bands():
    assert T.strict_band(-4.0) == pytest.approx(0.04) and T.strict_band(0.2) == pytest.approx(0.01)


def test_contiguous_spans():
    z = np.array([85, 86, 87, 88, 89.0])
    assert T.contiguous(z, [True, True, False, True, True]) == [(85.0, 86.0), (88.0, 89.0)]
    assert T.contiguous(z, [False] * 5) == []


def test_membrane_deflection_limits():
    D, A, b = 100.0, 5e7, 1.0
    lin = T.strip_deflection(1e-3, b, D, A, clamped=False)
    assert lin["nonlinear_m"] == pytest.approx(lin["linear_m"], rel=1e-3) and lin["linear_m"] == pytest.approx(5 * 1e-3 / (384 * D))
    big = T.strip_deflection(1e4, b, D, A, clamped=False)
    assert big["nonlinear_m"] < 0.2 * big["linear_m"]
    # membrane limit: w = b (3 p b / (64 A))^(1/3)
    assert big["nonlinear_m"] == pytest.approx((3 * 1e4 / (64 * A)) ** (1 / 3), rel=0.05)


def test_state_recorder_saves_the_accepted_state():
    class Rust:
        def assemble_fint(self, u, nl):
            return u * 2

        def other(self):
            return 7

    seen = []
    r = T.RustObserver(Rust(), lambda lam, u: seen.append((lam, u.copy())), budget_s=1e9)
    r.assemble_fint(np.array([1.0]), True)
    r.accepted(0.5)
    r.assemble_fint(np.array([3.0]), True)
    r.assemble_fint(np.array([4.0]), True)
    assert len(seen) == 1 and seen[0][0] == 0.5 and seen[0][1][0] == 3.0 and r.other() == 7
    r.budget_s = -1.0
    with pytest.raises(T.BudgetError):
        r.assemble_fint(np.array([4.0]), True)


def test_step_tracker_follows_the_solver_and_stops_after_eight_halvings():
    s = T.StepTracker(40, max_halvings=8)
    assert s.trial == pytest.approx(0.025)
    s.accept(0.025)
    assert s.trial == pytest.approx(0.05)
    s.fail()
    assert s.trial == pytest.approx(0.0375) and not s.spent
    for _ in range(7):
        s.fail()
    assert s.spent


def test_te_sides_follow_the_wall_on_a_cambered_blunt_section():
    """Upper and lower wall of a strongly cambered trailing cell with a blunt edge: each side keeps its whole wall."""
    x = np.linspace(-2.0, 1.0, 31)
    camber = -0.5 * ((x + 0.5) / 1.5) ** 2 * (x < -0.5)
    half = 0.03 + 0.12 * (x + 2.0)
    ring = np.vstack([np.column_stack([x, camber + half]), np.column_stack([x[::-1], (camber - half)[::-1]])])
    n, nz = len(ring), 4
    X = np.array([[*p, 0.2 * k] for k in range(nz) for p in ring])
    skin = np.array([[k * n + i, k * n + (i + 1) % n, (k + 1) * n + (i + 1) % n, (k + 1) * n + i] for k in range(nz - 1) for i in range(n)])
    web, pts = [], []
    for xw in (-0.5, 0.5):
        h = 0.03 + 0.12 * (xw + 2.0)
        s = len(X) + len(pts)
        pts += [[xw, y, 0.2 * k] for k in range(nz) for y in (-h, h)]
        web += [[s + 2 * k, s + 2 * k + 1, s + 2 * k + 3, s + 2 * k + 2] for k in range(nz - 1)]
    X = np.vstack([X, pts])
    c = T.cut_operator(X, skin, SPAN, 0.33)
    reg = T.cut_regions(c, X, np.array(web), SPAN, 0.33)["region"]
    up, lo = c["w"][reg == "te_suction"].sum(), c["w"][reg == "te_pressure"].sum()
    assert 1.4 < up < 1.8 and 1.4 < lo < 1.8
