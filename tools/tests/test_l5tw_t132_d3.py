"""L5 T132 (odd/tasks/l5-two-way.md T132, S24, L302; pre-set ``logs/l5_twoway/t132/README.md``): the pure arithmetic of ``tools/l5tw_t132_d3.py``.

The order combinatorics of the three twist increments (eight profiles, four values per term, interactions), the chord-line rotation read on a flat cut (a synthetic rigid motion and a synthetic
panel-only rotation), the K(6,6) scaling of a BeamDyn blade table, the torsion-only twist prediction and the twist-quadratic response model of the predictions.
"""

import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t132_d3 as K  # noqa: E402

N, L, R = K.TERMS


# ---- order combinatorics ---------------------------------------------------------------------------------------------
def additive(a, gamma_nr=0.0, gamma_nlr=0.0, d0=-12.0):
    """D of every subset: additive terms ``a`` plus a pure N x R interaction and a pure triple interaction."""
    out = {}
    for s in K.subsets():
        v = d0 + sum(a[t] for t in s)
        if N in s and R in s:
            v += gamma_nr
        if len(s) == 3:
            v += gamma_nlr
        out[s] = v
    return out


def test_subsets_are_the_eight_subsets_of_the_three_terms_and_keys_are_canonical():
    s = K.subsets()
    assert len(s) == 8 and len(set(s)) == 8
    assert s[0] == frozenset() and s[-1] == frozenset(K.TERMS)
    assert (
        K.key(frozenset((R, N))) == "N+R"
        and K.key(frozenset()) == "0"
        and K.key(frozenset(K.TERMS)) == "N+L+R"
    )


def test_profiles_are_base_plus_the_subset_of_increments_and_the_ends_are_the_named_states():
    z = np.linspace(0.0, 1.0, 5)
    bdnl, bdlin, box, cut = -3.0 * z, -2.0 * z, -1.5 * z + 0.1 * z**2, -1.7 * z
    p = K.profiles(bdnl, bdlin, box, cut)
    assert np.allclose(p[frozenset()], bdnl) and np.allclose(p[frozenset((N,))], bdlin)
    assert np.allclose(p[frozenset((N, L))], box) and np.allclose(p[frozenset(K.TERMS)], cut)
    assert np.allclose(p[frozenset((L,))], bdnl + (box - bdlin))
    assert np.allclose(p[frozenset((R,))], bdnl + (cut - box))
    assert np.allclose(p[frozenset((N, R))], bdlin + (cut - box))
    assert np.allclose(p[frozenset((L, R))], cut + (bdnl - bdlin))


def test_an_additive_response_gives_zero_spread_and_zero_interactions():
    d = additive({N: 1.8, L: 1.9, R: -1.7})
    for t, a in ((N, 1.8), (L, 1.9), (R, -1.7)):
        tv = K.term_values(d, t)
        assert len(tv["values"]) == 4 and all(abs(v - a) < 1e-12 for v in tv["values"].values())
        assert tv["spread"] < 1e-12
    inter = K.interactions(d)
    assert all(abs(v) < 1e-12 for k, v in inter.items() if "+" in k)
    assert abs(inter["N"] - 1.8) < 1e-12


def test_a_pair_interaction_is_the_spread_of_its_two_members_and_leaves_the_third_alone():
    d = additive({N: 1.8, L: 1.9, R: -1.7}, gamma_nr=0.3)
    tn, tl, tr = (K.term_values(d, t) for t in (N, L, R))
    assert tn["values"]["0"] == pytest.approx(1.8) and tn["values"]["L"] == pytest.approx(1.8)
    assert tn["values"]["R"] == pytest.approx(2.1) and tn["values"]["L+R"] == pytest.approx(2.1)
    assert (
        tn["spread"] == pytest.approx(0.3)
        and tr["spread"] == pytest.approx(0.3)
        and tl["spread"] == pytest.approx(0.0, abs=1e-12)
    )
    inter = K.interactions(d)
    assert (
        inter["N+R"] == pytest.approx(0.3)
        and inter["N+L"] == pytest.approx(0.0, abs=1e-12)
        and inter["N+L+R"] == pytest.approx(0.0, abs=1e-12)
    )
    assert tn["mean_over_orders"] == pytest.approx(1.8 + 0.15)


def test_the_triple_interaction_is_separated_from_the_pairs():
    d = additive({N: 1.0, L: 2.0, R: -1.0}, gamma_nr=0.2, gamma_nlr=-0.05)
    inter = K.interactions(d)
    assert inter["N+R"] == pytest.approx(0.2) and inter["N+L+R"] == pytest.approx(-0.05)
    assert K.term_values(d, L)["spread"] == pytest.approx(0.05)


def test_every_order_telescopes_to_the_same_total_and_the_order_mean_sums_to_it():
    rng = np.random.default_rng(3)
    d = {s: float(rng.normal()) for s in K.subsets()}
    total = d[frozenset(K.TERMS)] - d[frozenset()]
    orders = K.order_table(d)
    assert len(orders) == 6
    for o in orders:
        assert sum(o["values"].values()) == pytest.approx(total)
    assert sum(K.term_values(d, t)["mean_over_orders"] for t in K.TERMS) == pytest.approx(total)
    # the mean over the six orders weights the values at 0 / one other / one other / both others as 2 : 1 : 1 : 2
    tv = K.term_values(d, N)["values"]
    assert K.term_values(d, N)["mean_over_orders"] == pytest.approx(
        (2 * tv["0"] + tv["L"] + tv["R"] + 2 * tv["L+R"]) / 6
    )


def test_term_values_refuses_an_incomplete_set():
    d = additive({N: 1.0, L: 1.0, R: 1.0})
    del d[frozenset((L,))]
    with pytest.raises(KeyError):
        K.term_values(d, N)


# ---- the chord-line read on a flat cut -------------------------------------------------------------------------------
def tube(n_ring=40, zs=(0.0, 0.7, 1.5, 2.1), chord=3.0, thick=0.4, tilt=0.0):
    """A closed section with a blunt nose at x = 0 and a sharp tail at x = chord, extruded along z in quads; ``tilt`` shears the rings so that no ring is planar."""
    s = np.linspace(0.0, 2.0 * np.pi, n_ring, endpoint=False)
    x = 0.5 * chord * (1.0 + np.cos(s))  # s = 0 is the tail (x = chord), s = pi the nose (x = 0)
    y = thick * np.sin(s) * (1.0 - x / chord) ** 0.5 * 2.0
    pts, quads = [], []
    for k, z in enumerate(zs):
        pts += [(xi, yi, z + tilt * xi) for xi, yi in zip(x, y, strict=True)]
        if k:
            for i in range(n_ring):
                j = (i + 1) % n_ring
                quads.append(
                    ((k - 1) * n_ring + i, (k - 1) * n_ring + j, k * n_ring + j, k * n_ring + i)
                )
    return np.array(pts, float), np.array(quads, int)


SPAN = np.array([0.0, 0.0, 1.0])


@pytest.mark.parametrize("mode", ["principal", "farthest"])
@pytest.mark.parametrize("tilt", [0.0, 0.05])
def test_chord_line_reads_a_rigid_motion_as_its_rotation_about_the_span(mode, tilt):
    X, quads = tube(tilt=tilt)
    theta = np.array([0.011, -0.02, 0.0137])  # bending about x and y plus a rotation about the span
    U = np.array([0.3, -0.2, 0.05]) + np.cross(theta, X - np.array([1.0, 0.2, 0.4]))
    op = K.chord_line_operator(X, quads, SPAN, 1.0, mode=mode)
    assert op is not None
    assert float(np.sum(op["gains"] * U[op["nodes"]])) == pytest.approx(theta[2], abs=1e-12)
    assert op["chord_m"] == pytest.approx(3.0, rel=2e-2)


def test_chord_line_reads_a_panel_only_rotation_as_psi_times_the_lever_share():
    X, quads = tube()
    psi, hinge = (
        0.02,
        np.array([1.8, 0.0, 0.0]),
    )  # the aft panel (x > 1.8) rotates about the span through the hinge, the rest stays
    U = np.where((X[:, 0] > hinge[0])[:, None], np.cross(psi * SPAN, X - hinge), 0.0)
    op = K.chord_line_operator(X, quads, SPAN, 1.0, mode="principal")
    got = float(np.sum(op["gains"] * U[op["nodes"]]))
    le, te = np.array(op["end_a"]), np.array(op["end_b"])
    if le[0] > te[0]:
        le, te = te, le
    c = te - le
    want = psi * float(c[:2] @ (te - hinge)[:2]) / float(c[:2] @ c[:2])
    assert got == pytest.approx(want, rel=1e-12)
    assert got == pytest.approx(
        psi * (1.0 - 1.8 / 3.0), rel=2e-2
    )  # the nose at x = 0 and the tail at x = 3 on the chord line: psi (1 - x_h / c)
    # the wall-length affine fit of the same cut (the flat-cut functional) reads less of the same panel rotation than the chord line does
    flat = K.affine_cut_rotation(X, quads, SPAN, 1.0, U)
    assert 0.0 < flat < got


def test_affine_cut_rotation_reads_a_rigid_rotation_exactly():
    X, quads = tube(tilt=0.03)
    theta = np.array([0.004, 0.003, -0.021])
    U = np.cross(theta, X)
    assert K.affine_cut_rotation(X, quads, SPAN, 1.2, U) == pytest.approx(theta[2], abs=1e-12)


def test_chord_line_returns_none_where_nothing_is_cut():
    X, quads = tube()
    assert K.chord_line_operator(X, quads, SPAN, 5.0) is None


def test_chord_line_accepts_triangles_marked_with_minus_one():
    X, quads = tube()
    tris = np.concatenate(
        [
            np.column_stack([quads[:, :3], -np.ones(len(quads), int)]),
            np.column_stack([quads[:, [0, 2, 3]], -np.ones(len(quads), int)]),
        ]
    )
    theta = np.array([0.0, 0.0, 0.01])
    U = np.cross(theta, X)
    op = K.chord_line_operator(X, tris, SPAN, 1.0)
    assert float(np.sum(op["gains"] * U[op["nodes"]])) == pytest.approx(0.01, abs=1e-12)


# ---- K(6,6) of a BeamDyn blade table ---------------------------------------------------------------------------------
def blade_text(etas=(0.0, 0.5, 1.0)):
    head = [
        " ------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------",
        "test",
        " ---- BLADE PARAMETERS",
        f"{len(etas)}   station_total    - n",
        " 1   damp_type",
        "  ---- DAMPING",
        "   mu1 mu2",
        "   (-) (-)",
        "\t 0.1 0.2 0.3 0.4 0.5 0.6",
        "------ Modal",
        "1   n_modes",
        "0.0",
        " ---- DISTRIBUTED PROPERTIES",
    ]
    body = []
    for k, e in enumerate(etas):
        body.append(f"\t {e:.6f} ")
        for i in range(6):
            body.append(
                "\t " + " \t ".join(f"{(k + 1) * 1e6 * (1 + i) + 1e3 * j:.16e}" for j in range(6))
            )
        body.append("")
        for i in range(6):
            body.append(
                "\t " + " \t ".join(f"{(k + 1) * 10.0 * (1 + i) + j:.16e}" for j in range(6))
            )
        body.append("")
    return "\n".join(head + body) + "\n"


def test_scale_k66_changes_the_torsion_diagonal_of_every_station_and_nothing_else():
    src = blade_text()
    out = K.scale_k66(src, lambda eta: 0.8 + 0.1 * eta)
    eta0, k0, m0 = K.read_blade_tables(src)
    eta1, k1, m1 = K.read_blade_tables(out)
    assert np.array_equal(eta0, eta1) and np.array_equal(m0, m1)
    ratio = k1 / k0
    mask = np.zeros((6, 6), bool)
    mask[5, 5] = True
    assert np.array_equal(k1[:, ~mask], k0[:, ~mask])
    assert np.allclose(ratio[:, 5, 5], [0.8, 0.85, 0.9], rtol=1e-14)
    assert out.splitlines()[:13] == src.splitlines()[:13]  # the header is byte-equal
    assert K.scale_k66(src, lambda eta: 1.0) == src  # ratio 1 returns the file byte for byte


def test_ratio_profile_interpolates_inside_the_band_and_is_one_outside():
    f = K.ratio_profile([0.2, 0.5, 0.85], [0.6, 1.1, 0.9], band=(0.2, 0.85))
    assert (
        f(0.1) == 1.0
        and f(0.9) == 1.0
        and f(0.2) == pytest.approx(0.6)
        and f(0.35) == pytest.approx(0.85)
        and f(0.85) == pytest.approx(0.9)
    )
    g = K.ratio_profile([0.2, 0.5, 0.85], [0.6, 1.1, 0.9], band=None)
    assert g(0.1) == pytest.approx(0.6) and g(0.95) == pytest.approx(
        0.9
    )  # held at the end stations


# ---- the torsion-only twist prediction of M3 -------------------------------------------------------------------------
def test_a_uniform_stiffness_ratio_scales_the_twist_by_its_inverse():
    z = np.linspace(0.0, 117.0, 60)
    theta = -3.0 * (z / 117.0) ** 2
    d = K.torsion_only_twist_change(z, theta, lambda eta: 1.25, z_tip=117.0)
    assert np.allclose(d, theta * (1.0 / 1.25 - 1.0), atol=1e-12)


def test_a_stiffness_change_outboard_of_a_station_does_not_move_the_twist_at_that_station():
    z = np.linspace(0.0, 100.0, 201)
    theta = -2.0 * (z / 100.0)
    d = K.torsion_only_twist_change(z, theta, lambda eta: 0.5 if eta > 0.6 else 1.0, z_tip=100.0)
    assert abs(d[z <= 60.0]).max() < 1e-12
    assert d[-1] == pytest.approx(-2.0 * 0.4 * (1.0 / 0.5 - 1.0), rel=2e-2)


# ---- kernels: the linear one (T130 addendum's) and the twist-quadratic one of the M1 prediction ----------------------
def test_linear_kernel_fit_reproduces_its_own_data_and_is_additive():
    z = np.linspace(0.0, 117.0, 50)
    x = z / z[-1]
    w = K.trapz_weights(z)
    k_true = 0.01 + 0.03 * x
    p1, p2 = 0.3 * x, 0.5 * x**2
    coef = K.fit_linear_kernel(
        z, [p1, p2], [float(np.sum(w * k_true * p1)), float(np.sum(w * k_true * p2))]
    )
    assert np.allclose(coef, [0.01, 0.03])
    assert K.apply_linear_kernel(z, coef, p1 + p2) == pytest.approx(
        K.apply_linear_kernel(z, coef, p1) + K.apply_linear_kernel(z, coef, p2)
    )


def test_quadratic_response_fit_recovers_a_synthetic_response_and_its_pair_interaction():
    z = np.linspace(0.0, 117.0, 50)
    x = z / z[-1]
    w = K.trapz_weights(z)
    a0, a1, b0 = 0.02, 0.01, -0.004
    resp = lambda th: float(np.sum(w * ((a0 + a1 * x) * th + b0 * th**2)))  # noqa: E731
    base = -1.5 * x
    profs = [base + 0.4 * x**2, base - 0.3 * x, base + 0.2 * np.sin(3 * x), base + 0.5 * x**3]
    coef = K.fit_quadratic_response(z, base, profs, [resp(p) - resp(base) for p in profs])
    assert np.allclose(coef, [a0, a1, b0], rtol=1e-8)
    dx, dy = 0.3 * x, -0.2 * x**2
    inter = resp(base + dx + dy) - resp(base + dx) - resp(base + dy) + resp(base)
    assert K.quadratic_pair_interaction(z, coef, dx, dy) == pytest.approx(inter)
    assert K.apply_quadratic_response(z, coef, base, base + dx) == pytest.approx(
        resp(base + dx) - resp(base)
    )


# ---- judging against a written prediction (no tolerance of this task) ------------------------------------------------
def test_judge_range_is_inside_or_outside_with_the_distance():
    assert K.judge_range(0.1, 0.0, 0.2)["verdict"] == "HIT"
    j = K.judge_range(0.25, 0.0, 0.2)
    assert j["verdict"] == "MISS" and j["miss_by"] == pytest.approx(0.05)
    assert K.judge_range(-0.1, 0.2, 0.0)["miss_by"] == pytest.approx(-0.1)


def test_orders_enumerate_all_permutations():
    assert sorted(K.ORDERS) == sorted(itertools.permutations(K.TERMS))
