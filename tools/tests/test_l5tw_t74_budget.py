"""L5 T74 (odd/tasks/l5-two-way.md S5 S11; user: "entonces porque no estamos corriendo todo", item "barras de error por fila que no sean de malla"): the non-mesh uncertainty budget of every S5 row.

Pure helpers of ``tools/l5tw_t74_budget.py`` on synthetic signals with a known answer (a sinusoid of period T = 60 / 7.56 s sampled on the 0.01 s window grid, the real revolution of the runs:
794 windows = 7.94 s against 7.9365 s), the definitions of the stored S5 rows (window grid, every-4th-window twist read, group of four snapshots, nodal D) pinned against the existing tools, and the
combination rule fixed in the README before any number was computed."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5_report as R5  # noqa: E402
import l5tw_t74_budget as B  # noqa: E402

T = 60.0 / 7.56
F1P = 7.56 / 60.0


def _grid(t_end=60.0, n=6000):
    return np.round(np.arange(1, n + 1) * 0.01, 6)[: int(round(t_end / 0.01))]


def _sin(t, amp=1.0, order=1, phase=0.0, mean=0.0):
    return mean + amp * np.sin(2.0 * math.pi * order * F1P * t + phase)


def test_constants_are_the_ones_fixed_before_the_run():
    assert B.T_REV == pytest.approx(T)
    assert (B.K_REV, B.T_END, B.GROUP_SNAPS, B.GROUP_SPAN) == (5, 60.0, 4, 8.0)
    assert B.TRANSIENT_CUT == pytest.approx(60.0 - 5 * T)
    assert B.COVERAGE == 2.0 and B.RESOLUTION_PP == 0.2


def test_revolution_means_are_the_stored_rev_mean_of_each_revolution_back():
    t = _grid()
    y = t**2
    m = B.rev_means(t, y, 60.0, T, 5)
    assert m.shape == (5,)
    for k in range(5):
        assert m[k] == C5.rev_mean(t, y, 60.0, T, k)  # identical arithmetic, not a re-derivation
    assert (np.diff(m) < 0).all()  # newest first: the ramp is rising in time


def test_drift_last_prev_and_trend_on_a_straight_line():
    m = np.array([5.0, 4.0, 3.0, 2.0, 1.0])  # newest first, 1 per revolution
    assert B.drift_last_prev(m) == 1.0
    tr = B.trend(m)
    assert tr["slope_per_rev"] == pytest.approx(1.0)
    assert tr["se"] == pytest.approx(0.0, abs=1e-12)
    assert tr["n"] == 5


def test_trend_standard_error_matches_the_textbook_ols_formula():
    m = np.array([0.3, -0.1, 0.4, 0.0, -0.2])
    x = np.arange(5.0)  # oldest first
    y = m[::-1]
    slope = np.polyfit(x, y, 1)[0]
    resid = y - np.polyval(np.polyfit(x, y, 1), x)
    se = math.sqrt((resid**2).sum() / 3 / ((x - x.mean()) ** 2).sum())
    tr = B.trend(m)
    assert tr["slope_per_rev"] == pytest.approx(slope)
    assert tr["se"] == pytest.approx(se)


def test_trend_needs_three_revolutions():
    with pytest.raises(ValueError):
        B.trend(np.array([1.0, 2.0]))


def test_window_means_over_one_two_three_revolutions_ending_at_t_end():
    t = _grid()
    y = np.where(t > 60.0 - 1.5 * T, 10.0, 0.0)  # the last revolution and half of the one before
    w = B.window_means(t, y, 60.0, T, (1, 2, 3))
    assert w[1] == 10.0
    assert w[2] == pytest.approx(7.5, rel=2e-3)  # 1.5 T of 2 T
    assert w[3] == pytest.approx(5.0, rel=2e-3)  # 1.5 T of 3 T
    assert w[1] == C5.rev_mean(t, y, 60.0, T, 0)


def test_exact_revolution_mean_of_a_periodic_signal_is_its_mean():
    t = _grid()
    y = _sin(t, 2.0, 1, 0.7, mean=3.0) + _sin(t, 0.5, 3, 0.1)
    assert B.exact_revolution_mean(t, y, 60.0, T, 0) == pytest.approx(3.0, abs=2e-4)
    assert B.exact_revolution_mean(t, y, 60.0, T, 2) == pytest.approx(3.0, abs=2e-4)


def test_leakage_of_794_windows_over_a_7_9365_s_revolution_is_four_tenths_of_a_permille_of_the_amplitude():
    """The stored mean takes 794 windows (7.94 s) for a revolution of 7.9365 s: 3.5 ms too long, a fraction eps = 4.4e-4 of the period (README 2.4)."""
    t = _grid()
    n = int(((t > 60.0 - T + 1e-9) & (t <= 60.0 + 1e-9)).sum())
    assert n == 794
    eps = n * 0.01 / T - 1.0
    assert eps == pytest.approx(4.4e-4, rel=0.05)
    worst = 0.0
    for ph in np.linspace(0.0, 2 * math.pi, 13):
        y = _sin(t, 1.0, 1, ph)
        worst = max(worst, abs(B.leakage(t, y, 60.0, T, 0)))
    assert worst == pytest.approx(eps / (1 + eps), rel=0.05)
    assert worst == pytest.approx(B.leak_bound({1: 1.0}, 794, T)[1], rel=0.05)


def test_leak_bound_is_the_amplitude_times_the_sinc_of_the_window_length_in_periods():
    b = B.leak_bound({1: 1.0, 2: 0.5, 3: 0.25}, 794, T)
    L = 794 * 0.01 / T
    for h, a in ((1, 1.0), (2, 0.5), (3, 0.25)):
        assert b[h] == pytest.approx(a * abs(math.sin(math.pi * h * L)) / (math.pi * h * L), rel=1e-12)
    assert b["sum"] == pytest.approx(b[1] + b[2] + b[3])
    assert B.leak_bound({1: 1.0}, 793.65, T)[1] == pytest.approx(0.0, abs=1e-4)  # an integer-period window leaks nothing


def test_harmonic_fit_recovers_amplitudes_mean_and_a_clean_residual():
    t = _grid()
    y = _sin(t, 2.0, 1, 0.3, mean=7.0) + _sin(t, 0.5, 2, 1.1) + _sin(t, 0.125, 3, -0.4)
    sel = (t > 60.0 - 5 * T) & (t <= 60.0 + 1e-9)
    h = B.harmonic_fit(t[sel], y[sel], F1P, (1, 2, 3))
    assert h["mean"] == pytest.approx(7.0, abs=2e-3)
    assert h["amp"][1] == pytest.approx(2.0, abs=2e-3)
    assert h["amp"][2] == pytest.approx(0.5, abs=2e-3)
    assert h["amp"][3] == pytest.approx(0.125, abs=2e-3)
    assert h["resid_rms"] < 2e-3


def test_harmonic_fit_leaves_a_non_harmonic_line_in_the_residual():
    t = _grid()
    y = 5.0 * np.sin(2.0 * math.pi * 0.43 * t)  # 3.4 P: not a multiple of the rotor frequency
    sel = (t > 60.0 - 5 * T) & (t <= 60.0 + 1e-9)
    h = B.harmonic_fit(t[sel], y[sel], F1P, (1, 2, 3))
    assert h["resid_rms"] == pytest.approx(5.0 / math.sqrt(2.0), rel=0.05)
    assert max(h["amp"].values()) < 0.5


def test_snapshot_group_times_tile_the_time_axis_every_8_s():
    assert B.group_times(60.0, 0) == [54.0, 56.0, 58.0, 60.0]
    assert B.group_times(60.0, 1) == [46.0, 48.0, 50.0, 52.0]
    assert B.group_times(60.0, 4) == [22.0, 24.0, 26.0, 28.0]
    assert B.group_times(10.0, 0) == [4.0, 6.0, 8.0, 10.0]
    with pytest.raises(ValueError):
        B.group_times(6.0, 1)  # a group before t = 0


def test_group_zero_is_the_snapshot_set_of_the_stored_f1_and_e1_rows():
    import l5tw_t64_ladder as T64

    assert B.group_times(60.0, 0) == list(map(float, T64.TIMES))


def test_snapshot_sampling_leak_is_the_dirichlet_factor_of_four_samples_2_s_apart():
    t = _grid()
    delta = 2.0 / T
    worst = 0.0
    for ph in np.linspace(0.0, 2 * math.pi, 25):
        y = _sin(t, 1.0, 1, ph)
        worst = max(worst, abs(B.sampling_leak(t, y, B.group_times(60.0, 0), 60.0, T)))
    expect = abs(math.sin(4 * math.pi * delta)) / (4 * abs(math.sin(math.pi * delta)))
    assert worst == pytest.approx(expect, rel=0.03)
    assert 0.007 < worst < 0.011  # about 1 % of the 1P amplitude (README 2.5)


def test_group_means_average_the_four_snapshots_of_each_group():
    vals = {float(s): float(s) for s in range(22, 62, 2)}
    m = B.group_means(vals, 60.0, 5)
    assert m[0] == pytest.approx((54 + 56 + 58 + 60) / 4)
    assert m[4] == pytest.approx((22 + 24 + 26 + 28) / 4)
    with pytest.raises(KeyError):
        B.group_means({54.0: 1.0}, 60.0, 1)


def test_kappa_of_a_uniform_axial_force_is_one_and_of_a_concentrated_one_is_root_n():
    n = 100
    ell = np.zeros((n, 3))
    ell[:, 1] = 1.0
    F = np.zeros((n, 3))
    F[:, 1] = 2.0
    assert B.kappa(ell, F) == pytest.approx(1.0)
    G = np.zeros((n, 3))
    G[0, 1] = 200.0
    assert B.kappa(ell, G) == pytest.approx(math.sqrt(n))  # the bound is attained when the force sits on one node


def test_nodal_levers_are_the_ones_of_the_stored_nodal_resultants():
    """sum(ell . F) with ell = (z', 0, -x') reproduces ``l5tw_t64_ladder.nodal_terms`` Q (the definition of the D rows)."""
    import l5tw_t64_ladder as T64

    rng = np.random.default_rng(3)
    X, U, F = rng.normal(size=(50, 3)), rng.normal(size=(50, 3)) * 0.1, rng.normal(size=(50, 3))
    center = np.array([0.0, 0.0, -3.97])
    ell_q, ell_t = B.levers(X, U, center)
    n = T64.nodal_terms(X, U, F, center)
    assert (ell_q * F).sum() == pytest.approx(n["Q"])
    assert (ell_t * F).sum() == pytest.approx(n["T"])


def test_convergence_term_is_residual_times_kappa_times_value():
    assert B.convergence_term(1e-6, 1.35, -20.0) == pytest.approx(1.35e-6 * 20.0)
    assert B.convergence_term(0.0, 1.0, 5.0) == 0.0


def test_final_residuals_take_the_last_iteration_of_each_window():
    text = (
        "  TimeWindow  Iteration  ResRel(Solid-Mesh:Displacement)  ResRel(Solid-Mesh:Force)\n"
        "     1       1   1.00000000e+00   1.00000000e+00\n"
        "     1       2   2.00000000e-07   3.00000000e-07\n"
        "     2       1   9.00000000e-01   9.00000000e-01\n"
        "     2       2   4.00000000e-01   5.00000000e-01\n"
        "     2       3   6.00000000e-08   7.00000000e-08\n"
    )
    r = B.final_residuals(text)
    assert list(r["window"]) == [1, 2]
    assert list(r["res_disp"]) == [2e-7, 6e-8]
    assert list(r["res_force"]) == [3e-7, 7e-8]
    assert list(r["n_iter"]) == [2, 3]


def test_repeatability_is_the_pair_difference_over_root_two():
    assert B.repeatability(10.0, 10.3) == pytest.approx(0.3 / math.sqrt(2.0))
    assert B.repeatability(1.0, 1.0) == 0.0


def test_combination_rule_window_terms_by_max_other_sources_in_quadrature():
    """u_W = max(u_a, u_b, u_c) (three estimates of one thing); u_row = sqrt(u_W^2 + u_d^2 + u_e^2); a missing term is reported, never counted as zero silently."""
    r = B.combine({"a": 3.0, "b": 1.0, "c": 2.0, "d": 4.0, "e": 12.0})
    assert r["u_W"] == 3.0
    assert r["u_row"] == pytest.approx(math.sqrt(9 + 16 + 144))
    assert r["missing"] == [] and r["complete"] is True
    r2 = B.combine({"a": 3.0, "b": 1.0, "c": 2.0, "d": 4.0, "e": None})
    assert r2["u_row"] == pytest.approx(5.0)
    assert r2["missing"] == ["e"] and r2["complete"] is False
    r3 = B.combine({"a": None, "b": None, "c": None, "d": None, "e": 1e-16})
    assert r3["u_W"] is None and r3["u_row"] == pytest.approx(1e-16)


def test_resolution_ratio_and_class():
    r = B.resolution(0.9, 0.3)
    assert r["ratio"] == pytest.approx(3.0) and r["resolved"] is True
    r = B.resolution(-0.4, 0.3)
    assert r["ratio"] == pytest.approx(-4 / 3) and r["resolved"] is False
    assert B.resolution(0.6, 0.3)["resolved"] is True  # |ratio| = 2 is the coverage factor: resolved
    with pytest.raises(ZeroDivisionError):
        B.resolution(1.0, 0.0)


def test_reproduction_gate_is_relative_and_reports_failure():
    ok = B.gate_reproduce(15.234837947103273, 15.234837947103273 * (1 + 1e-12), 1e-9)
    assert ok["pass"] is True
    bad = B.gate_reproduce(15.2, 15.3, 1e-9)
    assert bad["pass"] is False and bad["rel"] == pytest.approx(abs(15.2 / 15.3 - 1))
    assert B.GATE_REL == 1e-9


# --------------------------------------------------------------------------------------------------------------
# row definitions pinned against the existing tools (PRESERVE): the budget must be about the stored rows
# --------------------------------------------------------------------------------------------------------------
def test_twist_window_selection_is_the_one_of_the_stored_w_rows(tmp_path):
    root = tmp_path / "bem_fsi_results"
    t_all = np.round(np.arange(1, 6001) * 0.01, 6)
    for t in t_all[4300:]:  # the windows of the last two revolutions exist
        d = root / C5.window_dir_name(float(t))
        d.mkdir(parents=True)
        (d / "bem_sectional.csv").write_text("r[m]\n1.0\n")
    for t_end in (60.0, 52.0635):
        mine = B.decimated_times(t_all, t_end, T, 4)
        theirs = R5.window_times(root, t_end, T, 4)
        assert list(mine) == theirs


def test_twist_value_is_the_stored_production_read(tmp_path):
    rigid = {"r_m": [10.0, 60.0, 100.0, 120.0], "twist_ref_deg": [1.0, 2.0, 3.0, 4.0], "twist_mesh_to_bem": -1.0}
    root = tmp_path / "run" / "bem_fsi_results"
    d = root / "60"
    d.mkdir(parents=True)
    (d / "bem_sectional.csv").write_text("r[m],twist[deg]\n10.0,1.5\n60.0,2.5\n100.0,3.0\n120.0,5.0\n")
    w = B.twist_rows_one_window(root, 60.0, rigid, (0.6, 0.8, 0.95))
    prof = C5.elastic_twist_mesh_deg([1.5, 2.5, 3.0, 5.0], rigid["twist_ref_deg"], -1.0)
    assert w.shape == (3,)
    for i, x in enumerate((0.6, 0.8, 0.95)):
        assert w[i] == pytest.approx(C5.at_rR(rigid["r_m"], prof, x))


def test_nodal_d_row_is_the_flex_over_rigid_of_the_run_own_csv():
    perf = {"Blade Count [-]": np.array([3.0, 3.0]), "Aero Torque [Nm]": np.array([1.0e6, 1.2e6]), "Aero Thrust [N]": np.array([7.0e5, 7.2e5]), "Aero Power Rotor Equivalent [W]": np.array([2.4e6, 2.8e6])}
    s = B.nodal_flex_series(perf)
    assert s["torque"] == pytest.approx([3.0e6, 3.6e6])
    assert s["thrust"] == pytest.approx([2.1e6, 2.16e6])
    assert s["power"] == pytest.approx([2.4e6, 2.8e6])
    d = B.delta_series(s["power"], 3.0e6)
    assert d == pytest.approx(100.0 * (np.array([2.4e6, 2.8e6]) / 3.0e6 - 1.0))
    with pytest.raises(ValueError):
        B.nodal_flex_series(perf | {"Blade Count [-]": np.array([3.0, 2.0])})


def test_delta_u_propagation_from_a_flex_relative_change():
    # D = 100 (flex / rigid - 1): a relative change r of the flexible value moves D by 100 (1 + D/100) r pp
    assert B.delta_pp_change(-4.0, 1e-3) == pytest.approx(100.0 * 0.96 * 1e-3)


def test_reference_uncertainty_is_read_from_the_t44_richardson_by_row_id():
    u = B.reference_uncertainty()
    assert u["D1"] == pytest.approx(0.0010813161493898882)
    assert u["D2"] == pytest.approx(0.001067433137042606)
    assert u["D3"] == pytest.approx(0.0005236401422177295)
    assert u["P3"] == pytest.approx(1.719854452497671e-05)
    assert u["F1"] == pytest.approx(0.0005206194754237004)
    assert set(u) >= {"P1", "P2", "P3", "D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3", "R1", "R2", "R3"}


# --------------------------------------------------------------------------------------------------------------
# the row assembly on a synthetic run with a known answer
# --------------------------------------------------------------------------------------------------------------
def _ser(amp1=0.3, drift_per_rev=0.0):
    t = _grid()
    ramp = drift_per_rev * (t - 60.0) / T
    rep_flap = _sin(t, amp1, 1, 0.4, mean=14.0) + ramp
    snaps = np.arange(22.0, 62.0, 2.0)
    isn = np.round(snaps / 0.01).astype(int) - 1
    nw = np.round(np.arange(1, 6001) * 0.01, 6)
    w_t = B.twist_window_times(nw, 60.0, 5)
    return {
        "t_end": np.array(60.0), "k_rev": np.array(5), "rep_t": t, "rep_thrust": 2.2e6 + 1e4 * _sin(t, 1, 1, 0.2) + ramp * 1e3, "rep_torque": 1.9e7 + 1e5 * _sin(t, 1, 2, 0.1), "rep_power": 1.5e7 + 1e5 * _sin(t, 1, 3, 0.3),
        "rep_tip_flap": rep_flap, "rep_tip_edge": -1.4 + 0.01 * _sin(t, 1, 2, 0.7),
        "perf_t": t, "perf_rpm": np.full(6000, 7.56), "nodal_torque": 5.7e6 + 3e4 * _sin(t, 1, 1, 0.5), "nodal_thrust": 7.4e5 + 3e3 * _sin(t, 1, 1, 0.9), "nodal_power": 1.5e7 + 2e5 * _sin(t, 1, 1, 0.5),
        "w_t": w_t, "w_vals": np.column_stack([-0.4 + 0.01 * _sin(w_t, 1, 1, 0.1), -2.2 + 0.02 * _sin(w_t, 1, 1, 0.2), -4.3 + 0.05 * _sin(w_t, 1, 1, 0.3)]),
        "snap_t": snaps, "snap_flap": rep_flap[isn], "snap_edge": (-1.4 + 0.01 * _sin(t, 1, 2, 0.7))[isn],
        "conv_window": np.arange(1, 6001), "conv_res_disp": np.full(6000, 5e-7), "conv_res_force": np.full(6000, 8e-7), "conv_n_iter": np.full(6000, 5),
        "kn_norm_F": np.array(5090.0), "kn_norm_U": np.array(1356.0), "kn_n_nodes": np.array(33091), "kn_norm_ell_q": np.array(9000.0), "kn_norm_ell_t": np.array(181.9), "kn_torque_blade": np.array(6.4e6), "kn_thrust_blade": np.array(7.4e5),
    }


def test_values_at_t_end_are_the_stored_definitions_of_each_row_kind():
    ser = _ser()
    v = B.values_at(ser, 60.0)
    assert v[("P3", B.DEF_CCB)] == pytest.approx(C5.rev_mean(ser["rep_t"], ser["rep_thrust"] * 1e-6, 60.0, T))
    rig = B.rigid_values()
    assert v[("D3", B.DEF_NODAL)] == pytest.approx(100.0 * (C5.rev_mean(ser["perf_t"], ser["nodal_thrust"], 60.0, T) / rig["nodal"]["thrust"] - 1.0))
    assert v[("D1", B.DEF_DIAG)] == pytest.approx(100.0 * (C5.rev_mean(ser["rep_t"], ser["rep_power"], 60.0, T) / rig["ccb"]["power"] - 1.0))
    idx = np.flatnonzero(C5.rev_mask(ser["w_t"], 60.0, T, 0))[::4]
    assert v[("W2", B.DEF_CCB)] == pytest.approx(ser["w_vals"][idx, 1].mean())
    assert v[("F1", B.DEF_CCB)] == pytest.approx(np.mean(ser["snap_flap"][-4:]))  # the four snapshots 54 .. 60 s
    assert ("R1", B.DEF_CCB) not in v  # rigid rows are constants, they carry no signal


def test_row_terms_find_the_drift_the_one_p_amplitude_and_the_leakage_of_a_known_signal():
    ser = _ser(drift_per_rev=0.01)
    v = B.values_at(ser, 60.0)
    r = B.row_terms(ser, "P3", B.DEF_CCB, "rep", "thrust", v[("P3", B.DEF_CCB)])
    assert r["drift_last_prev"] == pytest.approx(r["rev_means"][0] - r["rev_means"][1])
    assert r["slope_per_rev"] == pytest.approx(1e-5, abs=6e-6)  # the ramp adds 1e3 * 0.01 N = 1e-5 MN per revolution (the 1P leakage is 4e-6 MN)
    assert r["drift_last_prev"] == pytest.approx(1e-5, abs=6e-6)
    assert r["harmonic_amp"][1] == pytest.approx(1e4 * 1e-6, rel=0.02)  # MN
    assert r["harmonic_amp"][2] < 1e-4 and r["harmonic_amp"][3] < 1e-4
    assert r["u_b"] == pytest.approx(max(abs(x) for x in r["leakage_per_rev"]))
    assert r["u_b"] <= r["leak_bound"]["sum"] * 1.05
    assert r["u_a"] >= abs(r["drift_last_prev"])
    assert set(r["window_means"]) == {1, 2, 3}
    assert r["u_c"] == pytest.approx(max(abs(r["window_means"][2] - r["window_means"][1]), abs(r["window_means"][3] - r["window_means"][1])))


def test_row_terms_of_a_snapshot_row_use_the_dense_tip_signal_as_the_1p_proxy():
    ser = _ser(amp1=0.3)
    v = B.values_at(ser, 60.0)
    r = B.row_terms(ser, "F1", B.DEF_CCB, "snap", "flap", v[("F1", B.DEF_CCB)])
    assert r["harmonic_amp"][1] == pytest.approx(0.3, rel=0.03)
    assert len(r["sampling_leak_per_group"]) == 5
    assert r["u_b"] == pytest.approx(max(abs(x) for x in r["sampling_leak_per_group"]))
    assert r["u_b"] < 0.011 * 0.3 * 1.05  # about 1 % of the 1P amplitude
    assert "proxy" in r and r["proxy"]["scale"] == pytest.approx(1.0, rel=0.05)


def test_convergence_inputs_and_terms_of_the_loads_and_the_displacements():
    ser = _ser()
    ci = B.convergence_inputs(ser)
    assert ci["windows"] == [int(round((60.0 - 5 * T) / 0.01)) + 1, 6000]
    assert ci["res_force_max"] == pytest.approx(8e-7) and ci["res_disp_max"] == pytest.approx(5e-7)
    assert ci["kappa_thrust"] == pytest.approx(181.9 * 5090.0 / 7.4e5)
    ud, bound, _ = B.u_convergence({"id": "P3", "kind": "rep", "channel": "thrust"}, 2.2, ci)
    assert ud == pytest.approx(2.2 * 8e-7 * ci["kappa_thrust"]) and bound == ud
    ud, bound, _ = B.u_convergence({"id": "D3", "kind": "dnodal", "channel": "thrust"}, -12.0, ci)
    assert ud == pytest.approx(B.delta_pp_change(-12.0, 8e-7 * ci["kappa_thrust"]))
    ud, bound, _ = B.u_convergence({"id": "F1", "kind": "snap", "channel": "flap"}, 14.0, ci)
    assert ud == pytest.approx(14.0 * 5e-7) and bound == pytest.approx(5e-7 * 1356.0)
    ud, bound, how = B.u_convergence({"id": "W3", "kind": "twist", "channel": 2}, -4.3, ci)
    assert ud == pytest.approx(4.3 * 5e-7) and bound is None and "NOT AVAILABLE" in how
    assert B.u_convergence({"id": "R1", "kind": "rigid", "channel": "power"}, 15.8, ci)[0] is None


def test_replay_effect_separates_a_relabelling_from_a_change_of_values():
    n = 50
    rng = np.random.default_rng(1)
    ell_q, ell_t = B.levers(rng.normal(size=(n, 3)) * 10.0, np.zeros((n, 3)))
    F0 = rng.normal(size=(n, 3)) * 100.0 + np.array([0.0, 1000.0, 0.0])
    perm = rng.permutation(n)
    r = B.replay_effect(F0, F0[perm], ell_q, ell_t)  # the same vectors on other node numbers
    assert r["relabelled"] is True and r["sorted_rows_max_diff_N"] == 0.0
    assert r["dT_N"] == pytest.approx(0.0, abs=1e-9) and r["max_node_N"] > 1.0 and r["rel_Q_index_wise"] != 0.0  # the index-wise torque moves, the resultant axial force does not
    assert r["dQ_bound_if_values_differ_Nm"] == 0.0
    G = F0.copy()
    G[3, 1] += 93.0  # a real change of one value
    r2 = B.replay_effect(F0, G, ell_q, ell_t)
    assert r2["relabelled"] is False and r2["sorted_rows_max_diff_N"] == pytest.approx(93.0) and r2["dT_N"] == pytest.approx(93.0)
    assert B.replay_effect(F0, F0, ell_q, ell_t)["relabelled"] is False  # identical fields are not a relabelling


def test_twist_window_times_cover_the_oldest_revolution_for_the_exact_mean():
    t = _grid()
    w = B.twist_window_times(t, 60.0, 5)
    assert w[0] < 60.0 - 5 * T and w[-1] == 60.0  # the sample before the oldest revolution's lower edge is read
    assert len(w) == int(C5.rev_mask(w, 60.0, T, 0).sum() + sum(C5.rev_mask(w, 60.0, T, b).sum() for b in range(1, 5))) + 2
    y = _sin(w, 0.05, 1, 0.3, mean=-4.3)
    for b in range(5):
        B.exact_revolution_mean(w, y, 60.0, T, b)  # no "not covered" error on any of the five revolutions


def test_row_terms_of_a_twist_row_use_every_fourth_window_of_each_revolution():
    ser = _ser()
    v = B.values_at(ser, 60.0)
    r = B.row_terms(ser, "W3", B.DEF_CCB, "twist", 2, v[("W3", B.DEF_CCB)])
    assert r["harmonic_amp"][1] == pytest.approx(0.05, rel=0.03)
    idx = np.flatnonzero(C5.rev_mask(ser["w_t"], 60.0, T, 1))[::4]
    assert r["rev_means"][1] == pytest.approx(ser["w_vals"][idx, 2].mean())
    assert len(r["leakage_per_rev"]) == 5 and len(r["leakage_all_windows_per_rev"]) == 5


def test_replay_report_checks_the_node_order_and_propagates_the_difference(tmp_path):
    n = 40
    rng = np.random.default_rng(5)
    X = rng.normal(size=(n, 3)) * 20.0
    ell_q, ell_t = B.levers(X, np.zeros_like(X))
    F0 = rng.normal(size=(n, 3)) * 10.0 + np.array([0.0, 500.0, 0.0])
    F1 = F0.copy()
    F1[3, 1] += 93.0
    np.savez(tmp_path / "b.npz", **{"stored_t60/forces": F0})
    np.savez(tmp_path / "a.npz", **{"stored_t60/forces": F1})
    (tmp_path / "bit.json").write_text(json.dumps({"cases": {"c": {"max_abs_diff": {"thrust": 1e-9, "forces": 93.0, "CP": 1.0}}}}))
    ser = {"X_ref": X, "kn_torque_blade": np.array(float((ell_q * F0).sum())), "kn_thrust_blade": np.array(float((ell_t * F0).sum()))}
    r = B.replay_report(ser, tmp_path / "b.npz", tmp_path / "a.npz", tmp_path / "bit.json")
    assert r["status"] == "ok"
    assert r["states"]["stored_t60"]["max_node_N"] == pytest.approx(93.0)
    assert r["states"]["stored_t60"]["dT_N"] == pytest.approx(93.0)
    assert r["order_check_before_build"]["torque"] == pytest.approx(0.0, abs=1e-12)
    assert r["bit_identity_max_abs_diff"]["c"] == {"thrust": 1e-9, "forces": 93.0}
    bad = B.replay_report(ser | {"kn_thrust_blade": np.array(float((ell_t * F0).sum()) * 2.0)}, tmp_path / "b.npz", tmp_path / "a.npz", tmp_path / "bit.json")
    assert bad["status"].startswith("NOT AVAILABLE: the node order")
    assert B.replay_report(ser, tmp_path / "nope.npz", tmp_path / "a.npz", tmp_path / "bit.json")["status"].startswith("NOT AVAILABLE")
