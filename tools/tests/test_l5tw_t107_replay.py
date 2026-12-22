"""L5 T107 (README logs/l5_twoway/t107/README.md): the pure helpers of ``tools/l5tw_t107_replay.py``: the D table of the four option states, the steps, and the gates against T103.

The replay itself (participant build, 24 azimuths) is a login-node run; what is pinned here is the arithmetic that reads it and the gates that decide whether it
reproduces T103's definition terms (direction +1.881 pp, moment axis -0.562 pp of D1 = D2) and leaves every option-off cell of T103 unchanged.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t107_replay as R  # noqa: E402


def cells(torque_flex: dict, torque_rigid: dict, thrust_flex: dict, thrust_rigid: dict) -> dict:
    out = {"rigid": {}, "flex": {}}
    for mode in R.MODES:
        out["rigid"][mode] = {"torque": torque_rigid[mode], "thrust": thrust_rigid[mode]}
        out["flex"][mode] = {"torque": torque_flex[mode], "thrust": thrust_flex[mode]}
    return out


def synthetic():
    rig_q = {"dead": 100.0, "follow": 100.0, "axis": 100.17, "full": 100.17}
    flx_q = {"dead": 95.64, "follow": 97.54, "axis": 95.64 + 0.01, "full": 97.54 - 0.56}
    rig_t = dict.fromkeys(R.MODES, 50.0)
    flx_t = {"dead": 44.0, "follow": 44.25, "axis": 44.0, "full": 44.25}
    return cells(flx_q, rig_q, flx_t, rig_t)


def test_modes_are_the_four_option_states_with_the_t103_names_for_the_two_it_had():
    assert R.MODES["dead"] == (False, False)
    assert R.MODES["follow"] == (True, False)
    assert R.MODES["axis"] == (False, True)
    assert R.MODES["full"] == (True, True)


def test_d_table_is_flexible_over_rigid_of_the_same_mode_in_pp():
    c = synthetic()
    d = R.d_table(c)
    assert d["dead"]["D1"] == pytest.approx(100.0 * (95.64 / 100.0 - 1.0))
    assert d["full"]["D1"] == pytest.approx(100.0 * ((97.54 - 0.56) / 100.17 - 1.0))  # the rigid twin is in the SAME mode
    assert d["follow"]["D3"] == pytest.approx(100.0 * (44.25 / 50.0 - 1.0))


def test_steps_are_the_differences_of_the_table_between_the_option_states():
    s = R.steps(R.d_table(synthetic()))
    assert s["direction_D1"] == pytest.approx(R.d_table(synthetic())["follow"]["D1"] - R.d_table(synthetic())["dead"]["D1"])
    assert s["axis_D1"] == pytest.approx(R.d_table(synthetic())["full"]["D1"] - R.d_table(synthetic())["follow"]["D1"])
    assert s["axis_D3"] == pytest.approx(0.0, abs=1e-12)  # the moment is realised as couples of zero resultant: no thrust
    assert s["direction_D3"] > 0.0


def test_identity_gate_demands_equal_floats_and_names_the_worst_key():
    base = {"rigid": {"dead": {"torque": 1.0, "thrust": 2.0, "Qt": 3.0}}, "flex": {"dead": {"torque": 4.0, "thrust": 5.0, "Qt": 6.0}}}
    same = {s: {m: dict(v) for m, v in d.items()} for s, d in base.items()}
    g = R.identity_gate(same, base, modes=("dead",), keys=("torque", "thrust", "Qt"))
    assert g["max_abs_difference"] == 0.0 and g["pass"] is True
    moved = {s: {m: dict(v) for m, v in d.items()} for s, d in base.items()}
    moved["flex"]["dead"]["Qt"] = 6.0 + 1e-9
    g = R.identity_gate(moved, base, modes=("dead",), keys=("torque", "thrust", "Qt"))
    assert g["pass"] is False and g["worst"] == "flex/dead/Qt" and g["max_abs_difference"] == pytest.approx(1e-9, rel=1e-3)


def test_identity_gate_with_a_tolerance_accepts_last_digit_noise_and_skips_cells_one_side_lacks():
    base = {"rigid": {"dead": {"torque": 6.0e6}}, "flex": {"dead": {"torque": 7.0e6}, "full": {"torque": 1.0}}}
    noisy = {"rigid": {"dead": {"torque": 6.0e6 + 3e-9}}, "flex": {"dead": {"torque": 7.0e6}}}  # 3 ULP of a 6e6 float; "full" is absent from the new side
    assert R.identity_gate(noisy, base, modes=("dead", "full"), keys=("torque",))["pass"] is False  # exact by default
    g = R.identity_gate(noisy, base, modes=("dead", "full"), keys=("torque",), rtol=1e-12)
    assert g["pass"] is True and g["compared"] == 2 and g["max_rel_difference"] < 1e-12
    assert R.identity_gate({}, base, modes=("dead",), keys=("torque",), rtol=1.0)["pass"] is False  # nothing compared is not a pass


def test_t103_gates_pass_on_the_values_t103_measured_and_fail_outside_their_bands():
    # T103 (RESULT section 4): direction step +1.8809 (C family) / nodal +1.8948; axis step -0.5625
    ok = R.t103_gates({"direction_D1": 1.8948, "axis_D1": -0.5625, "axis_D3": 0.0, "direction_D3": 0.48}, rigid_torque_axis_pct=0.1713)
    assert all(v["pass"] for v in ok.values()), ok
    bad_dir = R.t103_gates({"direction_D1": 1.8809 + 0.16, "axis_D1": -0.5625, "axis_D3": 0.0, "direction_D3": 0.48}, rigid_torque_axis_pct=0.1713)
    assert bad_dir["G-dir"]["pass"] is False and bad_dir["G-axis"]["pass"] is True
    bad_axis = R.t103_gates({"direction_D1": 1.8948, "axis_D1": -0.5625 - 0.11, "axis_D3": 0.0, "direction_D3": 0.48}, rigid_torque_axis_pct=0.1713)
    assert bad_axis["G-axis"]["pass"] is False
    no_axis = R.t103_gates({"direction_D1": 1.8948, "axis_D1": 0.0, "axis_D3": 0.0, "direction_D3": 0.48}, rigid_torque_axis_pct=0.0)
    assert no_axis["G-axis"]["pass"] is False and no_axis["G-rigid-moment"]["pass"] is False  # an option that does nothing must not pass
    bad_thrust = R.t103_gates({"direction_D1": 1.8948, "axis_D1": -0.5625, "axis_D3": 0.01, "direction_D3": 0.48}, rigid_torque_axis_pct=0.1713)
    assert bad_thrust["G-thrust"]["pass"] is False
