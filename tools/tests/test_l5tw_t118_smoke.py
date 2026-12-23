"""L5 T118 (S20): the smoke gates S2-S6 of ``logs/l5_twoway/trigaux/STEP_B_PRESET.md`` section 9, ``tools/l5tw_t118_smoke.py``.

Synthetic run directories under ``tmp_path``: ``results/rotor_performance.csv``, ``bem_fsi_results/bem_report.csv`` and ``bem_root_failures.csv``.  Nothing of a real run is read.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t118_smoke as M  # noqa: E402

OMEGA = 6.45 * 2 * math.pi / 60
R_DEF = 120.97
N = 40


def make_run(root: Path, tau_g_scale=1.0, tip_y_shift=0.0, rpm=6.45, wind=9.0, root_rows=0, nan_at=None, root_file=True) -> Path:
    (root / "results").mkdir(parents=True)
    (root / "bem_fsi_results").mkdir()
    t = np.round(np.arange(1, N + 1) * 0.01, 6)
    theta = OMEGA * t
    om = rpm * 2 * math.pi / 60
    cols = {
        "Time [s]": t, "Angle [deg]": np.degrees(theta), "Speed [RPM]": np.full(N, rpm), "Omega [rad/s]": np.full(N, om),
        "Gravity Torque [Nm]": tau_g_scale * 3.0e5 * np.sin(theta), "Deformed Radius [m]": np.full(N, R_DEF), "TSR": np.full(N, om * R_DEF / wind),
    }
    if nan_at is not None:
        cols["Gravity Torque [Nm]"][nan_at] = np.nan
    names = list(cols)
    np.savetxt(root / "results" / "rotor_performance.csv", np.column_stack([cols[n] for n in names]), delimiter=",", header=",".join(names), comments="")
    tip = {"Time [s]": t, "Tip Disp Y [m]": 0.5 * t**2 * 10.0 + tip_y_shift * (1 - np.cos(2 * math.pi * 0.52 * t)) / 2, "Tip Disp X [m]": 0.01 * t}
    np.savetxt(root / "bem_fsi_results" / "bem_report.csv", np.column_stack([tip[n] for n in tip]), delimiter=",", header=",".join(tip), comments="")
    if root_file:
        head = "Time [s],Window,Iteration,Converged,Real-azimuth strips,Sector strips,Evaluations"
        rows = [f"{0.05 * (k + 1):.6f},{k + 1},1,1,3,0,50" for k in range(root_rows)]
        (root / "bem_fsi_results" / "bem_root_failures.csv").write_text("\n".join([head, *rows]) + "\n")
    return root


@pytest.fixture()
def runs(tmp_path):
    a = make_run(tmp_path / "a", tau_g_scale=0.99452, tip_y_shift=0.26)
    b = make_run(tmp_path / "b", tau_g_scale=1.0)
    return a, b


def test_s4_prime_rows_are_information_the_recorder_must_exist_and_observe(tmp_path):
    """Addendum 1 (user decision 2026-12-23): S4' = the recorder exists, start-up rows are information; the read-window rule governs reading."""
    b = make_run(tmp_path / "b", root_rows=30)
    g = M.evaluate(make_run(tmp_path / "a1", root_rows=22, tau_g_scale=0.99452, tip_y_shift=0.26), b)
    s = g["gates"]["S4prime_root_recorder"]
    assert s["pass"] and s["rows_A"] == 22 and s["rows_B"] == 30 and "S4_root_failures" not in g["gates"] and g["pass"]
    # a run with no recorder file is NOT observable, never zero: S4' fails
    assert not M.evaluate(make_run(tmp_path / "a2", root_file=False), b)["gates"]["S4prime_root_recorder"]["pass"]
    # rows that say 'not observable' are not a pass either
    a = make_run(tmp_path / "a3", root_rows=1)
    f = a / "bem_fsi_results" / "bem_root_failures.csv"
    f.write_text(f.read_text().replace(",50\n", ",not observable\n"))
    assert not M.evaluate(a, b)["gates"]["S4prime_root_recorder"]["pass"]


def test_everything_passes_on_the_predicted_pair(runs):
    r = M.evaluate(*runs)
    assert r["pass"] is True and all(g["pass"] for g in r["gates"].values()), r


def test_gravity_torque_ratio_is_the_in_plane_factor(runs):
    g = M.evaluate(*runs)["gates"]["S2_gravity_torque"]
    assert g["median_ratio"] == pytest.approx(0.99452, rel=1e-9) and g["pass"]


def test_gravity_torque_ratio_outside_the_window_fails(tmp_path):
    a = make_run(tmp_path / "a", tau_g_scale=0.97)
    b = make_run(tmp_path / "b")
    assert not M.evaluate(a, b)["gates"]["S2_gravity_torque"]["pass"]
    a2 = make_run(tmp_path / "a2", tau_g_scale=0.0)  # gravity not acting in A
    assert not M.evaluate(a2, b)["gates"]["S2_gravity_torque"]["pass"]


def test_rpm_and_tsr_must_be_the_requested_ones(tmp_path):
    b = make_run(tmp_path / "b")
    assert M.evaluate(make_run(tmp_path / "a1"), b)["gates"]["S3_rpm_wind"]["pass"]
    assert not M.evaluate(make_run(tmp_path / "a2", rpm=7.56), b)["gates"]["S3_rpm_wind"]["pass"]
    assert not M.evaluate(make_run(tmp_path / "a3", wind=10.59), b)["gates"]["S3_rpm_wind"]["pass"]  # the TSR column carries the wind


def test_root_failures_header_only_is_none_a_row_is_a_failure_and_no_file_is_unknown_not_zero(tmp_path):
    b = make_run(tmp_path / "b")
    g = M.evaluate(make_run(tmp_path / "a0"), b)["literal_S4_superseded"]
    assert g["status"] == "recorded, none" and g["pass"]
    g = M.evaluate(make_run(tmp_path / "a1", root_rows=2), b)["literal_S4_superseded"]
    assert g["status"] == "recorded, failures" and not g["pass"] and g["rows"] == 2
    g = M.evaluate(make_run(tmp_path / "a2", root_file=False), b)["literal_S4_superseded"]
    assert g["status"] == "not observable (no file)" and not g["pass"]


def test_sign_differential_positive_in_the_predicted_window_and_refuted_when_not(tmp_path):
    b = make_run(tmp_path / "b")
    ok = M.evaluate(make_run(tmp_path / "a1", tip_y_shift=0.26), b)["gates"]["S5_sign_differential"]
    assert ok["pass"] and ok["difference_m"] == pytest.approx(0.26 * (1 - math.cos(2 * math.pi * 0.52 * 0.4)) / 2, rel=1e-9)
    assert ok["verdict"] == "sign confirmed, inside the predicted +0.05 .. +0.45 m"
    wrong = M.evaluate(make_run(tmp_path / "a2", tip_y_shift=-0.26), b)["gates"]["S5_sign_differential"]
    assert not wrong["pass"] and wrong["verdict"] == "SIGN REFUTED (difference <= 0)"
    big = M.evaluate(make_run(tmp_path / "a3", tip_y_shift=3.0), b)["gates"]["S5_sign_differential"]
    assert not big["pass"] and big["verdict"].startswith("unexplained")
    small = M.evaluate(make_run(tmp_path / "a4", tip_y_shift=0.02), b)["gates"]["S5_sign_differential"]
    assert not small["pass"] and small["verdict"].startswith("unexplained")


def test_positive_but_outside_the_prediction_window_is_reported_not_passed(tmp_path):
    b = make_run(tmp_path / "b")
    g = M.evaluate(make_run(tmp_path / "a", tip_y_shift=0.6), b)["gates"]["S5_sign_differential"]  # 0.6 * 0.3697 = 0.222 m: inside the window
    assert g["pass"]
    g = M.evaluate(make_run(tmp_path / "a2", tip_y_shift=1.5), b)["gates"]["S5_sign_differential"]  # 0.555 m: above +0.45, below the 1.0 m blocking limit
    assert g["pass"] is True and g["verdict"].startswith("sign confirmed, outside")


def test_non_finite_values_fail_s6(tmp_path):
    b = make_run(tmp_path / "b")
    assert M.evaluate(make_run(tmp_path / "a1"), b)["gates"]["S6_finite"]["pass"]
    assert not M.evaluate(make_run(tmp_path / "a2", nan_at=7), b)["gates"]["S6_finite"]["pass"]


def test_s3_does_not_depend_on_the_four_decimal_printing_of_omega(tmp_path):
    """The real csv prints Omega as 0.6754 (4 decimals) and TSR to 6: the expectation must come from the requested speed, not from the printed Omega column."""
    b = make_run(tmp_path / "b")
    a = make_run(tmp_path / "a")
    p = a / "results" / "rotor_performance.csv"
    lines = p.read_text().splitlines()
    names = lines[0].split(",")
    i_om, i_tsr = names.index("Omega [rad/s]"), names.index("TSR")
    out = [lines[0]]
    for ln in lines[1:]:
        c = ln.split(",")
        c[i_om] = f"{float(c[i_om]):.4f}"
        c[i_tsr] = f"{float(c[i_tsr]):.6f}"
        out.append(",".join(c))
    p.write_text("\n".join(out) + "\n")
    assert M.evaluate(a, b)["gates"]["S3_rpm_wind"]["pass"]


def test_s4_rows_that_say_not_observable_are_not_a_pass(tmp_path):
    b = make_run(tmp_path / "b")
    a = make_run(tmp_path / "a", root_rows=1)
    f = a / "bem_fsi_results" / "bem_root_failures.csv"
    f.write_text(f.read_text().replace(",50\n", ",not observable\n"))
    g = M.evaluate(a, b)["literal_S4_superseded"]
    assert g["status"] == "not observable (rows)" and not g["pass"]
