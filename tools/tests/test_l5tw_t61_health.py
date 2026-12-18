"""L5 T61: the pre-set "not worse than the reference" verdict of ``tools/l5tw_t61_health.py`` (README section 7).

HEALTHY iff the run reached the span, converged windows >= the reference's minus 1, mean iterations per window <= 1.5 x the reference's over the
same windows, no non-finite value, and the growth measure of the span <= 1.001 (the T51 health limit).  T58's "all windows converged" is not reused.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t58_health as H58  # noqa: E402
import l5tw_t61_health as H  # noqa: E402


def its(n, k=6.0, cap_at=()):
    rows = np.array([[w + 1, 0, k, 1] for w in range(n)], dtype=float)
    for c in cap_at:
        rows[c - 1, 2:4] = (30, 0)
    return H58.iteration_stats(rows)


REF = its(1000, k=6.4, cap_at=(44,))  # 999 converged, as run 11786724 over windows 1..1000


def verdict(new, growth=1.0, nf=0, expected=1000):
    return H.verdict_not_worse(new, REF, non_finite=nf, expected=expected, growth_new=growth)


def test_the_reference_itself_is_healthy_under_its_own_criterion():
    assert verdict(REF)["healthy"] is True


def test_one_fewer_converged_window_than_the_reference_passes_two_fewer_fails():
    assert verdict(its(1000, k=6.4, cap_at=(30, 44)))["healthy"] is True  # 998 = 999 - 1
    out = verdict(its(1000, k=6.4, cap_at=(30, 42, 44)))  # 997
    assert out["healthy"] is False and out["converged_ok"] is False


def test_iterations_within_1p5_of_the_reference_mean():
    assert verdict(its(1000, k=9.6))["healthy"] is True  # 1.5 x
    assert verdict(its(1000, k=9.7))["healthy"] is False


def test_non_finite_growth_and_span_each_fail_it():
    assert verdict(its(1000, k=6.4), nf=1)["healthy"] is False
    assert verdict(its(1000, k=6.4), growth=1.0011)["healthy"] is False
    assert verdict(its(1000, k=6.4), growth=1.001)["healthy"] is True
    assert verdict(its(999, k=6.4))["healthy"] is False  # the run did not reach 1000 windows


def test_a_missing_growth_value_is_not_healthy():
    assert H.verdict_not_worse(its(1000, k=6.4), REF, 0, 1000, growth_new=None)["healthy"] is False
    assert pytest.approx(H.GROWTH_LIMIT) == 1.001


# --------------------------------------------------------------------------------------------------------------
# T66: CCBlade root-search failures (``bem_fsi_results/bem_root_failures.csv`` written by the participant)
#
# FAILS iff a CONVERGED sub-iteration with a failed root search lies inside the read window (54-60 s, ends included); failures at
# other times or at intermediate sub-iterations are reported, not failed.  A run written before T66 has no file: "not recorded"
# (None), never 0, and it does not change the verdict.
# ------------------------------------------------------------------------------------------------------------
import json  # noqa: E402

ROOT_HEADER = "Time [s],Window,Iteration,Converged,Real-azimuth strips,Sector strips,Evaluations"


def write_root_csv(run, rows):
    d = run / "bem_fsi_results"
    d.mkdir(parents=True, exist_ok=True)
    (d / "bem_root_failures.csv").write_text("\n".join([ROOT_HEADER, *rows]) + "\n")


def test_run_without_the_record_is_not_recorded_not_zero(tmp_path):
    out = H.root_failure_check(tmp_path)
    assert out["recorded"] is False
    assert out["read_window_converged"] is None and out["rows"] is None


def test_header_only_is_recorded_with_zero(tmp_path):
    write_root_csv(tmp_path, [])
    out = H.root_failure_check(tmp_path)
    assert out["recorded"] is True and out["rows"] == 0 and out["read_window_converged"] == 0


def test_only_converged_rows_inside_the_read_window_count(tmp_path):
    write_root_csv(
        tmp_path,
        [
            "0.140000,14,1,1,52,52,3",  # start-up, converged: reported, not failed
            "55.000000,5500,1,0,52,52,3",  # read window, intermediate: not counted
            "55.000000,5500,2,1,51;52,50;51;52,20",  # read window, converged: counts
            "59.990000,5999,1,1,52,,1",  # read window, converged
            "61.000000,6100,1,1,52,52,3",  # after the window
        ],
    )
    out = H.root_failure_check(tmp_path)
    assert out["rows"] == 5 and out["converged_rows"] == 4
    assert out["read_window_converged"] == 2
    assert out["windows_with_failure"] == 4  # 14, 5500, 5999, 6100
    assert out["first_time"] == pytest.approx(0.14) and out["last_time"] == pytest.approx(61.0)
    assert out["strips"] == [50, 51, 52]


def test_read_window_ends_are_inclusive_and_configurable(tmp_path):
    write_root_csv(tmp_path, ["54.000000,5400,1,1,52,52,3", "60.000000,6000,1,1,52,52,3", "53.990000,5399,1,1,52,52,3"])
    assert H.root_failure_check(tmp_path)["read_window_converged"] == 2
    assert H.root_failure_check(tmp_path, read_window=(53.0, 54.0))["read_window_converged"] == 2
    assert H.root_failure_check(tmp_path, read_window=(1.0, 2.0))["read_window_converged"] == 0


def test_verdict_fails_on_a_read_window_failure_and_ignores_a_run_without_the_record():
    base = verdict(its(1000, k=6.4))
    assert base["healthy"] is True and base["root_search_read_window"] is None and base["root_search_ok"] is None
    ok = H.verdict_not_worse(its(1000, k=6.4), REF, 0, 1000, 1.0, root_failures_read_window=0)
    assert ok["healthy"] is True and ok["root_search_ok"] is True
    bad = H.verdict_not_worse(its(1000, k=6.4), REF, 0, 1000, 1.0, root_failures_read_window=1)
    assert bad["healthy"] is False and bad["root_search_ok"] is False and bad["root_search_read_window"] == 1


def _make_run(path, rows=None, nan_lines=0):
    """A 20-window run, 1 s per window, with the files ``l5tw_t58_health.one`` reads."""
    (path / "bem_fsi_results").mkdir(parents=True)
    head = "Time [s],Step,Thrust [N],Torque [N.m],Power [W],Max Disp [m],Tip Disp X [m],Tip Disp Y [m]"
    body = [f"{w}.0,{w},1.0,1.0,1.0,1.0,0.1,{1.0 + 0.001 * w}" for w in range(1, 21)]
    (path / "bem_fsi_results" / "bem_report.csv").write_text("\n".join([head, *body]) + "\n")
    (path / "precice-Solid-iterations.log").write_text("Window TotalIterations Iterations Convergence\n" + "".join(f"{w} {6 * w} 6 1\n" for w in range(1, 21)))
    (path / "solid.log").write_text("ok\n")
    (path / "fluid.log").write_text("ok\n" + "NaNs at 52/53: 1.5707963267948966 0.0 3.141591653589793\n" * nan_lines)
    if rows is not None:
        write_root_csv(path, rows)


def _main(tmp_path, run, ref):
    out = tmp_path / "health.json"
    code = H.main(["--run", str(run), "--ref", str(ref), "--windows", "20", "--read-window", "15", "20", "--out", str(out)])
    return code, json.loads(out.read_text())


def test_main_exit_code_and_record(tmp_path):
    ref = tmp_path / "ref"
    _make_run(ref)
    old = tmp_path / "old"  # written before T66
    _make_run(old, rows=None, nan_lines=7)
    code, doc = _main(tmp_path, old, ref)
    assert code == 0 and doc["root_search"]["recorded"] is False and doc["verdict"]["healthy"] is True
    assert doc["root_search"]["fluid_log_nan_lines"] == 7  # information for a run without the record
    clean = tmp_path / "clean"
    _make_run(clean, rows=["0.140000,14,1,1,52,52,3"])  # start-up failure only
    code, doc = _main(tmp_path, clean, ref)
    assert code == 0 and doc["verdict"]["healthy"] is True and doc["root_search"]["read_window_converged"] == 0
    bad = tmp_path / "bad"
    _make_run(bad, rows=["16.000000,16,3,1,52,52,3"])
    code, doc = _main(tmp_path, bad, ref)
    assert code == 1 and doc["verdict"]["healthy"] is False and doc["verdict"]["root_search_ok"] is False


# --------------------------------------------------------------------------------------------------------------
# T66 follow-up: a sub-iteration the engine could not observe (the spy on CCBlade's ``brentq`` saw nothing) is written as ``not observable``
# in the ``Evaluations`` column.  The check reads it like a run without the record: count ``None`` ("not observable"), verdict unchanged,
# never 0.  A known converged failure inside the read window still fails.
# ------------------------------------------------------------------------------------------------------------
UNOBS = "not observable"


def test_status_distinguishes_not_recorded_recorded_and_not_observable(tmp_path):
    assert H.root_failure_check(tmp_path / "none")["status"] == "not recorded"
    write_root_csv(tmp_path, [])
    assert H.root_failure_check(tmp_path)["status"] == "recorded"
    write_root_csv(tmp_path, [f"55.000000,5500,1,1,,,{UNOBS}"])
    assert H.root_failure_check(tmp_path)["status"] == "not observable"


def test_unobservable_read_window_is_none_not_zero_and_does_not_fail(tmp_path):
    write_root_csv(tmp_path, [f"0.020000,2,1,0,,,{UNOBS}", f"55.000000,5500,1,1,,,{UNOBS}", f"55.000000,5500,2,1,,,{UNOBS}"])
    out = H.root_failure_check(tmp_path)
    assert out["recorded"] is True and out["status"] == "not observable"
    assert out["read_window_converged"] is None  # not 0: nothing can be said
    assert out["unobservable_rows"] == 3 and out["unobservable_read_window_converged"] == 2
    assert out["rows"] == 0  # observed failures
    v = H.verdict_not_worse(its(1000, k=6.4), REF, 0, 1000, 1.0, root_failures_read_window=out["read_window_converged"])
    assert v["healthy"] is True and v["root_search_ok"] is None


def test_a_known_read_window_failure_still_fails_next_to_unobservable_rows(tmp_path):
    write_root_csv(tmp_path, [f"55.000000,5500,1,1,,,{UNOBS}", "56.000000,5600,1,1,52,52,3"])
    out = H.root_failure_check(tmp_path)
    assert out["read_window_converged"] == 1 and out["status"] == "not observable"


def test_unobservable_rows_outside_the_read_window_do_not_hide_a_zero(tmp_path):
    write_root_csv(tmp_path, [f"0.020000,2,1,1,,,{UNOBS}"])
    out = H.root_failure_check(tmp_path)
    assert out["unobservable_read_window_converged"] == 0 and out["read_window_converged"] == 0
    assert out["status"] == "not observable"  # the run is still flagged
