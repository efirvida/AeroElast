"""L5 T62: the replay helpers of ``tools/l5tw_t62_replay.py`` -- the classification of a ``NaNs at`` event by the predicates of ``logs/l5_twoway/t62/README.md`` section 1 (M2), the sign-change scan, the repair of
zeroed strips, and the mechanism pinned on a minimal CCBlade rotor (a tip strip at ``r = Rtip`` or beyond it makes the root search fail: the tip-loss factor is 0 or NaN)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t62_replay as R  # noqa: E402


# ---------------------------------------------------------------- pure helpers
def test_find_sign_change_returns_the_first_finite_bracket_and_ignores_non_finite_values():
    phi = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    assert R.find_sign_change(phi, np.array([-1.0, -0.5, 0.2, 0.3, 0.4])) == (0.2, 0.3)
    assert R.find_sign_change(phi, np.array([-1.0, np.nan, 0.2, 0.3, 0.4])) == (0.1, 0.3)  # NaN in between: bracket spans the NaN point
    assert R.find_sign_change(phi, np.array([1.0, 0.5, 0.2, 0.3, 0.4])) is None
    assert R.find_sign_change(phi, np.full(5, np.nan)) is None


def test_classify_event_orders_the_predicates_c1_c3_c2_c2b_c4():
    finite = {"lo": 1.0, "hi": 2.0}
    assert R.classify_event(gap=0.0, ends=finite, scan_root=False) == "C1_tip_gap"
    assert R.classify_event(gap=-0.5, ends={"lo": np.nan, "hi": 2.0}, scan_root=False) == "C1_tip_gap"  # C1 is tested first
    assert R.classify_event(gap=3.0, ends={"lo": np.nan, "hi": 2.0}, scan_root=False) == "C3_nonfinite_end"
    assert R.classify_event(gap=3.0, ends=finite, scan_root=False) == "C2_no_sign_change"
    assert R.classify_event(gap=3.0, ends=finite, scan_root=True) == "C2b_bracket_misses_root"
    assert R.classify_event(gap=3.0, ends={"lo": 1.0, "hi": -2.0}, scan_root=True) == "C4_other"  # opposite signs at finite ends: brentq would have worked


def test_repair_strips_replaces_only_the_flagged_strips_and_does_not_mutate_its_input():
    Np, Tp = np.array([1.0, 0.0, 3.0, 0.0]), np.array([0.1, 0.0, 0.3, 0.0])
    flagged = np.array([False, True, False, False])
    out_np, out_tp = R.repair_strips(Np, Tp, flagged, {1: (2.0, 0.2)})
    assert out_np.tolist() == [1.0, 2.0, 3.0, 0.0] and out_tp.tolist() == [0.1, 0.2, 0.3, 0.0]
    assert Np.tolist() == [1.0, 0.0, 3.0, 0.0]
    with pytest.raises(KeyError):
        R.repair_strips(Np, Tp, flagged, {})  # a flagged strip without an estimate is an error, never silently left at zero


# ---------------------------------------------------------------- the mechanism on a minimal CCBlade rotor
def _rotor(r, rtip):
    from ccblade.ccblade import CCAirfoil, CCBlade

    alpha = np.arange(-180.0, 181.0, 2.0)
    a = np.deg2rad(alpha)
    cl = (np.sin(2 * a))[:, None] * np.ones((1, 2))
    cd = (0.01 + 1.2 * np.sin(a) ** 2)[:, None] * np.ones((1, 2))
    af = CCAirfoil(alpha, [1e5, 1e7], cl, cd)
    r = np.asarray(r, float)
    return CCBlade(
        r, np.full(r.size, 2.0), np.full(r.size, 8.0), [af] * r.size, Rhub=2.0, Rtip=rtip, B=3, precone=0.0, tilt=0.0, yaw=0.0, shearExp=0.0, hubHt=100.0
    )


def test_a_healthy_rotor_prints_nothing_and_loads_every_strip():
    rotor = _rotor([10.0, 20.0, 29.0], rtip=30.0)
    loads, events = R.capture_call(rotor, 10.0, 7.5, 0.0, 0.0)
    assert events == [] and np.all(loads["Np"] != 0.0)


def test_a_tip_strip_exactly_at_rtip_is_not_by_itself_a_failure_on_this_rotor():
    """Observed (not assumed): with ``r = Rtip`` the tip-loss factor is 0, yet on this rotor the residual is finite, the search finds a root and the strip is loaded: the exact-gap-zero hypothesis does not
    reproduce a failure here, only ``r > Rtip`` does (next test)."""
    rotor = _rotor([10.0, 20.0, 30.0], rtip=30.0)
    loads, events = R.capture_call(rotor, 10.0, 7.5, 0.0, 0.0)
    assert events == [] and np.isfinite(loads["Np"][2]) and loads["Np"][2] != 0.0


def test_a_strip_beyond_rtip_is_zeroed_with_the_nan_line_and_classified_c1():
    rotor = _rotor([10.0, 20.0, 30.5], rtip=30.0)
    loads, events = R.capture_call(rotor, 10.0, 7.5, 0.0, 0.0)
    assert [e["strip"] for e in events] == [2] and events[0]["gap"] < 0.0 and events[0]["cls"] == "C1_tip_gap"
    assert events[0]["nan"] is True and events[0]["triple"] == "1e-06 0.0 1.5707963267948966"
    assert loads["Np"][2] == 0.0 and loads["Tp"][2] == 0.0 and loads["a"][2] == 0.0 and loads["Np"][1] != 0.0  # the zeroed strip


def test_a_tiny_positive_tip_gap_is_not_zeroed_and_carries_a_finite_load():
    rotor = _rotor([10.0, 20.0, 29.999999], rtip=30.0)
    loads, events = R.capture_call(rotor, 10.0, 7.5, 0.0, 0.0)
    assert events == [] and np.isfinite(loads["Np"][2]) and loads["Np"][2] != 0.0


def test_recorder_counts_one_call_and_restores_a_zeroed_strip_only_when_asked_to():
    rotor = _rotor([10.0, 20.0, 30.5], rtip=30.0)
    with R.Recorder() as rec:
        loads, _ = rotor.distributedAeroLoads(10.0, 7.5, 0.0, 0.0)
    assert len(rec.calls) == 1 and loads["Np"][2] == 0.0 and rec.repaired == []
    with R.Recorder(repair="nan", tip_eps=1e-3) as rec:
        loads, _ = rotor.distributedAeroLoads(10.0, 7.5, 0.0, 0.0)
    assert rec.unrepaired == [] and [x["strip"] for x in rec.repaired] == [2]
    assert np.isfinite(loads["Np"][2]) and loads["Np"][2] != 0.0 and loads["Np"][1] != 0.0
    from ccblade.ccblade import CCBlade

    assert CCBlade.distributedAeroLoads.__name__ == "distributedAeroLoads"  # the wrapper is removed on exit


def test_robust_strip_load_leaves_the_rotor_tip_radius_as_it_found_it():
    rotor = _rotor([10.0, 20.0, 30.5], rtip=30.0)
    rotor.distributedAeroLoads(10.0, 7.5, 0.0, 0.0)  # sets the pitch CCBlade needs
    out = R.robust_strip_load(rotor, 2, 10.0, 7.5, 0.0, tip_eps=1e-3)
    assert out is not None and rotor.Rtip == 30.0
