"""CCBlade root-search failures are visible (L5 two-way T66, S5 / S11; diagnosis in odd/tasks/l5-two-way.md L170, logs/l5_twoway/t62/README.md).

When the root search of a strip fails (no root of the inflow-angle equation in CCBlade's domain: the IEA 15 MW tip strips at a small POSITIVE relative axial
speed ``Vx - v_n``, the start-up of the coupled runs), CCBlade loads the strip at ``phi = 0``; when that load is NaN it zeroes the strip (``Np = Tp = a = ap = alpha = 0``,
``W`` NaN) and prints ``NaNs at i/n: ...``, otherwise it says nothing (``Vx_eff == 0`` is such a case, found while writing these tests: README of T66).  Nothing of ours
read either.  T66 makes both visible and changes NO physics: CCBlade's loads for the strip are returned as they are.

Metrics and tolerances, stated before the change (item 2 corrected after RED, see the README of T66: the first reading detected the zeroed strips only):

* engine: ``BEMResult.failed_strips`` = the strips whose root search failed in the real-azimuth call (the loads that are projected), ``failed_sector_strips`` = those
  of the other calls of the same ``compute`` (the 8 + 8 sector calls of ``evaluate`` feeding thrust / torque / power), ``n_failed_evaluations`` = (call, strip) pairs over
  all calls; when every failure ends NaN it equals the number of ``NaNs at`` lines CCBlade prints (exact integer equality);
* a state without a failure reports nothing, and the loads of such a state do not change (bit-identical against the tree before T66: ``logs/l5_twoway/t66``);
* the failed strip keeps CCBlade's value (zeroed ``Np = Tp = 0`` when NaN): no physics change;
* unavailable (follow-up of T66): when the hook cannot observe CCBlade's root search (no module-level ``brentq`` to spy on, or the spy is never called during a compute),
  ``root_search_observable`` is False and the three failure fields are ``None`` (not ``()`` / 0), one WARNING per process, the loads unchanged; the participant writes a
  ``not observable`` row per sub-iteration (the health check reads it as "not observable", not as zero);
* participant: a sub-iteration with a failure is written to ``bem_fsi_results/bem_root_failures.csv`` and logged at WARNING with the window end time and whether the
  sub-iteration is the converged one (``adapter.is_time_window_complete`` after ``advance``); a sub-iteration without a failure writes and logs nothing; the file
  exists (header only) from the start of ``run`` so that "recorded, none" differs from "not recorded" (a run written before T66).
"""

from __future__ import annotations

import logging
import sys
import types
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.models.blade.aerodynamics import load_blade_aero  # noqa: E402
from aeroelast.solvers.bem import engine as eng  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402

V_INF = 10.659  # m/s, IEA 15 MW rated
OMEGA_RPM = 7.518
TIP = 52  # last of the 53 stations; the L170 start-up failures are the strips 45-52, mostly 52
LOADS = ("Np", "Tp", "alpha", "cl", "cd", "a", "ap")


def _velocity(n: int, strip: int, vx_eff: float, vx: float = V_INF):
    """``(v_n, v_t)`` putting the relative axial speed of ``strip`` at ``vx_eff`` (the other strips undisturbed)."""
    v_n = np.zeros(n)
    v_n[strip] = vx - vx_eff
    return v_n, np.zeros(n)


@pytest.fixture(scope="module")
def blade(iea_blade_yaml):
    return load_blade_aero(iea_blade_yaml)


@pytest.fixture(scope="module")
def bem(blade):
    """``Vx == Uinf`` at every station (no cone, tilt, yaw, shear, prebend): 3 CCBlade calls per ``compute``."""
    return BEMSolver(blade, precone=0.0, tilt=0.0, yaw=0.0, shear_exp=0.0, use_prebend=False)


@pytest.fixture(scope="module")
def tilted(blade):
    """Tilted rotor: ``nSector = 8``, i.e. the 17 CCBlade calls of the production runs."""
    return BEMSolver(blade, precone=0.0, tilt=6.0, yaw=0.0, shear_exp=0.0, use_prebend=False)


# --------------------------------------------------------------------------- engine


def test_compute_reports_strips_whose_root_search_failed(bem, capsys):
    n = bem.blade_aero.r.size
    res = bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.05))
    printed = capsys.readouterr().out.count("NaNs at")
    assert printed == 3  # CCBlade itself failed: 1 real-azimuth call + 2 evaluate() calls (nSector = 1)
    assert res.failed_strips == (TIP,)
    assert res.failed_sector_strips == (TIP,)
    assert res.n_failed_evaluations == printed  # every failed search here ends NaN, so each is a printed line
    # No physics change: the failed strip stays zeroed as CCBlade leaves it, every other strip is loaded.
    assert res.Np[TIP] == 0.0 and res.Tp[TIP] == 0.0
    assert np.all(res.Np[:TIP] > 0.0)


def test_a_state_without_failure_reports_none(bem, capsys):
    n = bem.blade_aero.r.size
    for sv in (None, _velocity(n, TIP, 10.0)):  # Vx_eff ~ 10 m/s: the healthy states of L170
        res = bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=sv)
        assert res.failed_strips == ()
        assert res.failed_sector_strips == ()
        assert res.n_failed_evaluations == 0
        assert res.root_search_observable is True
    assert "NaNs at" not in capsys.readouterr().out


def test_a_failed_search_that_loads_the_strip_finite_is_reported_too(bem, capsys):
    """``Vx_eff == 0``: ``brentq`` raises, CCBlade loads the strip at ``phi = 0`` and the load is a finite 0 (``W`` finite): no ``NaNs at`` line."""
    n = bem.blade_aero.r.size
    res = bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.0))
    assert capsys.readouterr().out.count("NaNs at") == 0
    assert np.isfinite(res.W[TIP]) and res.Np[TIP] == 0.0
    assert res.failed_strips == (TIP,) and res.failed_sector_strips == (TIP,) and res.n_failed_evaluations == 3


def test_all_seventeen_calls_are_counted_on_a_tilted_rotor(tilted, capsys):
    n = tilted.blade_aero.r.size
    assert tilted.rotor.nSector == 8
    res = tilted.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.1))
    printed = capsys.readouterr().out.count("NaNs at")
    assert printed == 17
    assert res.n_failed_evaluations == printed
    assert res.failed_strips == (TIP,) and res.failed_sector_strips == (TIP,)


def test_the_watch_is_removed_after_the_call(bem):
    n = bem.blade_aero.r.size
    bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.05))
    assert "distributedAeroLoads" not in vars(bem.rotor)
    assert "_CCBlade__windComponents" not in vars(bem.rotor)


def test_the_brentq_spy_is_removed_and_rethrows(bem):
    import ccblade.ccblade as ccmod

    real = ccmod.brentq
    n = bem.blade_aero.r.size
    bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.05))
    assert ccmod.brentq is real


# --- the hook cannot see CCBlade's root search: UNAVAILABLE, never an empty tuple (follow-up of T66) ---------------


@pytest.fixture
def unobservable(monkeypatch):
    """CCBlade whose ``distributedAeroLoads`` does not go through the module-level ``brentq`` the engine spies on (a different CCBlade).

    Each call restores the genuine ``brentq`` over the engine's spy before running CCBlade's own method, so CCBlade still solves (and fails) exactly as before.
    """
    import ccblade.ccblade as ccmod

    real = ccmod.brentq
    original = ccmod.CCBlade.distributedAeroLoads

    def bypass(self, *args, **kwargs):
        ccmod.brentq = real  # the spy installed by the engine is bypassed
        return original(self, *args, **kwargs)

    monkeypatch.setattr(ccmod.CCBlade, "distributedAeroLoads", bypass)
    monkeypatch.setattr(eng, "_UNOBSERVABLE_WARNED", False, raising=False)
    return ccmod


def test_a_bypassed_spy_reports_unavailable_not_an_empty_tuple(bem, unobservable, capsys):
    n = bem.blade_aero.r.size
    res = bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.05))
    assert capsys.readouterr().out.count("NaNs at") == 3  # CCBlade really failed: today this state reports ()
    assert res.failed_strips is None
    assert res.failed_sector_strips is None
    assert res.n_failed_evaluations is None
    assert res.root_search_observable is False
    assert res.Np[TIP] == 0.0 and res.Tp[TIP] == 0.0  # the loads are CCBlade's, unchanged
    assert unobservable.brentq is not None


def test_unavailable_is_reported_even_without_a_failure(bem, unobservable):
    """A healthy state through the bypassed spy is still 'not observable', not 'no failure'."""
    res = bem.compute(V_INF, OMEGA_RPM, 0.0)
    assert res.root_search_observable is False and res.failed_strips is None


def test_unavailable_logs_one_warning_per_process(bem, unobservable, caplog):
    with caplog.at_level(logging.WARNING, logger="aeroelast.solvers.bem.engine"):
        bem.compute(V_INF, OMEGA_RPM, 0.0)
        bem.compute(V_INF, OMEGA_RPM, 0.0)
    warnings_ = [r for r in caplog.records if r.levelno == logging.WARNING and "root search" in r.getMessage()]
    assert len(warnings_) == 1
    assert "brentq" in warnings_[0].getMessage()


def test_a_ccblade_without_the_module_level_name_is_unavailable_and_left_alone(bem, monkeypatch, capsys):
    """No ``ccblade.ccblade.brentq`` outside CCBlade's own call: nothing to spy on, and the engine must not create the name."""
    import ccblade.ccblade as ccmod

    real = ccmod.brentq
    original = ccmod.CCBlade.distributedAeroLoads

    def stub(self, *args, **kwargs):
        ccmod.brentq = real  # CCBlade finds its name while it runs ...
        try:
            return original(self, *args, **kwargs)
        finally:
            del ccmod.brentq  # ... and it is absent whenever the engine looks

    monkeypatch.setattr(ccmod.CCBlade, "distributedAeroLoads", stub)
    monkeypatch.setattr(eng, "_UNOBSERVABLE_WARNED", False, raising=False)
    monkeypatch.setattr(ccmod, "brentq", real)  # restored by monkeypatch at teardown
    del ccmod.brentq
    n = bem.blade_aero.r.size
    res = bem.compute(V_INF, OMEGA_RPM, 0.0, structural_velocity=_velocity(n, TIP, 0.05))
    assert res.failed_strips is None and res.root_search_observable is False
    assert not hasattr(ccmod, "brentq")  # not re-created by the engine
    assert capsys.readouterr().out.count("NaNs at") == 3


# --------------------------------------------------------------------------- participant


class _Adapter:
    """Scripted preCICE adapter: ``script[i]`` is ``is_time_window_complete`` after the ``i``-th ``advance``."""

    script: list[bool] = []

    def __init__(self, **kwargs):
        self.idx = 0
        self.dt = 0.01

    def initialize(self):
        pass

    def finalize(self):
        pass

    @property
    def is_coupling_ongoing(self):
        return self.idx < len(self.script)

    @property
    def requires_writing_checkpoint(self):
        return self.idx == 0 or self.script[self.idx - 1]

    @property
    def requires_reading_checkpoint(self):
        return self.idx > 0 and not self.script[self.idx - 1]

    def store_checkpoint(self, states):
        pass

    def retrieve_checkpoint(self):
        return (np.zeros((2, 3)),)

    def read_data(self, mesh, name):
        return np.zeros((2, 3))

    def write_data(self, mesh, name, data):
        pass

    def advance(self, dt):
        self.idx += 1

    @property
    def is_time_window_complete(self):
        return self.script[self.idx - 1]


def _result(failed=(), sector=(), n=0):
    return SimpleNamespace(
        failed_strips=tuple(failed), failed_sector_strips=tuple(sector), n_failed_evaluations=n, root_search_observable=True, thrust=0.0, torque=0.0, power=0.0
    )


def _unobservable_result():
    return SimpleNamespace(failed_strips=None, failed_sector_strips=None, n_failed_evaluations=None, root_search_observable=False, thrust=0.0, torque=0.0, power=0.0)


def _participant(tmp_path, results, script, monkeypatch):
    """A participant with only the loop state: ``results[i]`` is the BEM result of the ``i``-th sub-iteration."""
    fake = types.ModuleType("aeroelast.solvers.fsi.base")
    adapter_cls = type("FakeAdapter", (_Adapter,), {"script": list(script)})
    fake.Adapter = adapter_cls
    monkeypatch.setitem(sys.modules, "aeroelast.solvers.fsi.base", fake)
    p = object.__new__(fp.BEMFSIParticipant)
    p._output_folder = tmp_path
    p._coupling_mesh, p._omega_mesh, p._participant_name, p._config_file = "Mesh", None, "Fluid", "x.xml"
    p._displacement_data, p._velocity_data, p._force_data = "U", "V", "F"
    p._ref_coords = np.zeros((2, 3))
    p._n_nodes, p._strip_node_indices = 2, [np.array([0, 1])]
    p._current_omega = 0.8
    p._last_forces = np.zeros((2, 3))
    p._previous_iteration_forces = None
    p._previous_window_displacements = None
    p._iteration_count = 0
    p._window_count = 0
    p._log_interval = 10**9
    calls = iter(results)
    p._structural_velocity_enabled = lambda: False
    p._read_rotor_state = lambda adapter: None
    p._displacements_from_partner = lambda u: u
    p._forces_to_partner = lambda f: f
    p._compute_forces = lambda disp, velocities=None: (np.zeros((2, 3)), next(calls))
    p._require_written_structural_velocity = lambda *a, **k: None
    p._write_timestep_output = lambda *a, **k: None
    p._log_window = lambda *a, **k: None
    return p


def _rows(tmp_path):
    lines = (tmp_path / "bem_root_failures.csv").read_text().splitlines()
    return lines[0], lines[1:]


HEADER = "Time [s],Window,Iteration,Converged,Real-azimuth strips,Sector strips,Evaluations"


def test_participant_records_and_logs_each_failed_sub_iteration(tmp_path, monkeypatch, caplog):
    # window 1: sub-iteration 1 (not converged) and 2 (converged) fail; window 2: one clean converged sub-iteration
    results = [_result((51, 52), (50, 51, 52), 20), _result((52,), (52,), 17), _result()]
    p = _participant(tmp_path, results, [False, True, True], monkeypatch)
    with caplog.at_level(logging.WARNING, logger=fp.logger.name):
        p.run()
    header, rows = _rows(tmp_path)
    assert header == HEADER
    assert rows == ["0.010000,1,1,0,51;52,50;51;52,20", "0.010000,1,2,1,52,52,17"]
    warnings_ = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING and "root search" in r.getMessage()]
    assert len(warnings_) == 2
    assert "t=0.010000 s" in warnings_[0] and "window=1" in warnings_[0] and "iteration=1" in warnings_[0] and "converged=False" in warnings_[0]
    assert "real-azimuth strips=[51, 52]" in warnings_[0] and "evaluations=20" in warnings_[0]
    assert "iteration=2" in warnings_[1] and "converged=True" in warnings_[1]


def test_participant_without_failure_writes_the_header_only(tmp_path, monkeypatch, caplog):
    p = _participant(tmp_path, [_result(), _result()], [True, True], monkeypatch)
    with caplog.at_level(logging.WARNING, logger=fp.logger.name):
        p.run()
    header, rows = _rows(tmp_path)  # recorded, none
    assert header == HEADER and rows == []
    assert not [r for r in caplog.records if "root search" in r.getMessage()]


def test_participant_time_is_the_window_end_time(tmp_path, monkeypatch):
    p = _participant(tmp_path, [_result(), _result(), _result((52,), (), 1)], [True, True, True], monkeypatch)
    p.run()
    _, rows = _rows(tmp_path)
    assert rows == ["0.030000,3,1,1,52,,1"]


def test_participant_records_not_observable_instead_of_zero(tmp_path, monkeypatch, caplog):
    """Every sub-iteration the engine could not observe gets a row saying so (a clean row-less file would read as 'no failure')."""
    results = [_unobservable_result(), _unobservable_result(), _result()]
    p = _participant(tmp_path, results, [False, True, True], monkeypatch)
    with caplog.at_level(logging.WARNING, logger=fp.logger.name):
        p.run()
    _, rows = _rows(tmp_path)
    assert rows == ["0.010000,1,1,0,,,not observable", "0.010000,1,2,1,,,not observable"]
    assert not [r for r in caplog.records if "root search failed" in r.getMessage()]  # nothing is claimed as a failure
