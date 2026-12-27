"""T140 item 6: the loaders that rebuild a participant from a STORED run's case resolve an absent ``bem.twist_estimator`` as T136 does.

``l5tw_t58_axial.build_participant`` is the loader of ``t62_replay``, ``t62_startup``, ``t63_rigid``, ``t66_replay``, ``t68_instrument``,
``t76_instrument`` and ``t80_reverse_swap``.  A stored key-less case predates T127 and read the ring; built on today's tree without the
pin it reads ``flat_cut``.  The mesh build and the participant constructor are replaced by recorders: this pins the DICTIONARY the
participant is built with, the only thing the estimator choice depends on (``fsi_participant.twist_estimator_mode``).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
pytest.importorskip("aeroelast")
import l5tw_t136_pin as PIN  # noqa: E402
import l5tw_t58_axial as T58  # noqa: E402


@pytest.fixture()
def seen(monkeypatch):
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem import fsi_participant as fp

    calls = []
    monkeypatch.setattr(cli, "_build_mesh", lambda cfg, path: ("mesh", "viz", {}))
    monkeypatch.setattr(cli, "_effective_element_properties", lambda cfg, props: props)
    monkeypatch.setattr(fp, "build_from_config", lambda mesh, cfg, **kw: calls.append(dict(cfg["bem"])) or "participant")
    return calls


def _run(tmp_path, bem: str, record: bool = False) -> Path:
    run = tmp_path / "run"
    (run / "case").mkdir(parents=True)
    (run / "case" / "fluid.yaml").write_text(f"participant: Fluid\nbem:\n  deformed_twist: true\n{bem}")
    if record:
        (run / PIN.RECORD).write_text("{}\n")
    return run


def test_a_key_less_stored_run_is_built_with_the_ring_and_says_so(tmp_path, seen, capsys):
    part, cfg = T58.build_participant(_run(tmp_path, ""))
    assert part == "participant" and seen == [{"deformed_twist": True, "twist_estimator": "ring"}] and cfg["bem"]["twist_estimator"] == "ring"
    err = capsys.readouterr().err
    assert err.count("T136 twist_estimator of") == 1 and "pinned" in err


def test_a_key_in_the_case_file_is_never_touched(tmp_path, seen, capsys):
    T58.build_participant(_run(tmp_path, "  twist_estimator: flat_cut\n"))
    assert seen == [{"deformed_twist": True, "twist_estimator": "flat_cut"}] and "untouched" in capsys.readouterr().err


def test_a_key_less_run_with_the_participant_record_is_left_as_it_ran(tmp_path, seen, capsys):
    T58.build_participant(_run(tmp_path, "", record=True))
    assert seen == [{"deformed_twist": True}] and "recorded" in capsys.readouterr().err


def test_through_the_t136_wrapper_the_pin_is_applied_and_reported_once(tmp_path, seen, capsys):
    """The nine tools of T136 call ``PIN.build_participant(run, T58.build_participant)``: one pin, one sentence, and no claim that the FILE says ring."""
    PIN.build_participant(_run(tmp_path, ""), T58.build_participant)
    err = capsys.readouterr().err
    assert seen == [{"deformed_twist": True, "twist_estimator": "ring"}]
    assert err.count("T136 twist_estimator of") == 1 and "pinned" in err and "case file says" not in err


def test_the_unpinned_build_is_still_there_for_the_proof_and_reads_the_default(tmp_path, seen):
    T58.build_participant(_run(tmp_path, ""), pin=False)
    assert seen == [{"deformed_twist": True}]


def test_t63_torque_builds_no_participant_and_never_reads_the_estimator():
    """Its own loader takes the blade aerodynamics and the STORED strip loads; nothing in it can depend on the estimator, so there is nothing to pin."""
    text = (TOOLS / "l5tw_t63_torque.py").read_text()
    assert "fsi_participant" not in text and "build_from_config" not in text and "twist_estimator" not in text and "build_participant" not in text


def test_the_rigid_twin_does_not_depend_on_the_estimator_so_t5_rigid_is_not_pinned():
    """``l5tw_t5_rigid.rigid_record`` evaluates ``_compute_forces`` on a ZERO displacement: the production zero-displacement branch (reference solver and
    projector), which reads no section rotation.  Shown on the analytic-ladder wing through the production flow: the three estimators give bitwise the same
    loads at zero displacement, and different ones on a twisted wing (so the comparison can see a difference)."""
    import numpy as np

    sys.path.insert(0, str(TOOLS.parent))
    from tests.validation.fsi_analytic import case3_helpers as h

    case = h.build_wing(40, 4)
    structure = h.WingStructure(case)
    kw = {"q": 5.0e4, "alpha0": 1.0e-3, "n_strips": 10, "aerodynamic_center": 0.25, "deformed_twist": True, "section_weights": "equal"}
    parts = {est: h.wing_participant(case[1], twist_estimator=est, **kw) for est in ("ring", "flat_cut", None)}
    assert {k: p.twist_estimator_effective for k, p in parts.items()} == {"ring": "ring", "flat_cut": "flat_cut", None: "flat_cut"}
    zero = np.zeros((len(parts["ring"]._ref_coords), 3))
    f0 = {k: np.asarray(p._compute_forces(zero)[0]) for k, p in parts.items()}
    assert np.array_equal(f0["ring"], f0["flat_cut"]) and np.array_equal(f0["ring"], f0[None]) and np.abs(f0["ring"]).max() > 0.0
    u = h.static_flow(structure, parts["ring"])["displacements"]
    fu = {k: np.asarray(parts[k]._compute_forces(u)[0]) for k in ("ring", "flat_cut")}
    assert not np.array_equal(fu["ring"], fu["flat_cut"])
