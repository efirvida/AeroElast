"""L5 T136: ``tools/l5tw_t136_pin.py``, the ring pin of a stored run's key-less ``case/fluid.yaml``.

A coupled run stored before T127 (commit b1778715) has no ``bem.twist_estimator`` in its case file and read the ring; since T127 an absent key
means ``flat_cut``, so a tool that rebuilds the participant from that file would read something the run never read.  Pinned here on synthetic
case files, none of them a run: an absent key becomes ``ring``, a key that is present is never touched, a key-less run that carries the
participant's own record (``bem_twist_estimator.json``, written since T127) is left as it ran, and ``load_case`` resolves the relative
paths the way ``tools/l5tw_t58_axial.build_participant`` does.
"""

import json
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t136_pin as PIN  # noqa: E402


def _run(tmp_path: Path, bem: dict, *, record_in: str | None = None) -> Path:
    """A synthetic stored run: ``case/fluid.yaml`` with the given ``bem`` block, optionally the participant's record in ``record_in``."""
    run = tmp_path / "run"
    (run / "case").mkdir(parents=True)
    cfg = {
        "config_file": "precice-config.xml",
        "blade_file": "../blade.yaml",
        "bem": bem,
        "output": {"folder": "bem_fsi_results"},
    }
    (run / "case" / "fluid.yaml").write_text(yaml.safe_dump(cfg))
    if record_in is not None:
        folder = run / record_in
        folder.mkdir(parents=True, exist_ok=True)
        (folder / PIN.RECORD).write_text(
            json.dumps(
                {
                    "key": None,
                    "effective": "flat_cut",
                    "reason": "default (bem.twist_estimator absent)",
                }
            )
        )
    return run


def test_absent_key_is_pinned_to_ring():
    cfg = {"bem": {"deformed_twist": True}}
    assert PIN.pin_ring(cfg) == PIN.PINNED
    assert cfg["bem"]["twist_estimator"] == "ring"


def test_absent_deformed_twist_is_pinned_too():
    """``deformed_twist`` defaults to true in the participant: a block without either key read the ring before T127."""
    cfg = {"bem": {"wind_speed": 10.59}}
    assert PIN.pin_ring(cfg) == PIN.PINNED
    assert cfg["bem"]["twist_estimator"] == "ring"


def test_one_way_case_is_pinned_and_stays_legal():
    """``ring`` with ``deformed_twist: false`` is legal in production (``twist_estimator_mode``); a later read on that participant is the ring."""
    cfg = {"bem": {"deformed_twist": False}}
    assert PIN.pin_ring(cfg) == PIN.PINNED
    assert cfg["bem"] == {"deformed_twist": False, "twist_estimator": "ring"}


@pytest.mark.parametrize("value", ["flat_cut", "box_skin", "ring"])
def test_a_key_that_is_present_is_never_touched(value):
    cfg = {"bem": {"deformed_twist": True, "twist_estimator": value}}
    before = json.dumps(cfg, sort_keys=True)
    assert PIN.pin_ring(cfg) == PIN.KEY
    assert json.dumps(cfg, sort_keys=True) == before


def test_a_case_without_bem_block_is_refused():
    with pytest.raises(KeyError):
        PIN.pin_ring({"participant": "Fluid"})


@pytest.mark.parametrize("where", ["results", "case/bem_fsi_results", "."])
def test_keyless_run_with_the_participant_record_is_left_as_it_ran(tmp_path, where):
    """The record exists only for code at or after T127: such a key-less run read the default of its code, not the ring by omission."""
    run = _run(tmp_path, {"deformed_twist": True}, record_in=where)
    cfg, _ = PIN.load_case(run)
    assert "twist_estimator" not in cfg["bem"]
    assert PIN.find_record(run) == (run / where / PIN.RECORD).resolve()


def test_load_case_pins_a_keyless_stored_run_and_resolves_paths(tmp_path, capsys):
    run = _run(tmp_path, {"deformed_twist": True})
    cfg, cfg_path = PIN.load_case(run)
    assert cfg_path == run / "case" / "fluid.yaml"
    assert cfg["bem"]["twist_estimator"] == "ring"
    assert Path(cfg["config_file"]) == (run / "case" / "precice-config.xml").resolve()
    assert Path(cfg["blade_file"]) == (run / "blade.yaml").resolve()
    assert "T136" in capsys.readouterr().err, "the pin is said, not silent"
    assert "twist_estimator" not in yaml.safe_load(cfg_path.read_text())["bem"], (
        "the stored case file is never written"
    )


def test_load_case_leaves_a_keyed_stored_run_untouched(tmp_path):
    run = _run(tmp_path, {"deformed_twist": True, "twist_estimator": "box_skin"})
    cfg, _ = PIN.load_case(run)
    assert cfg["bem"]["twist_estimator"] == "box_skin"


def _t58_like(run: Path):
    """The shape of ``l5tw_t58_axial.build_participant``: loads the case file itself, imports ``build_from_config`` at call time."""
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    cfg = yaml.safe_load((run / "case" / "fluid.yaml").read_text())
    return build_from_config(None, cfg), cfg


@pytest.fixture
def fake_build(monkeypatch):
    """``build_from_config`` replaced by a recorder of the ``bem`` block it is handed (no mesh, no BEM)."""
    from aeroelast.solvers.bem import fsi_participant as fp

    fake = lambda mesh, cfg, **kw: dict(cfg["bem"])  # noqa: E731
    monkeypatch.setattr(fp, "build_from_config", fake)
    return fp, fake


def test_build_participant_pins_what_the_builder_hands_to_production(tmp_path, fake_build):
    fp, fake = fake_build
    run = _run(tmp_path, {"deformed_twist": True})
    built_with, cfg = PIN.build_participant(run, _t58_like)
    assert built_with["twist_estimator"] == "ring", "the participant is built with the pinned key"
    assert cfg["bem"]["twist_estimator"] == "ring", (
        "the returned cfg says what the participant was built with"
    )
    assert fp.build_from_config is fake, "the wrapper is gone after the call"


def test_build_participant_leaves_a_keyed_run_untouched(tmp_path, fake_build):
    run = _run(tmp_path, {"deformed_twist": True, "twist_estimator": "flat_cut"})
    built_with, _cfg = PIN.build_participant(run, _t58_like)
    assert built_with["twist_estimator"] == "flat_cut"


def test_build_participant_respects_a_replaced_builder(tmp_path, fake_build):
    """``l5tw_t107_read`` / ``l5tw_t130_terms`` replace ``T58.build_participant`` by a participant already built: it is returned as it is."""
    fp, fake = fake_build
    run = _run(tmp_path, {"deformed_twist": True})
    sentinel = (object(), {"bem": {"deformed_twist": True}})
    assert PIN.build_participant(run, lambda _run: sentinel) is sentinel
    assert "twist_estimator" not in sentinel[1]["bem"]
    assert fp.build_from_config is fake
