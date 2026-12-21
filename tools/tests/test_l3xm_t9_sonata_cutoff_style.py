"""sonata-style0-adoption T1 (S1, S3): ``tools/l3xm_t9_sonata.py`` (the cross-model driver, G2) passes ``cutoff_style`` explicitly, keys its station cache on it, records it in
``status.json`` and never writes into a product of another style.  SONATA is replaced at its call boundary (``load_sonata``)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(HERE))

import l3xm_t9_sonata as S  # noqa: E402
import test_sonata_style0_fakes as F  # noqa: E402

NAME = "blade"
DAT = f"{NAME}_BeamDyn_Blade.dat"


@pytest.fixture
def yaml_file(tmp_path):
    p = tmp_path / f"{NAME}.yaml"
    p.write_text("a: 1\n")
    return p


def _install(monkeypatch, fail_at=()):
    log = []
    monkeypatch.setattr(S, "load_sonata", lambda: (F.blade_class(log, fail_at), F.beam_struct_eval, np))
    return log


def _run(yaml_file, out, *extra, etas="0.25,0.5", tail=("400", "base")):
    S.main([str(yaml_file), str(out), etas, *tail, *extra])


def test_cache_key_carries_the_cutoff_style_and_requires_it():
    assert S.cache_key("a" * 64, 400, "base", 0) == {"yaml_sha256": "a" * 64, "mesh_resolution": 400, "variant": "base", "cutoff_style": 0}
    assert S.cache_key("a" * 64, 400, "base", "2")["cutoff_style"] == 2
    with pytest.raises(TypeError):
        S.cache_key("a" * 64, 400, "base")  # no silent default: a key without a style cannot be built


def test_a_cached_station_of_another_style_is_not_served_from_the_cache(tmp_path):
    calls = []

    def compute(eta, d):
        calls.append(eta)
        Path(d, DAT).write_text("x\n")

    k0, k2 = S.cache_key("a" * 64, 400, "base", 0), S.cache_key("a" * 64, 400, "base", 2)
    S.run_stations([0.5], str(tmp_path), NAME, k0, compute)
    _s, _t, _i, why = S.run_stations([0.5], str(tmp_path), NAME, k2, compute)
    assert calls == [0.5, 0.5] and "cutoff_style" in why["0.500000"]


def test_default_style_is_the_adopted_0_and_reaches_blade(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o")
    assert [k["cutoff_style"] for k in log] == [0, 0] and all(type(k["cutoff_style"]) is int for k in log)


@pytest.mark.parametrize("opt", [["--cutoff-style", "2"], ["--cutoff-style=2"]])
def test_explicit_option_2_reaches_blade(tmp_path, monkeypatch, yaml_file, opt):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o", *opt)
    assert [k["cutoff_style"] for k in log] == [2, 2]


@pytest.mark.parametrize("bad", [["--cutoff-style", "4"], ["--cutoff-style", "x"], ["--cutoff-style"], ["--cutoff_style", "2"]])
def test_invalid_style_is_refused_before_sonata_and_any_output(tmp_path, monkeypatch, yaml_file, bad):
    log = _install(monkeypatch)
    with pytest.raises(SystemExit):
        _run(yaml_file, tmp_path / "o", *bad)
    assert log == [] and not (tmp_path / "o").exists()


def test_status_json_and_stamps_record_the_style(tmp_path, monkeypatch, yaml_file):
    _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", "2")
    status = json.loads((out / "status.json").read_text())
    assert status["cutoff_style"] == 2 and status["name"] == NAME and status["variant"] == "base"
    stamp = json.loads((out / "eta_0.250000" / S.STAMP).read_text())
    assert stamp["cutoff_style"] == 2 and stamp["mesh_resolution"] == 400


def test_noadh_variant_passes_the_style_and_keeps_its_info(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o", "--cutoff-style", "0", tail=("400", "noadh"), etas="0.5")
    assert [k["cutoff_style"] for k in log] == [0]
    info = json.loads((tmp_path / "o/status.json").read_text())["info"]["0.500000"]
    assert info == {"cells": 3, "cells_after": 2, "adhesive_material": True}


def test_an_existing_product_without_a_record_is_refused_and_left_intact(tmp_path, monkeypatch, yaml_file):
    """The stored cross-model sets (A18-A20) carry status.json / stamps without cutoff_style: style 2 by SONATA's default but unrecorded; neither style may write there."""
    log = _install(monkeypatch)
    out = tmp_path / "legacy"
    (out / "eta_0.500000").mkdir(parents=True)
    (out / "eta_0.500000" / DAT).write_text("old\n")
    (out / "eta_0.500000" / S.STAMP).write_text(json.dumps({"yaml_sha256": "z", "mesh_resolution": 400, "variant": "base"}))
    (out / "status.json").write_text('{"name": "blade"}')
    for opt in ([], ["--cutoff-style", "2"]):
        with pytest.raises(SystemExit) as e:
            _run(yaml_file, out, *opt)
        assert "unrecorded" in str(e.value)
    assert log == [] and (out / "eta_0.500000" / DAT).read_text() == "old\n" and not list(out.rglob("*.stale"))


@pytest.mark.parametrize("have, ask", [(2, 0), (0, 2)])
def test_a_product_of_another_style_is_refused_and_left_intact(tmp_path, monkeypatch, yaml_file, have, ask):
    log = _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", str(have))
    before = {p.relative_to(out).as_posix(): p.read_bytes() for p in out.rglob("*") if p.is_file()}
    n = len(log)
    with pytest.raises(SystemExit) as e:
        _run(yaml_file, out, "--cutoff-style", str(ask))
    assert f"cutoff_style {have}" in str(e.value)
    assert len(log) == n and {p.relative_to(out).as_posix(): p.read_bytes() for p in out.rglob("*") if p.is_file()} == before


def test_same_style_rerun_is_served_from_the_cache(tmp_path, monkeypatch, yaml_file):
    """PRESERVE: the station cache of R3-sonata-stale-cache still works for an unchanged key."""
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o")
    _run(yaml_file, tmp_path / "o")
    assert len(log) == 2
    assert json.loads((tmp_path / "o/status.json").read_text())["status"] == {"0.250000": "cached", "0.500000": "cached"}


def test_a_failing_station_is_recorded_and_the_others_go_on(tmp_path, monkeypatch, yaml_file):
    _install(monkeypatch, fail_at=(0.55,))
    _run(yaml_file, tmp_path / "o", "--cutoff-style", "2", etas="0.5,0.55")
    st = json.loads((tmp_path / "o/status.json").read_text())["status"]
    assert st["0.550000"].startswith("FAILED RuntimeError") and st["0.500000"].startswith("ok")
