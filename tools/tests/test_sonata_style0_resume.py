"""sonata-style0-adoption T1 follow-up (verifier defects D2, D4, D5): resume after an interrupted run, the station cache of ``tools/l7n_sonata.py``, and the read-back of the style from
what SONATA built.  SONATA is replaced at its call boundary (``load_sonata``, ``test_sonata_style0_fakes.py``)."""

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

import l3_w1_sonata_export as W1E  # noqa: E402
import l3_w1_sonata_variants as W1V  # noqa: E402
import l3_w2_sonata_cap as W2  # noqa: E402
import l3xm_t9_sonata as T9  # noqa: E402
import l7n_sonata as L7  # noqa: E402
import test_sonata_style0_fakes as F  # noqa: E402

DRIVERS = [pytest.param(L7, "IEA-15-240-RWT", id="l7n"), pytest.param(T9, "blade", id="t9")]


def tree(root: Path):
    """Every directory and every file (with its bytes) under ``root``: what 'byte-identical' means."""
    return sorted((p.relative_to(root).as_posix(), p.read_bytes() if p.is_file() else None) for p in root.rglob("*"))


def refused_code(e):
    return e.value.code not in (0, None)


def _yaml(tmp_path, name):
    p = tmp_path / f"{name}.yaml"
    p.write_text("a: 1\n")
    return p


def _boundary(monkeypatch, mod, *, mode="honor", interrupt_at=None, write_before_interrupt=False):
    """Fake SONATA; ``beam_struct_eval`` raises KeyboardInterrupt at its ``interrupt_at``-th call (after writing its station file when ``write_before_interrupt``)."""
    log, calls = [], []

    def bse(name, flags, loads, etas, job, out_dir, name2, mu):
        calls.append(etas[0])
        if len(calls) == interrupt_at:
            if write_before_interrupt:
                F.beam_struct_eval(name, flags, loads, etas, job, out_dir, name2, mu)
            raise KeyboardInterrupt
        F.beam_struct_eval(name, flags, loads, etas, job, out_dir, name2, mu)

    monkeypatch.setattr(mod, "load_sonata", lambda: (F.blade_class(log, mode=mode), bse, np))
    return log, calls


def _run(mod, yaml, out, *extra, etas="0.25,0.5", tail=("400", "base")):
    mod.main([str(yaml), str(out), etas, *tail, *extra])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# D5 / the verifier's probe: an interrupted run is resumed only by its own style
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("mod, name", DRIVERS)
@pytest.mark.parametrize("write_first", [False, True], ids=["dat_not_written", "dat_written_then_interrupted"])
@pytest.mark.parametrize("interrupted, refused", [(2, [["--cutoff-style", "0"], []]), (0, [["--cutoff-style", "2"]])], ids=["style2_run", "style0_run"])
def test_an_interrupted_run_is_resumed_only_by_its_own_style(tmp_path, monkeypatch, mod, name, write_first, interrupted, refused):
    yaml, out = _yaml(tmp_path, name), tmp_path / "o"
    _boundary(monkeypatch, mod, interrupt_at=2, write_before_interrupt=write_first)
    with pytest.raises(KeyboardInterrupt):
        _run(mod, yaml, out, "--cutoff-style", str(interrupted))
    before = tree(out)
    # the other style (and, for an interrupted style-2 run, the default 0) is refused: nothing runs, nothing changes
    for opt in refused:
        log, calls = _boundary(monkeypatch, mod)
        with pytest.raises(SystemExit) as e:
            _run(mod, yaml, out, *opt)
        assert refused_code(e) and "cutoff_style" in str(e.value)
        assert log == [] and calls == [] and tree(out) == before
    # its own style completes: the finished station is served from the cache, the interrupted one is rebuilt whole
    log, calls = _boundary(monkeypatch, mod)
    _run(mod, yaml, out, *([] if interrupted == 0 else ["--cutoff-style", "2"]))
    st = json.loads((out / "status.json").read_text())
    assert st["cutoff_style"] == interrupted and st["status"]["0.250000"] == "cached" and st["status"]["0.500000"].startswith("ok")
    assert calls == [0.5] and [k["cutoff_style"] for k in log] == [interrupted]
    for eta in ("0.250000", "0.500000"):
        d = out / f"eta_{eta}"
        assert (d / f"{name}_BeamDyn_Blade.dat").read_text() == f"station {float(eta)}\n"
        assert json.loads((d / L7.STAMP).read_text())["cutoff_style"] == interrupted


@pytest.mark.parametrize("mod, name", DRIVERS)
def test_a_station_interrupted_while_writing_leaves_no_dat_for_a_reader(tmp_path, monkeypatch, mod, name):
    """The station file appears in its directory only together with its stamp: an interrupted write is not a result."""
    yaml, out = _yaml(tmp_path, name), tmp_path / "o"
    _boundary(monkeypatch, mod, interrupt_at=1, write_before_interrupt=True)
    with pytest.raises(KeyboardInterrupt):
        _run(mod, yaml, out, "--cutoff-style", "2", etas="0.5")
    assert not list(out.glob("eta_*/*_BeamDyn_Blade.dat")) and not list(out.glob("eta_*/" + L7.STAMP))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# D4: the station cache of l7n_sonata keys on the stamp, not on the mere existence of the .dat
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("first, second", [(("400", "base"), ("400", "noadh")), (("400", "base"), ("800", "base")), (("400", "noadh"), ("400", "base"))])
def test_l7n_refuses_a_directory_built_with_another_variant_or_mesh(tmp_path, monkeypatch, first, second):
    yaml, out = _yaml(tmp_path, "blade"), tmp_path / "o"
    _boundary(monkeypatch, L7)
    _run(L7, yaml, out, tail=first)
    before = tree(out)
    log, calls = _boundary(monkeypatch, L7)
    with pytest.raises(SystemExit) as e:
        _run(L7, yaml, out, tail=second)
    assert refused_code(e) and str(out) in str(e.value) and ("variant" in str(e.value) or "mesh_resolution" in str(e.value))
    assert log == [] and calls == [] and tree(out) == before


def test_l7n_refuses_a_directory_built_from_another_yaml(tmp_path, monkeypatch):
    yaml, out = _yaml(tmp_path, "blade"), tmp_path / "o"
    _boundary(monkeypatch, L7)
    _run(L7, yaml, out)
    yaml.write_text("a: 2\n")
    log, _ = _boundary(monkeypatch, L7)
    with pytest.raises(SystemExit) as e:
        _run(L7, yaml, out)
    assert "yaml_sha256" in str(e.value) and log == []


def test_l7n_same_key_is_still_served_from_the_cache(tmp_path, monkeypatch):
    """PRESERVE: the re-submission safety of scripts/slurm/l5_t84_tables.sbatch (same yaml, mesh, variant, style) is kept."""
    yaml, out = _yaml(tmp_path, "blade"), tmp_path / "o"
    log, calls = _boundary(monkeypatch, L7)
    _run(L7, yaml, out)
    _run(L7, yaml, out)
    assert len(log) == 2 and calls == [0.25, 0.5]
    assert json.loads((out / "status.json").read_text())["status"] == {"0.250000": "cached", "0.500000": "cached"}


def test_the_cache_key_and_status_are_one_copy_shared_by_both_drivers():
    assert T9.cache_key is L7.cache_key and T9.cache_status is L7.cache_status


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# D2: the style is read back from what SONATA built
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------


def _files(root: Path):
    return sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())


@pytest.mark.parametrize("mode", ["force2", "ignore"])
@pytest.mark.parametrize("mod, name", DRIVERS)
def test_a_blade_that_does_not_take_the_style_stops_the_station_drivers_with_no_product(tmp_path, monkeypatch, mod, name, mode):
    yaml, out = _yaml(tmp_path, name), tmp_path / "o"
    _boundary(monkeypatch, mod, mode=mode)
    with pytest.raises(SystemExit) as e:
        _run(mod, yaml, out, "--cutoff-style", "0")
    assert refused_code(e)
    msg = str(e.value)
    assert "requested 0" in msg and ("actual 2" in msg if mode == "force2" else "absent" in msg) and "0.250000" in msg
    assert _files(out) == [] if out.exists() else True  # no .dat, no stamp, no status.json


@pytest.mark.parametrize("mod, name", DRIVERS)
def test_the_readback_also_accepts_style_2_when_2_is_requested(tmp_path, monkeypatch, mod, name):
    """A blade that stores 2 is right when 2 is what was asked (the control): the check compares, it does not forbid 2."""
    yaml, out = _yaml(tmp_path, name), tmp_path / "o"
    _boundary(monkeypatch, mod, mode="force2")
    _run(mod, yaml, out, "--cutoff-style", "2")
    assert json.loads((out / "status.json").read_text())["cutoff_style"] == 2


@pytest.mark.parametrize("mode", ["force2", "ignore"])
def test_w1_export_stops_with_no_product(tmp_path, monkeypatch, mode):
    log = []
    monkeypatch.setattr(W1E, "load_sonata", lambda: F.blade_class(log, mode=mode))
    with pytest.raises(SystemExit) as e:
        W1E.main(["w.yaml", "0.5", str(tmp_path / "o.json"), "400", "--cutoff-style", "0"])
    assert refused_code(e) and "requested 0" in str(e.value) and not (tmp_path / "o.json").exists()


@pytest.mark.parametrize("mode", ["force2", "ignore"])
def test_w1_variants_stop_with_no_product(tmp_path, monkeypatch, mode):
    log = []
    monkeypatch.setattr(W1V, "load_sonata", lambda: (F.blade_class(log, mode=mode), np))
    with pytest.raises(SystemExit) as e:
        W1V.main(["w.yaml", "0.5", str(tmp_path / "o.json"), "400", "--cutoff-style", "0"])
    assert refused_code(e) and "requested 0" in str(e.value) and not (tmp_path / "o.json").exists() and len(log) == 1


@pytest.mark.parametrize("mode", ["force2", "ignore"])
def test_w2_cap_stops_with_no_product(tmp_path, monkeypatch, mode):
    log = []
    monkeypatch.setattr(W2, "load_sonata", lambda: (F.blade_class(log, mode=mode), np))
    with pytest.raises(SystemExit) as e:
        W2.main(["w.yaml", str(tmp_path / "o.npz"), "0.5", "400", "--cutoff-style", "0"])
    assert refused_code(e) and "requested 0" in str(e.value) and not list(tmp_path.iterdir())


def test_readback_names_requested_and_actual_and_covers_layers():
    sec = F.Section(raw=0, effective=0)
    sec.SegmentLst[0].LayerLst[1].cutoff_style = 2  # one layer fell back to SONATA's default
    job = type("J", (), {"sections": [(0.5, sec)]})()
    with pytest.raises(SystemExit) as e:
        L7.verify_cutoff_style(job, 0, 0.5)
    assert "requested 0" in str(e.value) and "actual 2" in str(e.value) and "layer" in str(e.value)
    ok = type("J", (), {"sections": [(0.5, F.Section(raw=0, effective=0))]})()
    L7.verify_cutoff_style(ok, 0, 0.5)  # no exception


def test_readback_rejects_the_string_that_sonata_would_turn_into_2():
    """Observed with the real SONATA (readback_probe.out): cutoff_style='0' leaves the section '0' and every layer 2."""
    job = type("J", (), {"sections": [(0.5, F.Section(raw="0", effective=2))]})()
    with pytest.raises(SystemExit):
        L7.verify_cutoff_style(job, 0, 0.5)
