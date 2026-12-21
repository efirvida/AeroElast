"""sonata-style0-adoption T1 (S1, S3): ``tools/l7n_sonata.py`` passes ``cutoff_style`` explicitly, records it, and never writes into a product of another style.

SONATA is replaced at its call boundary (``load_sonata``, see ``test_sonata_style0_fakes.py``): the tests assert the keyword that reaches ``Blade(...)``,
the metadata on disk and the refusals.  The numbers of the real SONATA are the gates of ``logs/sonata_style0/t1/`` (jobs), not unit tests."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(HERE))

import l7n_sonata as S  # noqa: E402
import test_sonata_style0_fakes as F  # noqa: E402

DAT = "IEA-15-240-RWT_BeamDyn_Blade.dat"


@pytest.fixture
def yaml_file(tmp_path):
    p = tmp_path / "blade.yaml"
    p.write_text("a: 1\n")
    return p


def _install(monkeypatch, fail_at=()):
    log = []
    monkeypatch.setattr(S, "load_sonata", lambda: (F.blade_class(log, fail_at), F.beam_struct_eval, np))
    return log


def _run(yaml_file, out, *extra, etas="0.25,0.5", tail=("400", "base")):
    S.main([str(yaml_file), str(out), etas, *tail, *extra])


def test_default_style_is_the_adopted_0_and_reaches_blade_as_an_int(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o")
    assert S.ADOPTED_CUTOFF_STYLE == 0
    assert [k["cutoff_style"] for k in log] == [0, 0]
    assert all(isinstance(k["cutoff_style"], int) and not isinstance(k["cutoff_style"], bool) for k in log)


@pytest.mark.parametrize("opt", [["--cutoff-style", "2"], ["--cutoff-style=2"]])
def test_explicit_option_2_reaches_blade(tmp_path, monkeypatch, yaml_file, opt):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o", *opt)
    assert [k["cutoff_style"] for k in log] == [2, 2]


def test_option_may_precede_the_positionals(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    S.main(["--cutoff-style", "2", str(yaml_file), str(tmp_path / "o"), "0.5"])
    assert [k["cutoff_style"] for k in log] == [2]


@pytest.mark.parametrize("bad", [["--cutoff-style", "4"], ["--cutoff-style", "-1"], ["--cutoff-style", "x"], ["--cutoff-style", "1.5"], ["--cutoff-style"],
                                 ["--cutoff-style="], ["--cutoff_style", "2"], ["--cutoff-style", "0", "--cutoff-style", "2"]])
def test_invalid_style_is_refused_before_sonata_and_before_any_output(tmp_path, monkeypatch, yaml_file, bad):
    log = _install(monkeypatch)
    with pytest.raises(SystemExit) as e:
        _run(yaml_file, tmp_path / "o", *bad)
    assert e.value.code not in (0, None)
    assert log == [] and not (tmp_path / "o").exists()


def test_every_style_of_cutoff_py_is_accepted(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    for s in (0, 1, 2, 3):
        _run(yaml_file, tmp_path / f"o{s}", "--cutoff-style", str(s), etas="0.5")
    assert [k["cutoff_style"] for k in log] == [0, 1, 2, 3]


def test_status_json_and_every_station_stamp_record_the_style(tmp_path, monkeypatch, yaml_file):
    _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", "2")
    status = json.loads((out / "status.json").read_text())
    assert status["cutoff_style"] == 2 and status["mesh_resolution"] == 400 and status["variant"] == "base"
    assert set(status["status"]) == {"0.250000", "0.500000"} and all(v.startswith("ok") for v in status["status"].values())
    for eta in ("0.250000", "0.500000"):
        stamp = json.loads((out / f"eta_{eta}" / S.STAMP).read_text())
        assert stamp["cutoff_style"] == 2 and (out / f"eta_{eta}" / DAT).exists()


def test_the_style_is_printed_in_the_run_header(tmp_path, monkeypatch, yaml_file, capsys):
    _install(monkeypatch)
    _run(yaml_file, tmp_path / "o")
    assert "cutoff_style 0" in capsys.readouterr().out


def test_noadh_variant_passes_the_style_too_and_deletes_only_adhesive_cells(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o", "--cutoff-style", "0", tail=("400", "noadh"), etas="0.5")
    assert [k["cutoff_style"] for k in log] == [0]
    assert json.loads((tmp_path / "o/status.json").read_text())["variant"] == "noadh"


def test_a_style2_product_without_a_record_is_never_written_into(tmp_path, monkeypatch, yaml_file):
    """The stored T71 product has status.json and station files without any cutoff_style: it is style 2 by SONATA's default, but unrecorded, so both styles refuse."""
    log = _install(monkeypatch)
    out = tmp_path / "legacy"
    (out / "eta_0.500000").mkdir(parents=True)
    (out / "eta_0.500000" / DAT).write_text("old\n")
    (out / "status.json").write_text('{"mesh_resolution": 400}')
    for opt in ([], ["--cutoff-style", "2"]):
        with pytest.raises(SystemExit) as e:
            _run(yaml_file, out, *opt)
        assert "cutoff_style" in str(e.value) and "unrecorded" in str(e.value)
    assert log == []
    assert (out / "eta_0.500000" / DAT).read_text() == "old\n" and json.loads((out / "status.json").read_text()) == {"mesh_resolution": 400}
    assert sorted(p.name for p in out.iterdir()) == ["eta_0.500000", "status.json"]


@pytest.mark.parametrize("have, ask", [(2, 0), (0, 2), (1, 0)])
def test_a_product_recorded_with_another_style_is_refused_and_left_intact(tmp_path, monkeypatch, yaml_file, have, ask):
    log = _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", str(have))
    before = {p.relative_to(out).as_posix(): p.read_bytes() for p in out.rglob("*") if p.is_file()}
    n = len(log)
    with pytest.raises(SystemExit) as e:
        _run(yaml_file, out, "--cutoff-style", str(ask))
    assert f"cutoff_style {have}" in str(e.value) and str(out) in str(e.value)
    assert len(log) == n
    assert {p.relative_to(out).as_posix(): p.read_bytes() for p in out.rglob("*") if p.is_file()} == before


def test_an_interrupted_run_without_status_json_is_still_protected_by_the_station_stamps(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", "2")
    (out / "status.json").unlink()
    with pytest.raises(SystemExit):
        _run(yaml_file, out, "--cutoff-style", "0")
    assert len(log) == 2 and (out / "eta_0.250000" / DAT).read_text() == "station 0.25\n"


def test_same_style_rerun_serves_the_stations_from_the_cache(tmp_path, monkeypatch, yaml_file):
    log = _install(monkeypatch)
    out = tmp_path / "o"
    _run(yaml_file, out)
    _run(yaml_file, out)
    assert len(log) == 2
    status = json.loads((out / "status.json").read_text())
    assert status["status"] == {"0.250000": "cached", "0.500000": "cached"} and status["cutoff_style"] == 0


def test_a_failing_station_is_recorded_and_the_others_go_on(tmp_path, monkeypatch, yaml_file):
    """PRESERVE: SONATA's own station failures (eta 0.55 under style 2) are recorded as FAILED, never abort the run, and leave no .dat for a reader."""
    _install(monkeypatch, fail_at=(0.55,))
    out = tmp_path / "o"
    _run(yaml_file, out, "--cutoff-style", "2", etas="0.5,0.55,0.555")
    st = json.loads((out / "status.json").read_text())["status"]
    assert st["0.550000"].startswith("FAILED RuntimeError: Geom2d trimming")
    assert st["0.500000"].startswith("ok") and st["0.555000"].startswith("ok")
    assert not (out / "eta_0.550000" / DAT).exists()


def test_the_blade_call_keeps_the_t71_arguments_besides_the_style(tmp_path, monkeypatch, yaml_file):
    """PRESERVE: name, filename, station list and flag values are those of the stored pipeline."""
    log = _install(monkeypatch)
    _run(yaml_file, tmp_path / "o", "--cutoff-style", "2", etas="0.5", tail=("200", "base"))
    kw = log[0]
    assert set(kw) == {"name", "filename", "flags", "stations", "cutoff_style"}
    assert kw["name"] == "IEA-15-240-RWT" and kw["filename"] == str(yaml_file) and kw["stations"] == [0.5]
    assert kw["flags"]["mesh_resolution"] == 200 and kw["flags"]["c2_axis"] is False and kw["flags"]["flag_wt_ontology"] is True


@pytest.mark.skipif(not (REPO / "logs/l3v2/p7n71/sonata/status.json").exists(), reason="stored T71 product not present")
@pytest.mark.parametrize("style", [0, 2])
def test_the_stored_t71_style2_product_is_refused_for_both_styles(style):
    with pytest.raises(SystemExit):
        S.check_output_dir(str(REPO / "logs/l3v2/p7n71/sonata"), style)
    with pytest.raises(SystemExit):
        S.check_output_dir(str(REPO / "logs/l3v2/p7n71/sonata_noadh"), style)


def test_importing_the_tool_needs_no_sonata_and_has_no_side_effect():
    import subprocess

    code = ("import sys; sys.path.insert(0, %r); import l7n_sonata; "
            "bad = [m for m in ('SONATA', 'matplotlib', 'numpy') if m in sys.modules]; assert not bad, bad" % str(TOOLS))
    r = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
