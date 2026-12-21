"""sonata-style0-adoption T1 (S1, S3): ``tools/l3_w2_sonata_cap.py`` (G4) passes ``cutoff_style`` explicitly, records it in its npz and refuses to overwrite an npz that is not
recorded with the same style.  SONATA is replaced at its call boundary (``load_sonata``)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

import l3_w2_sonata_cap as W  # noqa: E402
import test_sonata_style0_fakes as F  # noqa: E402


def _install(monkeypatch):
    log = []
    monkeypatch.setattr(W, "load_sonata", lambda: (F.blade_class(log), np))
    return log


def _style(path):
    with np.load(path, allow_pickle=False) as z:
        return int(z["cutoff_style"]) if "cutoff_style" in z.files else None


def test_default_style_is_the_adopted_0_and_is_recorded(tmp_path, monkeypatch):
    log = _install(monkeypatch)
    out = tmp_path / "o.npz"
    W.main(["w.yaml", str(out), "0.5"])
    assert [k["cutoff_style"] for k in log] == [0] and type(log[0]["cutoff_style"]) is int
    assert _style(out) == 0


@pytest.mark.parametrize("opt", [["--cutoff-style", "2"], ["--cutoff-style=2"]])
def test_explicit_option_2_reaches_blade_and_is_recorded(tmp_path, monkeypatch, opt):
    log = _install(monkeypatch)
    out = tmp_path / "o.npz"
    W.main(["w.yaml", str(out), "0.5", "300", *opt])
    assert [k["cutoff_style"] for k in log] == [2] and log[0]["flags"]["mesh_resolution"] == 300
    assert _style(out) == 2


def test_the_recorded_style_is_found_when_savez_appends_the_suffix(tmp_path, monkeypatch):
    _install(monkeypatch)
    W.main(["w.yaml", str(tmp_path / "o"), "0.5", "400", "--cutoff-style", "2"])
    assert _style(tmp_path / "o.npz") == 2
    with pytest.raises(SystemExit):
        W.main(["w.yaml", str(tmp_path / "o"), "0.5", "400", "--cutoff-style", "0"])


@pytest.mark.parametrize("bad", [["--cutoff-style", "7"], ["--cutoff-style", "x"], ["--cutoff-style"], ["--cutoff_style", "2"]])
def test_invalid_style_is_refused_before_sonata_and_any_output(tmp_path, monkeypatch, bad):
    log = _install(monkeypatch)
    with pytest.raises(SystemExit):
        W.main(["w.yaml", str(tmp_path / "o.npz"), "0.5", *bad])
    assert log == [] and not list(tmp_path.iterdir())


@pytest.mark.parametrize("stored", [None, 0, 2], ids=["unrecorded", "style0", "style2"])
@pytest.mark.parametrize("ask", [0, 2])
def test_an_existing_npz_is_overwritten_only_by_the_same_recorded_style(tmp_path, monkeypatch, stored, ask):
    log = _install(monkeypatch)
    out = tmp_path / "o.npz"
    np.savez(out, mat=np.array([1]), **({} if stored is None else {"cutoff_style": np.array(stored)}))
    before = out.read_bytes()
    if stored == ask:
        W.main(["w.yaml", str(out), "0.5", "400", "--cutoff-style", str(ask)])
        assert _style(out) == ask and log
    else:
        with pytest.raises(SystemExit) as e:
            W.main(["w.yaml", str(out), "0.5", "400", "--cutoff-style", str(ask)])
        assert ("unrecorded" if stored is None else f"cutoff_style {stored}") in str(e.value)
        assert out.read_bytes() == before and log == []


def test_the_dump_keeps_its_arrays(tmp_path, monkeypatch, capsys):
    """PRESERVE: tools/l3_w2_analyze.py reads mat, area, ctr, names and lay; the printed per-material table is unchanged."""
    _install(monkeypatch)
    out = tmp_path / "o.npz"
    W.main(["w.yaml", str(out), "0.5"])
    with np.load(out, allow_pickle=True) as z:
        assert {"mat", "area", "ctr", "names", "lay"} <= set(z.files)
        assert z["mat"].tolist() == [1, 2, 3] and z["area"].tolist() == [1.0, 0.5, 0.25]
    text = capsys.readouterr().out
    assert "MatID 1 CarbonUD area 1.00000" in text and "total 1.75000" in text
