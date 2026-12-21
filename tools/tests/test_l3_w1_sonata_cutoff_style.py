"""sonata-style0-adoption T1 (S1, S3): the W1 single-station tools (G3) ``tools/l3_w1_sonata_export.py`` and ``tools/l3_w1_sonata_variants.py`` pass ``cutoff_style``
explicitly, record it in their json and refuse to overwrite an output that is not recorded with the same style.  SONATA is replaced at its call boundary (``load_sonata``)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

import l3_w1_sonata_export as E  # noqa: E402
import l3_w1_sonata_variants as V  # noqa: E402
import test_sonata_style0_fakes as F  # noqa: E402

TOOLS = [pytest.param(E, id="export"), pytest.param(V, id="variants")]


def _install(mod, monkeypatch):
    log = []
    blade = F.blade_class(log)
    monkeypatch.setattr(mod, "load_sonata", (lambda: (blade, np)) if mod is V else (lambda: blade))
    return log


@pytest.mark.parametrize("mod", TOOLS)
def test_default_style_is_the_adopted_0_and_is_recorded(tmp_path, monkeypatch, mod):
    log = _install(mod, monkeypatch)
    out = tmp_path / "o.json"
    mod.main(["w.yaml", "0.5", str(out)])
    assert [k["cutoff_style"] for k in log][0] == 0 and {k["cutoff_style"] for k in log} == {0}
    assert all(type(k["cutoff_style"]) is int for k in log)
    d = json.loads(out.read_text())
    assert d["cutoff_style"] == 0 and d["eta"] == 0.5 and d["res"] == 400


@pytest.mark.parametrize("mod", TOOLS)
@pytest.mark.parametrize("opt", [["--cutoff-style", "2"], ["--cutoff-style=2"]])
def test_explicit_option_2_reaches_blade_and_is_recorded(tmp_path, monkeypatch, mod, opt):
    log = _install(mod, monkeypatch)
    out = tmp_path / "o.json"
    mod.main(["w.yaml", "0.5", str(out), "300", *opt])
    assert {k["cutoff_style"] for k in log} == {2}
    d = json.loads(out.read_text())
    assert d["cutoff_style"] == 2 and d["res"] == 300
    assert all(k["flags"]["mesh_resolution"] == 300 for k in log)


@pytest.mark.parametrize("mod", TOOLS)
@pytest.mark.parametrize("bad", [["--cutoff-style", "5"], ["--cutoff-style", "x"], ["--cutoff-style"], ["--cutoff_style", "2"]])
def test_invalid_style_is_refused_before_sonata_and_any_output(tmp_path, monkeypatch, mod, bad):
    log = _install(mod, monkeypatch)
    with pytest.raises(SystemExit):
        mod.main(["w.yaml", "0.5", str(tmp_path / "o.json"), *bad])
    assert log == [] and not (tmp_path / "o.json").exists()


@pytest.mark.parametrize("mod", TOOLS)
@pytest.mark.parametrize("stored", [None, 0, 2], ids=["unrecorded", "style0", "style2"])
@pytest.mark.parametrize("ask", [0, 2])
def test_an_existing_output_is_overwritten_only_by_the_same_recorded_style(tmp_path, monkeypatch, mod, stored, ask):
    log = _install(mod, monkeypatch)
    out = tmp_path / "o.json"
    body = {"yaml": "w.yaml", "eta": 0.5, **({} if stored is None else {"cutoff_style": stored})}
    out.write_text(json.dumps(body))
    before = out.read_bytes()
    if stored == ask:
        mod.main(["w.yaml", "0.5", str(out), "400", "--cutoff-style", str(ask)])
        assert json.loads(out.read_text())["cutoff_style"] == ask and log
    else:
        with pytest.raises(SystemExit) as e:
            mod.main(["w.yaml", "0.5", str(out), "400", "--cutoff-style", str(ask)])
        assert str(out) in str(e.value) and ("unrecorded" if stored is None else f"cutoff_style {stored}") in str(e.value)
        assert out.read_bytes() == before and log == []


def test_export_keeps_its_cells_payload(tmp_path, monkeypatch):
    """PRESERVE: the W1 export carries the fields tools/l3_w1_geom.py reads."""
    _install(E, monkeypatch)
    out = tmp_path / "o.json"
    E.main(["w.yaml", "0.5", str(out)])
    d = json.loads(out.read_text())
    assert set(d) == {"yaml", "eta", "res", "names", "cells", "cutoff_style"}
    assert len(d["cells"]) == 3 and set(d["cells"][0]) == {"mat", "area", "th1", "th3", "xy"} and d["names"]["2"] == "adhesive"


def test_variants_keep_their_three_variants_and_edit_only_cells(tmp_path, monkeypatch):
    """PRESERVE: base / noadh / adh_as_foam, one ANBA4 run each, TS per variant and the cell counts before and after."""
    log = _install(V, monkeypatch)
    out = tmp_path / "o.json"
    V.main(["w.yaml", "0.5", str(out)])
    d = json.loads(out.read_text())
    assert list(d["variants"]) == ["base", "noadh", "adh_as_foam"] and len(log) == 3
    assert [(v["cells"], v["cells_after"]) for v in d["variants"].values()] == [(3, 3), (3, 2), (3, 3)]
    assert d["variants"]["base"]["TS"] == np.eye(6).tolist()
