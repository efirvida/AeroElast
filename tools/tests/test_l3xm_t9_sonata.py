"""Station-cache keying of ``tools/l3xm_t9_sonata.py`` (advisory R3-sonata-stale-cache, odd/tasks/l3-cross-model-multiblade.md L12).

A cached SONATA station may be reused only when the yaml sha256, the mesh resolution and the variant of the run equal the ones that wrote it.
SONATA is not installed in the test environment: the keying logic and the station loop are exercised through ``compute`` stand-ins."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t9_sonata as S  # noqa: E402

NAME = "blade"
KEY = S.cache_key("a" * 64, 400, "base", 0)


def _writer(calls):
    """A compute stand-in: writes the station .dat like beam_struct_eval and records the call."""
    def compute(eta, d):
        calls.append(eta)
        Path(d, f"{NAME}_BeamDyn_Blade.dat").write_text(f"eta {eta}\n")
    return compute


def _run(tmp_path, key, etas=(0.1, 0.2), compute=None):
    calls = []
    out = S.run_stations(list(etas), str(tmp_path), NAME, key, compute or _writer(calls))
    return out, calls


def test_import_needs_no_sonata_and_no_side_effect():
    """The module imports in a bare interpreter: no SONATA / windIO import, nothing is created, argv untouched."""
    code = ("import sys; sys.path.insert(0, %r); import l3xm_t9_sonata; "
            "bad = [m for m in ('SONATA', 'windIO') if m in sys.modules]; assert not bad, bad" % str(TOOLS))
    r = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr


def test_cache_key_fields():
    assert KEY == {"yaml_sha256": "a" * 64, "mesh_resolution": 400, "variant": "base", "cutoff_style": 0}
    assert S.cache_key("x", "400", "noadh", 0)["mesh_resolution"] == 400


def test_first_run_computes_and_stamps(tmp_path):
    (status, seconds, info, why), calls = _run(tmp_path, KEY)
    assert calls == [0.1, 0.2]
    assert all(s.startswith("ok") for s in status.values()) and why == {}
    stamp = json.loads((tmp_path / "eta_0.100000" / S.STAMP).read_text())
    assert stamp == KEY
    assert S.cache_status(str(tmp_path / "eta_0.100000"), NAME, KEY) == (True, "stamp matches")


def test_same_key_is_cached(tmp_path):
    _run(tmp_path, KEY)
    (status, _s, _i, why), calls = _run(tmp_path, KEY)
    assert calls == [] and status == {"0.100000": "cached", "0.200000": "cached"} and why == {}


@pytest.mark.parametrize("other, field", [
    (S.cache_key("b" * 64, 400, "base", 0), "yaml_sha256"),
    (S.cache_key("a" * 64, 200, "base", 0), "mesh_resolution"),
    (S.cache_key("a" * 64, 400, "noadh", 0), "variant"),
])
def test_any_key_mismatch_recomputes(tmp_path, other, field):
    _run(tmp_path, KEY)
    (status, _s, _i, why), calls = _run(tmp_path, other)
    assert calls == [0.1, 0.2], f"a change of {field} must not be served from the cache"
    assert all(s.startswith("ok") for s in status.values())
    assert field in why["0.100000"]
    assert json.loads((tmp_path / "eta_0.100000" / S.STAMP).read_text()) == other


def test_unstamped_dat_is_not_trusted(tmp_path):
    """A .dat of a run that predates the stamp (the T9 outputs) is recomputed, and kept aside as .dat.stale."""
    d = tmp_path / "eta_0.100000"
    d.mkdir()
    (d / f"{NAME}_BeamDyn_Blade.dat").write_text("old\n")
    (_st, _s, _i, why), calls = _run(tmp_path, KEY, etas=(0.1,))
    assert calls == [0.1] and "no stamp" in why["0.100000"]
    assert (d / f"{NAME}_BeamDyn_Blade.dat.stale").read_text() == "old\n"
    assert (d / f"{NAME}_BeamDyn_Blade.dat").read_text() == "eta 0.1\n"


def test_unreadable_stamp_recomputes(tmp_path):
    _run(tmp_path, KEY, etas=(0.1,))
    (tmp_path / "eta_0.100000" / S.STAMP).write_text("{not json")
    assert S.cache_status(str(tmp_path / "eta_0.100000"), NAME, KEY) == (False, "unreadable stamp")
    _st, calls = _run(tmp_path, KEY, etas=(0.1,))
    assert calls == [0.1]


def test_stamp_without_dat_recomputes(tmp_path):
    _run(tmp_path, KEY, etas=(0.1,))
    (tmp_path / "eta_0.100000" / f"{NAME}_BeamDyn_Blade.dat").rename(tmp_path / "moved.dat")
    assert S.cache_status(str(tmp_path / "eta_0.100000"), NAME, KEY) == (False, "no .dat")
    _st, calls = _run(tmp_path, KEY, etas=(0.1,))
    assert calls == [0.1]


def test_failed_recompute_leaves_no_stale_result(tmp_path):
    """A station recomputed under a new key that then fails must not leave the old .dat or stamp for a reader to pick up; the others go on."""
    _run(tmp_path, KEY)
    other = S.cache_key("b" * 64, 400, "base", 0)

    def compute(eta, d):
        if eta == 0.1:
            raise RuntimeError("Geom2d trimming")
        _writer([])(eta, d)

    (status, _s, _i, _w), _ = _run(tmp_path, other, compute=compute)
    assert status["0.100000"].startswith("FAILED RuntimeError: Geom2d trimming")
    assert status["0.200000"].startswith("ok")
    d = tmp_path / "eta_0.100000"
    assert not (d / f"{NAME}_BeamDyn_Blade.dat").exists() and not (d / S.STAMP).exists()
    assert (d / f"{NAME}_BeamDyn_Blade.dat.stale").exists()


def test_failure_writes_no_stamp_and_is_retried(tmp_path):
    def boom(eta, d):
        raise ValueError("x")
    (status, *_), _ = _run(tmp_path, KEY, etas=(0.5,), compute=boom)
    assert status["0.500000"].startswith("FAILED ValueError")
    assert not (tmp_path / "eta_0.500000" / S.STAMP).exists()
    _st, calls = _run(tmp_path, KEY, etas=(0.5,))
    assert calls == [0.5]


def test_compute_info_is_returned(tmp_path):
    def compute(eta, d):
        _writer([])(eta, d)
        return {"cells": 10}
    (_st, _s, info, _w), _ = _run(tmp_path, KEY, etas=(0.3,), compute=compute)
    assert info == {"0.300000": {"cells": 10}}
