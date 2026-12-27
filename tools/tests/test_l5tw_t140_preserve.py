"""T140 item 2: ``tools/l5tw_t61_preserve.py`` runs on a tree where an absent ``bem.twist_estimator`` is no longer the ring (T127).

The tool's premise was "key absent == ring".  It holds only where the default IS the ring: there the tool records both; elsewhere it
records the ``ring`` family only and says so (an "absent" record would be the flat cut, which the differential was never about).
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
TRACKED = REPO / "logs" / "l5_twoway" / "t61" / "preserve_tree.json"


def _tool():
    pytest.importorskip("aeroelast")
    spec = importlib.util.spec_from_file_location("l5tw_t61_preserve", REPO / "tools" / "l5tw_t61_preserve.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_the_absent_key_is_recorded_only_where_it_reads_the_ring():
    mod = _tool()
    from aeroelast.solvers.bem import fsi_participant as fp

    assert mod.absent_key_reads(fp) == fp.TWIST_ESTIMATOR_DEFAULT
    assert mod.record_keys("ring") == ("absent", "ring") and mod.record_keys("flat_cut") == ("ring",)
    assert mod.absent_key_reads(object()) == "ring"  # a tree older than T61 has no constant: the ring was the only read


def test_the_section_records_run_on_this_tree_and_reproduce_the_tracked_ring_digests(capsys):
    mod = _tool()
    from aeroelast.solvers.bem import fsi_participant as fp

    rec = mod.section_records()  # was: AttributeError: 'BEMFSIParticipant' object has no attribute '_strip_centres'
    keys = mod.record_keys(mod.absent_key_reads(fp))
    assert len(rec) == 2 * len(keys) * 5 and all(k.startswith("section|") for k in rec)
    if fp.TWIST_ESTIMATOR_DEFAULT != "ring":
        assert not any("key=absent" in k for k in rec)
    if not TRACKED.is_file():
        pytest.skip(f"{TRACKED} absent")
    tracked = json.loads(TRACKED.read_text())
    ring = {k: v for k, v in rec.items() if "key=ring" in k}
    assert len(ring) == 10 and all(tracked[k] == v for k, v in ring.items())  # T61's stored ring digests, bit for bit
