"""pytest plugin of T141 (``-p t141_mutate``): answer the ``reads`` fixture from the arrays a real run dumped, with ONE named change (README section 6).

Environment: ``T141_CACHE`` = the ``measured.json`` of the real run (``strips.box_skin_deg``, ``strips.ring_deg``, ``t7_fallback_strips``: what the participant
returned); ``T141_MUT`` = the mutation id; ``T141_SCRATCH`` = a directory for the scratch copy of the stored reads.  The tracked reference is copied, never edited:
the stored reads are parsed from the COPY exactly as the fixture parses the original (same two expressions).  The real fixture is not run (4 min mesh build).
"""

from __future__ import annotations

import json
import os
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

MUT = os.environ.get("T141_MUT", "M0")
JSON_MUTATIONS = {  # id -> (read, strip, function of the stored value)
    "M1": ("skin_between_arc", 20, lambda v: v + 1e-10),
    "M2": ("skin_between_arc", 28, lambda v: v + 1e-10),
    "M3": ("skin_arc", 52, lambda v: v + 1e-10),
    "M4": ("skin_between_arc", 11, lambda v: 0.0),
    "M5": ("skin_between_arc", 20, lambda v: float("nan")),
}


@pytest.hookimpl(tryfirst=True)
def pytest_fixture_setup(fixturedef, request):
    if fixturedef.argname != "reads":
        return None
    mod = request.module
    cache = json.loads(Path(os.environ["T141_CACHE"]).read_text())
    scratch = Path(os.environ["T141_SCRATCH"]) / MUT
    scratch.mkdir(parents=True, exist_ok=True)
    copy = scratch / "reads.json"
    shutil.copyfile(mod.T53, copy)
    assert copy.resolve() != Path(mod.T53).resolve()
    doc = json.loads(copy.read_text())
    note = "no change"
    if MUT in JSON_MUTATIONS:
        read, k, f = JSON_MUTATIONS[MUT]
        old = doc["strips"][read][k]
        doc["strips"][read][k] = f(old)
        copy.write_text(json.dumps(doc, indent=1) + "\n")
        note = f"scratch copy {copy}: strips.{read}[{k}] {old!r} -> {doc['strips'][read][k]!r}"
    t53 = json.loads(copy.read_text())
    box, ring = np.asarray(cache["strips"]["box_skin_deg"], float), np.asarray(cache["strips"]["ring_deg"], float)
    fallback = [int(k) for k in cache["t7_fallback_strips"]]
    if MUT == "M6":
        fallback.remove(37)
        note = "participant: strip 37 leaves the fallback tuple, its read unchanged"
    elif MUT == "M7":
        fallback = sorted(fallback + [20])
        box[20] = ring[20]
        note = "participant: strip 20 joins the fallback tuple and reads the ring"
    elif MUT == "M8":
        box[11] = ring[11]
        note = "participant: box[11] = ring[11]"
    elif MUT == "M9":
        stored = float(t53["strips"]["skin_between_arc"][28])
        new = ring[28] + 0.05 * np.sign(stored - ring[28])
        note = f"participant: box[28] {box[28]!r} -> {new!r} (ring {ring[28]!r} moved 0.05 deg toward the stored {stored!r})"
        box[28] = new
    elif MUT != "M0" and MUT not in JSON_MUTATIONS:
        raise ValueError(f"unknown mutation {MUT}")
    print(f"\nT141 mutation {MUT}: {note}")
    result = {"ring": ring, "box": box, "t53": {k: np.asarray(v, float) for k, v in t53["strips"].items()}, "ref_r": np.asarray(t53["ref_r"], float),
              "prod": SimpleNamespace(box_skin_fallback_strips=tuple(fallback))}
    fixturedef.cached_result = (result, fixturedef.cache_key(request), None)
    return result
