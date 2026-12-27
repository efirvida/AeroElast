"""T140 item 4: ``tools/ladder_case3_run.py setup`` builds its static reference with the estimator the coupled case asks for.

The coupled run reads ``bem.twist_estimator`` of the generated ``fluid.yaml`` (``ring``, pinned in the template by T136).  The static
reference was built by a key-less ``wing_participant`` and so read the default (``flat_cut`` since T127): with ``--weights equal`` the two
halves of the tool's comparison were two different estimators.  Small mesh: this pins WHICH read is used, it is not a physical number.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
MESH, STRIPS, RATIO, AC, ALPHA0 = (40, 4), 10, 0.6, 0.25, 1.0e-3


def _tool():
    pytest.importorskip("aeroelast")
    spec = importlib.util.spec_from_file_location("ladder_case3_run", REPO / "tools" / "ladder_case3_run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _setup(tmp_path, tag, *extra):
    mod = _tool()
    out = tmp_path / tag
    argv = ["setup", "--out", str(out), "--tag", tag, "--ratio", str(RATIO), "--ac", str(AC), "--mesh", *map(str, MESH), "--strips", str(STRIPS), *extra]
    assert mod.main(argv) in (0, None)
    return out


def _static_tip(estimator, weights):
    from tests.validation.fsi_analytic import case3_helpers as h

    case = h.build_wing(*MESH)
    structure = h.WingStructure(case)
    gj = h.torsion_rigidity(structure)["gj_slope"]
    e = (0.5 - AC) * h.CHORD - h.shear_centre(structure)["x_sc"]
    q = RATIO * h.Divergence(gj, h.SPAN, h.CHORD, abs(e), h.LIFT_SLOPE, ALPHA0).q_divergence
    kw = {} if estimator is None else {"twist_estimator": estimator}
    p = h.wing_participant(case[1], q=q, alpha0=ALPHA0, n_strips=STRIPS, aerodynamic_center=AC, deformed_twist=True, section_weights=weights, **kw)
    return float(h.static_flow(structure, p)["twist"][-1])


def test_two_way_equal_weights_static_reference_reads_the_estimator_of_the_generated_case(tmp_path):
    out = _setup(tmp_path, "eq", "--weights", "equal")
    asked = yaml.safe_load((out / "fluid.yaml").read_text())["bem"]["twist_estimator"]
    info = json.loads((out / "case.json").read_text())
    tip = json.loads((out / "static.json").read_text())["twist"][-1]
    ring, keyless = _static_tip("ring", "equal"), _static_tip(None, "equal")
    assert asked == "ring" and info["twist_estimator"] == "ring" and info["twist_estimator_effective"] == "ring"
    assert abs(ring - keyless) > 1e-3 * abs(ring), "the two reads must differ here, or the test proves nothing"
    assert tip == pytest.approx(ring, rel=1e-12) and abs(tip - keyless) > 1e-3 * abs(ring)


def test_production_weights_and_one_way_record_the_estimator_too(tmp_path):
    for tag, extra in (("tw", ()), ("ow", ("--one-way",))):
        out = _setup(tmp_path, tag, *extra)
        info = json.loads((out / "case.json").read_text())
        assert info["twist_estimator"] == yaml.safe_load((out / "fluid.yaml").read_text())["bem"]["twist_estimator"] == "ring"
        assert np.isfinite(json.loads((out / "static.json").read_text())["twist"]).all()
