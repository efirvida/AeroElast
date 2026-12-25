"""An LE / TE reinforcement band that is zero at every station is a band that is not there (L5 T116).

``KeyPoints.generate`` holds the first nonzero width inboard and tapers the last one outboard; an all-zero band has
neither, and used to stop the read of the yaml with a numpy ``ValueError`` on an empty index array.
"""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
import yaml

from aeroelast.models.blade.numad.objects.blade import Blade
from aeroelast.models.blade.numad.objects.keypoints import KeyPoints

OFFICIAL = Path(__file__).resolve().parents[2] / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
ARRAYS = ("key_points", "key_arcs", "key_cpos", "key_areas", "le_bond", "te_bond")
CASES = [("leband",), ("teband",), ("leband", "teband")]


@pytest.fixture(scope="module")
def blade():
    b = Blade()
    b.read_yaml(str(OFFICIAL))
    return b


def keypoints(blade, **bands):
    """Keypoints of the official blade with the given band arrays [mm], and the definition they were built from."""
    definition = deepcopy(blade.definition)
    for name, band in bands.items():
        setattr(definition, name, np.array(band, float))
    return KeyPoints().generate(definition, blade.geometry), definition


def filled(blade, names, value):
    return {name: np.full(len(blade.ispan), value) for name in names}


@pytest.mark.parametrize("names", CASES, ids="+".join)
def test_all_zero_band_gets_the_minimum_regions_and_stays_zero(blade, names):
    kp, definition = keypoints(blade, **filled(blade, names, 0.0))
    for name in ARRAYS:
        assert np.isfinite(getattr(kp, name)).all(), name
    arcs = kp.key_arcs
    assert (np.diff(arcs, axis=0) >= 0).all()
    for name in names:
        assert not np.any(getattr(definition, name)), f"{name}: a width was invented"
    if "leband" in names:
        np.testing.assert_allclose(arcs[5], 0.01 * arcs[0], rtol=1e-12)
        np.testing.assert_allclose(arcs[7], 0.01 * arcs[12], rtol=1e-12)
    if "teband" in names:
        np.testing.assert_allclose(arcs[2], 0.98 * arcs[0], rtol=1e-12)
        np.testing.assert_allclose(arcs[10], 0.96 * arcs[12], rtol=1e-12)


@pytest.mark.parametrize("names", CASES, ids="+".join)
def test_all_zero_band_is_the_limit_of_a_vanishing_band(blade, names):
    zero, _ = keypoints(blade, **filled(blade, names, 0.0))
    tiny, _ = keypoints(blade, **filled(blade, names, 1e-6))
    for name in ARRAYS:
        np.testing.assert_array_equal(getattr(zero, name), getattr(tiny, name), err_msg=name)


@pytest.mark.parametrize("zeroed, kept_rows", [("leband", (2, 10)), ("teband", (5, 7))])
def test_the_other_band_is_untouched(blade, zeroed, kept_rows):
    full, _ = keypoints(blade)
    kp, _ = keypoints(blade, **filled(blade, [zeroed], 0.0))
    for row in kept_rows:
        np.testing.assert_array_equal(kp.key_arcs[row], full.key_arcs[row])


def test_partly_zero_band_is_held_inboard_and_tapered_outboard(blade):
    """The rule for a band that exists somewhere (green before T116 as well)."""
    band = np.zeros(len(blade.ispan))
    band[10:20] = 300.0
    kp, definition = keypoints(blade, leband=band)
    held = band.copy()
    held[:10] = 300.0
    np.testing.assert_array_equal(kp.key_arcs[:, :20], keypoints(blade, leband=held)[0].key_arcs[:, :20])
    np.testing.assert_array_equal(definition.leband[:20], band[:20])
    np.testing.assert_allclose(definition.leband[20:], 300.0 * 0.75 ** np.arange(1, len(band) - 19), rtol=1e-12)


def constant_section(node, eta):
    """Every ``{grid, values}`` of the source frozen at its value at ``eta``."""
    if isinstance(node, dict):
        if "grid" in node and "values" in node:
            value = float(np.interp(eta, node["grid"], node["values"]))
            return {"grid": [0.0, 1.0], "values": [value, value]}
        return {k: constant_section(v, eta) for k, v in node.items()}
    if isinstance(node, list):
        return [constant_section(v, eta) for v in node]
    return node


def test_constant_section_yaml_without_reinforcement_reads(tmp_path):
    """The outboard section of the official blade (eta 0.90: both widths and thicknesses are zero) as a straight prism."""
    source = yaml.safe_load(OFFICIAL.read_text())
    source["components"]["blade"] = constant_section(source["components"]["blade"], 0.90)
    source["components"]["blade"]["reference_axis"]["z"]["values"] = [0.0, 30.0]
    path = tmp_path / "prism.yaml"
    path.write_text(yaml.safe_dump(source, sort_keys=False))
    blade = Blade()
    blade.read_yaml(str(path))
    assert not np.any(blade.definition.leband) and not np.any(blade.definition.teband)
    components = {ply.component for stack in blade.stackdb.stacks.flat for ply in stack.plygroups}
    assert "Shell_skin" in components
    assert not [c for c in components if "reinforcement" in c]
