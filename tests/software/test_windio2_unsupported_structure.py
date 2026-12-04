"""windIO 2.x structure fields the shell model does not build must be refused, not silently dropped.

``components.blade.structure.trailing_edge_adhesive`` and ``webs[].flanges`` (with their ``bondline``) are optional
windIO 2.x fields (how_to_build_a_turbine_model, "Trailing edge adhesive", "Web flanges").  The blade laminate reader
consumes ``layers``, ``webs`` and ``anchors`` only, so a yaml that declares them would give a shell without the
adhesive or the flanges and no message.  The official IEA-15 file declares neither and keeps loading.
"""

import copy

import pytest
import yaml

from aeroelast.models.blade.numad.objects.windio2_laminate import WindIO2Laminate
from tests.support.paths import V2_BLADE_YAML


@pytest.fixture(scope="module")
def official():
    return yaml.safe_load(V2_BLADE_YAML.read_text())


def test_official_blade_declares_neither_and_loads(official):
    structure = official["components"]["blade"]["structure"]
    assert "trailing_edge_adhesive" not in structure
    assert not any("flanges" in web for web in structure["webs"])
    assert WindIO2Laminate(official).layers


def test_trailing_edge_adhesive_is_refused(official):
    data = copy.deepcopy(official)
    data["components"]["blade"]["structure"]["trailing_edge_adhesive"] = {
        "material": "adhesive",
        "anchor_ss_start": {"name": "TE", "handle": "start_nd_arc"},
        "anchor_ss_end": {"name": "TE_reinforcement_SS", "handle": "end_nd_arc"},
        "anchor_ps_start": {"name": "TE", "handle": "end_nd_arc"},
        "anchor_ps_end": {"name": "TE_reinforcement_PS", "handle": "start_nd_arc"},
    }
    with pytest.raises(ValueError, match="trailing_edge_adhesive is not supported"):
        WindIO2Laminate(data)


def test_web_flanges_are_refused(official):
    data = copy.deepcopy(official)
    data["components"]["blade"]["structure"]["webs"][0]["flanges"] = [{
        "type": "L", "side": "suction",
        "bondline": {"material": "adhesive", "thickness": {"grid": [0.0, 1.0], "values": [0.02, 0.01]}},
    }]
    with pytest.raises(ValueError, match="web0: flanges .* not supported"):
        WindIO2Laminate(data)
