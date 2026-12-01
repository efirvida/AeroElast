"""A windIO layer whose explicit nd_arc arrays contradict its declared ``width`` stops the v2 reader (odd/tasks/l3-cross-model-multiblade.md S12).

windIO 2.x defines ``width`` as metres of anchor arc (``turbine_schema.yaml``, ``structure.anchors.width``).  The mesher reads only the
explicit ``start_nd_arc`` / ``end_nd_arc`` arrays, so the official IEA-3.4 yaml (TE_reinforcement_PS ``start_nd_arc`` is a YAML alias of a
0.0 fibre-orientation grid, TE_reinforcement_SS ``end_nd_arc`` is [1, 1], width 0.4 m) silently spans the whole perimeter.  IEA-15, IEA-22 and
the IEA-3.4 ``width_m`` yaml (width honoured as metres of arc) are consistent enough to load.
"""
import re
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
import yaml

from aeroelast.models.blade.numad.objects.blade import Blade
from aeroelast.models.blade.windio import normalize_windio

REPO = Path(__file__).resolve().parents[2]
IEA15 = REPO / "tests" / "IEA15MW" / "reference" / "upstream" / "IEA-15-240-RWT.yaml"
IEA22 = REPO / "tests" / "IEA22MW" / "reference" / "upstream" / "IEA-22-280-RWT.yaml"
IEA34 = REPO / "tests" / "IEA34" / "reference" / "upstream" / "IEA-3.4-130-RWT.yaml"
IEA34_WIDTH_M = REPO / "logs" / "l3xm" / "iea34" / "t10a" / "yaml" / "IEA-3.4-130-RWT_tewidth_m.yaml"

CHORD = 2.0  # m; the ellipse below (semi-axes 0.5 x 0.1 per unit chord) has a polyline perimeter of ~2.1 chords = ~4.2 m
WIDTH = 0.4  # m of arc -> nd 0.095 of the perimeter


def _ellipse():
    t = np.linspace(0.0, 2.0 * np.pi, 161)
    return {"x": (0.5 + 0.5 * np.cos(t)).tolist(), "y": (0.1 * np.sin(t)).tolist()}


def _turbine(start, end):
    """Minimal windIO 2.0 turbine: 10 m blade, constant chord, one airfoil, one layer ``TE_reinf`` whose same-named anchor declares ``WIDTH``."""
    grid = [0.0, 1.0]

    def flat(v):
        return {"grid": grid, "values": [v, v]}

    structure = {
        "anchors": [
            {"name": "TE_reinf", "width": {"grid": [0.1, 0.8], "values": [WIDTH, WIDTH], "defines": ["start_nd_arc"]},
             "start_nd_arc": start, "end_nd_arc": end},
        ],
        "webs": [],
        "layers": [{"name": "TE_reinf", "material": "ud", "start_nd_arc": {"anchor": {"name": "TE_reinf", "handle": "start_nd_arc"}},
                    "end_nd_arc": {"anchor": {"name": "TE_reinf", "handle": "end_nd_arc"}}, "thickness": flat(0.005),
                    "fiber_orientation": flat(0.0)}],
    }
    return {
        "windIO_version": "2.0",
        "components": {"blade": {
            "reference_axis": {"x": flat(0.0), "y": flat(0.0), "z": {"grid": grid, "values": [0.0, 10.0]}},
            "outer_shape": {
                "chord": flat(CHORD), "twist": flat(0.0), "section_offset_x": flat(0.0), "section_offset_y": flat(0.5 * CHORD),
                "rthick": flat(0.2),
                "airfoils": [{"name": "ell", "spanwise_position": 0.0, "weight": [1.0]},
                             {"name": "ell", "spanwise_position": 1.0, "weight": [1.0]}],
            },
            "structure": structure,
        }},
        "airfoils": [{"name": "ell", "coordinates": _ellipse(), "rthick": flat(0.2), "polars": []}],
        "materials": [],
    }


CONSISTENT = ({"grid": [0.1, 0.8], "values": [0.9045, 0.9045]}, {"grid": [0.0, 1.0], "values": [1.0, 1.0]})
# the official IEA-3.4 pattern: start is the alias of a 0.0 fibre-orientation grid on [0.1, 0.8], end is the TE anchor (1.0)
PLACEHOLDER = ({"grid": [0.1, 0.8], "values": [0.0, 0.0]}, {"grid": [0.0, 1.0], "values": [1.0, 1.0]})


def _assert_width_error(caught):
    from aeroelast.models.blade import windio  # noqa: PLC0415

    assert type(caught.value) is windio.WindIOWidthError
    assert isinstance(caught.value, ValueError)
    return str(caught.value)


def test_placeholder_arrays_contradicting_width_raise_a_specific_error():
    with pytest.raises(ValueError) as caught:
        normalize_windio(_turbine(*PLACEHOLDER))
    message = _assert_width_error(caught)
    for fragment in ("'TE_reinf'", "width is 0.4 m of arc", "outer perimeter", "eta 0.1..0.8", "start 0, end 1"):
        assert fragment in message, message
    ratio = float(re.search(r"([\d.]+)x the width", message).group(1))
    assert ratio == pytest.approx(4.2 / WIDTH, rel=0.05), message  # whole ~4.2 m perimeter claimed for a 0.4 m layer


def test_arrays_consistent_with_width_are_accepted_and_width_is_still_copied_to_the_layer():
    out = normalize_windio(_turbine(*CONSISTENT))
    layer = out["components"]["blade"]["structure"]["layers"][0]
    assert layer["width"] == {"grid": [0.1, 0.8], "values": [WIDTH, WIDTH]}
    assert layer["start_nd_arc"] == CONSISTENT[0] and layer["end_nd_arc"] == CONSISTENT[1]


def test_check_width_false_skips_the_check_and_the_input_is_never_modified():
    data = _turbine(*PLACEHOLDER)
    before = deepcopy(data)
    out = normalize_windio(data, check_width=False)
    assert data == before
    assert out["components"]["blade"]["structure"]["layers"][0]["start_nd_arc"] == PLACEHOLDER[0]


def test_layer_without_its_own_width_is_not_checked():
    data = _turbine(*PLACEHOLDER)
    del data["components"]["blade"]["structure"]["anchors"][0]["width"]
    normalize_windio(data)


def _load(path):
    return yaml.load(path.read_bytes(), Loader=yaml.Loader)


def test_official_iea34_yaml_raises_naming_the_te_reinforcement_layer():
    with pytest.raises(ValueError) as caught:
        Blade().read_yaml(str(IEA34))  # the entry point the shell mesher uses
    message = _assert_width_error(caught)
    assert "'TE_reinforcement_PS'" in message and "width is 0.4 m of arc" in message and "eta 0.1..0.8" in message, message
    normalize_windio(_load(IEA34), check_width=False)  # the data conversion itself is still available on request


@pytest.mark.parametrize("path", [IEA15, IEA22, IEA34_WIDTH_M], ids=["iea15", "iea22", "iea34_width_m"])
def test_consistent_yamls_load_through_the_mesher_reader(path):
    blade = Blade().read_yaml(str(path))
    assert blade.windio2_topology is not None
    normalize_windio(_load(path))


# --- the BEM / aero reader never looks at layers: the guard must not reach it -----------------------------------------------------------------
def test_aero_loads_the_official_iea34_yaml_and_gives_the_same_shape_as_the_width_m_yaml():
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    official, width_m = load_blade_aero(str(IEA34)), load_blade_aero(str(IEA34_WIDTH_M))
    assert float(official.r[-1]) == pytest.approx(65.0, abs=1e-3)  # the 3.4 MW blade, 130 m rotor; the placeholder TE arcs are structure, not aerodynamics
    for name in ("r", "chord", "twist"):
        assert np.array_equal(getattr(official, name), getattr(width_m, name)), name


def test_aero_load_of_iea15_is_unchanged_and_the_guard_never_alters_the_normalized_data():
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    blade = load_blade_aero(str(IEA15))
    assert (len(blade.r), float(blade.r[-1]), float(np.max(blade.chord))) == (53, 120.97, pytest.approx(5.764836827022541))
    for path in (IEA15, IEA22):
        assert normalize_windio(_load(path)) == normalize_windio(_load(path), check_width=False)
