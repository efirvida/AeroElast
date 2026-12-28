"""A YAML-driven gmsh blade mesh must state its sizing, and say what it built (AGENTS.md rule 9; l3-v2-closure.md L38).

Before the L3 v2 closure the two production entry points that build ``GmshBladeMesh`` from a YAML (``FSIRunner`` and the
BEM-FSI participant CLI) injected ``element_size=0.25`` when the YAML gave no sizing, while ``BladeMesh`` with no sizing
builds the chord-scaled N20 mesh: the same mesher, two silent defaults.  Rule 9 forbids a silent mesh: the sizing is
stated or the run stops, and the resolved configuration is logged.

Since 2026-12-28 a mesh built from a case file also gets the web floor (``web_min_thickness`` 0.001 m) unless the case says
``null``; the descriptions expected here were updated to that default.
"""

from __future__ import annotations

import logging

import pytest

from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh, gmsh_blade_from_config

YAML = "blade.yaml"  # never read: the generator is only constructed and described, the mesher is not run


def test_no_sizing_is_refused_with_the_rule():
    with pytest.raises(ValueError, match="element_size or chord_divisions"):
        gmsh_blade_from_config(YAML, {}, default_skin="mid")


def test_element_size_builds_the_uniform_mesh():
    gen = gmsh_blade_from_config(YAML, {"element_size": 0.2, "h_range": [0.05, 0.25]}, default_skin="mid")
    assert isinstance(gen, GmshBladeMesh)
    assert gen.element_size == 0.2 and gen.chord_divisions is None and gen.h_range == (0.05, 0.25)
    assert gen.describe() == ("GmshBladeMesh yaml=blade.yaml sizing=uniform element_size=0.2 h_range=(0.05, 0.25) "
                              "skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001")


def test_chord_divisions_builds_the_chord_scaled_mesh_without_an_element_size():
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "span_aspect": 1}, default_skin="oml")
    assert gen.chord_divisions == 20.0 and gen.span_aspect == 1.0 and gen.skin_reference == "oml"
    assert gen.describe() == ("GmshBladeMesh yaml=blade.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 "
                              "min_band_elements=2 min_band_fraction=1 skin_reference=oml eta_bounds=(0.0, 1.0) tip_cap=True "
                              "web_min_thickness=0.001")


def test_skin_reference_in_the_config_wins_over_the_entry_point_default():
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "skin_reference": "mid"}, default_skin="oml")
    assert gen.skin_reference == "mid"


def test_generate_logs_the_resolved_configuration(monkeypatch, caplog):
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid")
    # the stubbed ``_arrays`` is empty, so the tip cap (default on since 5bf56275) has nothing to close, and
    # neither has the web floor: opt out of both through the block
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "tip_cap": False, "web_min_thickness": None}, default_skin="mid")

    class _Mesh:
        node_count, elements_count, numad_mesh_data = 38485, 39648, {}

    monkeypatch.setattr(gen, "_arrays", lambda: {})
    monkeypatch.setattr("aeroelast.core.mesh.gmsh_blade.mesh_from_arrays", lambda arrays, skin, renumber=None: (_Mesh(), None))
    with caplog.at_level(logging.INFO, logger="aeroelast.core.mesh.gmsh_blade"):
        gen.generate()
    assert ("GmshBladeMesh yaml=blade.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 "
            "min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=False -> nodes=38485 elements=39648") in caplog.text


@pytest.mark.parametrize("params", [{"element_size": None}, {"chord_divisions": None},
                                    {"element_size": None, "chord_divisions": None}])
def test_a_blank_sizing_key_is_refused_like_a_missing_one(params):
    """``element_size:`` left blank loads as None; it states no sizing (native review R3-001)."""
    with pytest.raises(ValueError, match="element_size or chord_divisions"):
        gmsh_blade_from_config(YAML, params, default_skin="mid")


def test_a_blank_key_beside_a_stated_sizing_keeps_the_stated_one():
    gen = gmsh_blade_from_config(YAML, {"element_size": None, "chord_divisions": 20}, default_skin="mid")
    assert gen.chord_divisions == 20 and gen.element_size is not None


def test_tip_cap_reaches_the_generator_and_the_description():
    """``tip_cap`` was dropped by ``gmsh_blade_from_config`` (``_GMSH_SIZING_KEYS`` lacked it) and absent from ``describe()``."""
    default = gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid")
    off = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "tip_cap": False}, default_skin="mid")
    assert default.tip_cap is True and off.tip_cap is False
    assert "tip_cap=True" in default.describe() and "tip_cap=False" in off.describe()


def test_eta_bounds_reach_the_generator_as_a_tuple():
    """Forwarded since e5a300e (before, the entry points dropped it silently; no tracked case YAML sets it, R3-002)."""
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "eta_bounds": [0.1, 0.9]}, default_skin="mid")
    assert gen.eta_bounds == (0.1, 0.9)


def test_the_real_mesh_model_exposes_the_counts_the_log_line_reads():
    """``generate()`` logs ``node_count`` / ``elements_count`` of the MeshModel; the logging test uses a stand-in (R3-003)."""
    from aeroelast.core.mesh.model import MeshModel

    assert isinstance(MeshModel.node_count, property) and isinstance(MeshModel.elements_count, property)
