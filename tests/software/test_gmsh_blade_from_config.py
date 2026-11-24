"""A YAML-driven gmsh blade mesh must state its sizing, and say what it built (AGENTS.md rule 9; l3-v2-closure.md L38).

Before the L3 v2 closure the two production entry points that build ``GmshBladeMesh`` from a YAML (``FSIRunner`` and the
BEM-FSI participant CLI) injected ``element_size=0.25`` when the YAML gave no sizing, while ``BladeMesh`` with no sizing
builds the chord-scaled N20 mesh: the same mesher, two silent defaults.  Rule 9 forbids a silent mesh: the sizing is
stated or the run stops, and the resolved configuration is logged.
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
                              "skin_reference=mid eta_bounds=(0.0, 1.0)")


def test_chord_divisions_builds_the_chord_scaled_mesh_without_an_element_size():
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "span_aspect": 1}, default_skin="oml")
    assert gen.chord_divisions == 20.0 and gen.span_aspect == 1.0 and gen.skin_reference == "oml"
    assert gen.describe() == ("GmshBladeMesh yaml=blade.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 "
                              "min_band_elements=2 min_band_fraction=1 skin_reference=oml eta_bounds=(0.0, 1.0)")


def test_skin_reference_in_the_config_wins_over_the_entry_point_default():
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "skin_reference": "mid"}, default_skin="oml")
    assert gen.skin_reference == "mid"


def test_generate_logs_the_resolved_configuration(monkeypatch, caplog):
    gen = gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid")

    class _Mesh:
        node_count, elements_count, numad_mesh_data = 38485, 39648, {}

    monkeypatch.setattr(gen, "_arrays", lambda: {})
    monkeypatch.setattr("aeroelast.core.mesh.gmsh_blade.mesh_from_arrays", lambda arrays, skin, renumber=None: (_Mesh(), None))
    with caplog.at_level(logging.INFO, logger="aeroelast.core.mesh.gmsh_blade"):
        gen.generate()
    assert ("GmshBladeMesh yaml=blade.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 "
            "min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) -> nodes=38485 elements=39648") in caplog.text
