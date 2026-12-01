"""Unit tests of the pure helpers of ``tools/l3xm_t10a_tewidth_gate.py`` (odd/tasks/l3-cross-model-multiblade.md, T10a): band integrals, shell band
binning, interval merging, the TE-width arrays and the text replacement of the two placeholder anchors of the official IEA-3.4 yaml.  No mesh, no solver."""

from __future__ import annotations

import difflib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
TOOLS = REPO_ROOT / "tools"
sys.path.insert(0, str(TOOLS))

import l3xm_t10a_tewidth_gate as G  # noqa: E402

OFFICIAL = REPO_ROOT / "tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml"


def _structure(text):
    return yaml.load(text, Loader=yaml.Loader)["components"]["blade"]["structure"]


def test_import_has_no_side_effect():
    out = subprocess.run([sys.executable, "-I", "-c", f"import sys; sys.path.insert(0, {str(TOOLS)!r}); import l3xm_t10a_tewidth_gate"],
                         capture_output=True, text=True, check=False)
    assert out.returncode == 0, out.stderr[-400:]
    assert out.stdout == ""


def test_band_integral_exact_on_piecewise_linear():
    x, y = [0.0, 0.5, 1.0], [2.0, 2.0, 4.0]
    assert G.band_integral(x, y, 0.0, 1.0) == pytest.approx(1.0 + 1.5)
    assert G.band_integral(x, y, 0.25, 0.75) == pytest.approx(0.25 * 2.0 + 0.25 * 2.5)  # knot at 0.5 inside the band
    assert G.band_integral(x, y, 0.3, 0.3) == 0.0


def test_band_table_sums_to_the_total():
    x, y = np.linspace(0, 1, 11), np.linspace(10, 1, 11)
    rows = G.band_table(G.BAND_EDGES, lambda a, b: G.band_integral(x, y, a, b), 60.0)
    assert sum(r[2] for r in rows) == pytest.approx(60.0 * G.band_integral(x, y, 0, 1))
    assert rows[0][3] == pytest.approx(60.0 * G.band_integral(x, y, 0.0, 0.05) / (60.0 * 0.05))


def test_shell_bands_conserve_mass_and_include_the_tip():
    z = np.array([0.0, 1.0, 2.9, 3.0, 6.0])
    m = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    rows = G.shell_bands(z, m, (0.0, 0.5, 1.0), 6.0)
    assert [r[2] for r in rows] == [6.0, 9.0]  # z = 3.0 (eta 0.5) belongs to the upper band, z = 6.0 (eta 1) is included
    assert rows[0][3] == pytest.approx(6.0 / (6.0 * 0.5))


def test_merge_intervals():
    assert G.merge_intervals([(0.5, 0.7), (0.0, 0.2), (0.2, 0.3)]) == [(0.0, 0.3), (0.5, 0.7)]
    assert G.merge_intervals([(0.0, 1.0), (0.2, 0.3)]) == [(0.0, 1.0)]
    assert G.merge_intervals([]) == []


def test_te_width_arrays_are_metres_over_perimeter():
    ps, ss = G.te_width_arrays([8.0, 4.0], 0.4)
    assert ps == pytest.approx([0.95, 0.9])
    assert ss == pytest.approx([0.05, 0.1])
    assert np.allclose(1.0 - ps, ss)  # symmetric about the TE


def test_official_yaml_carries_the_placeholder_arcs():
    s = _structure(OFFICIAL.read_text())
    anchors = {a["name"]: a for a in s["anchors"]}
    ps, ss = anchors["TE_reinforcement_PS"], anchors["TE_reinforcement_SS"]
    assert ps["width"]["values"] == [0.4, 0.4] and ps["width"]["defines"] == ["start_nd_arc"]
    assert ss["width"]["values"] == [0.4, 0.4] and ss["width"]["defines"] == ["end_nd_arc"]
    assert ps["start_nd_arc"]["values"] == [0.0, 0.0]  # the YAML alias of the layer's fibre-orientation dictionary
    assert ss["end_nd_arc"]["values"] == [1.0, 1.0]


def test_replace_te_anchors_changes_only_the_two_arcs():
    text = OFFICIAL.read_text()
    grid = [0.1, 0.4, 0.8]
    new = G.replace_te_anchors(text, grid, [0.96, 0.95, 0.9], [0.04, 0.05, 0.1])
    s = _structure(new)
    anchors = {a["name"]: a for a in s["anchors"]}
    assert anchors["TE_reinforcement_PS"]["start_nd_arc"] == {"grid": grid, "values": [0.96, 0.95, 0.9]}
    assert anchors["TE_reinforcement_SS"]["end_nd_arc"] == {"grid": grid, "values": [0.04, 0.05, 0.1]}
    # width / defines and the other handle of each anchor stay as in the official file
    assert anchors["TE_reinforcement_PS"]["width"]["values"] == [0.4, 0.4]
    old = _structure(text)
    old_anchors = {a["name"]: a for a in old["anchors"]}
    assert anchors["TE_reinforcement_PS"]["end_nd_arc"] == old_anchors["TE_reinforcement_PS"]["end_nd_arc"]
    assert anchors["TE_reinforcement_SS"]["start_nd_arc"] == old_anchors["TE_reinforcement_SS"]["start_nd_arc"]
    assert anchors["TE_reinforcement_SS"]["width"] == old_anchors["TE_reinforcement_SS"]["width"]
    removed = [ln for ln in difflib.unified_diff(text.splitlines(), new.splitlines(), lineterm="", n=0) if ln.startswith("-") and not ln.startswith("---")]
    assert len(removed) == 3 and "*id003" in removed[0] and "values: [1.0, 1.0]" in removed[2]  # the alias line, the SS placeholder grid and values
    # every other layer and anchor is untouched
    assert s["layers"] == old["layers"]
    assert [n for n in anchors if n not in ("TE_reinforcement_PS", "TE_reinforcement_SS")] == [n for n in old_anchors if n not in ("TE_reinforcement_PS", "TE_reinforcement_SS")]
    assert all(anchors[n] == old_anchors[n] for n in anchors if n not in ("TE_reinforcement_PS", "TE_reinforcement_SS"))


def test_replace_te_anchors_rejects_a_file_without_the_placeholders():
    with pytest.raises(AssertionError):
        G.replace_te_anchors("anchors:\n", [0.1, 0.8], [0.9, 0.9], [0.1, 0.1])


def test_topology_of_the_official_file_is_still_readable_as_data():
    """The official placeholder arcs are rejected by the mesher path (S12) but the tool inspects them as data (``check_width=False``)."""
    topo = G._topology(OFFICIAL)
    assert G.perimeter(topo, 0.5) == pytest.approx(6.69, rel=0.01)


def test_measure_official_no_longer_rebuilds_the_mesh_and_never_overwrites_the_stored_result(capsys):
    import argparse

    stored = G.OUT / "official" / "result.json"
    before = stored.read_bytes() if stored.exists() else None
    G.cmd_measure(argparse.Namespace(label="official"))
    assert "rejected by the mesher" in capsys.readouterr().out
    assert (stored.read_bytes() if stored.exists() else None) == before
