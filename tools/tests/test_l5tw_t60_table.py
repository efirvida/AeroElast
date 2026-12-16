"""Test of ``tools/l5tw_t60_table.py`` (L5 T60): the verdicts come from the pre-set rules of ``l5tw_t60_core`` applied to the stage JSON."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t60_table as T  # noqa: E402


def _mode(lam, fam, z, web=0.0):  # noqa: D103
    lobe = {"span_extent_m": 1.0, "chord_extent_m": 0.5, "elements_per_half_wave_span": 10.0, "elements_per_half_wave_chord": 5.0, "regions": ["te"]}
    return {"lambda": lam, "family": fam, "z_of_largest_node": z, "web_share": web, "te_nodes_share": 0.5, "lobe": lobe, "edge_wavelength": None}


def test_table_pairs_the_meshes_and_applies_the_discretisation_rule(tmp_path):
    (tmp_path / "modes").mkdir()
    (tmp_path / "ccx").mkdir()
    for n, (lo, lc) in {15: (1.50, 1.30), 20: (1.31, 1.25), 25: (1.26, 1.24)}.items():
        (tmp_path / "modes" / f"modes_n{n}.json").write_text(json.dumps({"modes": {"modes": [_mode(lo, "tip_skin", 113.0)]}}))
        (tmp_path / "ccx" / f"ccx_n{n}.json").write_text(json.dumps({"lambdas": [lc, 1.5, 1.7], "modes": [_mode(lc, "tip_skin", 112.5)]}))
    doc = T.build(tmp_path)
    pair = doc["q1a"]["pairs"]["tip_skin"]
    assert pair["verdict"] == "DISCRETISATION"
    assert pair["d"][25] == (1.26 - 1.24) / 1.24
    assert doc["q1a"]["pairs"]["web_end"]["verdict"] == "NOT AVAILABLE"
    text = T.render(doc)
    assert "DISCRETISATION" in text
    assert "NOT AVAILABLE" in text


def test_table_relabels_a_localised_web_end_mode_from_the_lobe_extent(tmp_path):
    (tmp_path / "modes").mkdir()
    (tmp_path / "ccx").mkdir()
    local = _mode(1.17, "tip_skin", 112.24)
    local["lobe"] = {**local["lobe"], "span_extent_m": 0.25}
    (tmp_path / "modes" / "modes_n15.json").write_text(json.dumps({"modes": {"modes": [_mode(1.5, "tip_skin", 113.0)]}}))
    (tmp_path / "ccx" / "ccx_n15.json").write_text(json.dumps({"lambdas": [1.17, 1.3, 1.6], "modes": [local, _mode(1.3, "tip_skin", 113.0)]}))
    doc = T.build(tmp_path)
    assert doc["q1a"]["lowest_ccx"][15]["web_end"]["lambda"] == 1.17
    assert doc["q1a"]["lowest_ccx"][15]["tip_skin"]["lambda"] == 1.3


def test_table_leaves_a_clustered_ccx_spectrum_out_of_the_pairs(tmp_path):
    (tmp_path / "modes").mkdir()
    (tmp_path / "ccx").mkdir()
    (tmp_path / "modes" / "modes_n22.json").write_text(json.dumps({"modes": {"modes": [_mode(1.32, "tip_skin", 113.0)]}}))
    cluster = [0.9988, 0.9989, 0.999, 0.9991, 0.9992, 0.9993]
    (tmp_path / "ccx" / "ccx_n22.json").write_text(json.dumps({"lambdas": cluster, "modes": [_mode(v, "tip_skin", 112.24) for v in cluster]}))
    doc = T.build(tmp_path)
    assert 22 in doc["q1a"]["ccx_unusable_spectra"]
    assert doc["q1a"]["pairs"]["all"]["verdict"] == "NOT AVAILABLE"
    assert "NOT usable" in T.render(doc)
