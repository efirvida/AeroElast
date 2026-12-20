"""L5 T84 step 2 gates (tools/l5tw_t84_gate.py): the area part and the mass part of gate G-A, the material-area reader, and the table builder.

Pre-set values are those of logs/l5_twoway/t84/README.md section 2 (area: 1 %; mass: S-1 rule, mean |rel| and every station within 5 % over eta 0.20-0.85).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_gate as G  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def test_material_areas_sums_cells_by_the_name_of_their_matid():
    mat = np.array([1, 2, 2, 3, 1])
    area = np.array([1.0, 2.0, 3.0, 4.0, 0.5])
    names = ["1:glass", "2:CarbonUD", "3:foam"]
    assert G.material_areas(mat, area, names) == {"glass": 1.5, "CarbonUD": 5.0, "foam": 4.0}


def test_material_areas_rejects_a_matid_without_a_name():
    with pytest.raises(KeyError):
        G.material_areas(np.array([9]), np.array([1.0]), ["1:glass"])


def test_area_gate_passes_at_exactly_one_percent_and_fails_beyond():
    assert G.area_gate(1.01, 1.0)["ok"] is True
    assert G.area_gate(0.99, 1.0)["ok"] is True
    r = G.area_gate(0.9896, 1.0)
    assert r["ok"] is False and r["rel"] == pytest.approx(-0.0104)


def test_area_gate_reports_the_signed_relative_difference():
    assert G.area_gate(0.1464, 0.16093)["rel"] == pytest.approx(0.1464 / 0.16093 - 1.0)


def test_mass_gate_uses_only_the_stations_inside_the_band_and_both_criteria():
    etas = [0.1, 0.2, 0.5, 0.85, 0.9]
    ref = [100.0, 100.0, 100.0, 100.0, 100.0]
    m = [200.0, 101.0, 99.0, 104.0, 300.0]  # the 0.1 and 0.9 stations are outside 0.20-0.85 and must not count
    r = G.mass_gate(etas, m, ref)
    assert r["n"] == 3
    assert r["mean_abs_rel"] == pytest.approx((0.01 + 0.01 + 0.04) / 3)
    assert r["max_abs_rel"] == pytest.approx(0.04) and r["ok"] is True


def test_mass_gate_fails_when_one_station_is_beyond_the_band_even_if_the_mean_passes():
    etas = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7]
    ref = [100.0] * 6
    m = [100.0, 100.0, 100.0, 100.0, 100.0, 106.0]
    r = G.mass_gate(etas, m, ref)
    assert r["mean_abs_rel"] < 0.05 < r["max_abs_rel"] and r["ok"] is False


def test_yaml_mass_is_the_inertia_matrix_mass_grid_interpolated():
    y = G.load_yaml(YAML)
    ine = y["components"]["blade"]["structure"]["elastic_properties"]["inertia_matrix"]
    assert G.yaml_mass(y, [ine["grid"][5]])[0] == pytest.approx(ine["mass"][5])


def test_table_builder_reproduces_the_stored_sonata_table_from_the_stored_station_files(tmp_path):
    """PRESERVE: the same files through the same loader give the stored `sonata_yaml.json` K and M to 0.0 (so a regenerated directory goes through a known path)."""
    out = tmp_path / "t.json"
    G.build_table(None, out, label="control")
    new = json.loads(out.read_text())
    old = json.loads((REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json").read_text())
    assert new["eta"] == old["eta"]
    assert np.max(np.abs(np.array(new["K"]) - np.array(old["K"]))) == 0.0
    assert np.max(np.abs(np.array(new["M"]) - np.array(old["M"]))) == 0.0
    assert set(old) <= set(new)


def test_diagonal_ratios_are_new_over_old_of_ea_eib_eif_gj():
    K1 = np.tile(np.diag([1.0, 1.0, 2.0, 3.0, 4.0, 5.0]), (2, 1, 1))
    K2 = K1 * np.array([1, 1, 1.1, 1.2, 1.3, 1.4]).reshape(1, 6, 1) * np.array([1, 1, 1, 1, 1, 1]).reshape(1, 1, 6)
    r = G.diagonal_ratios(K2, K1)
    assert r["EA"] == pytest.approx([1.1, 1.1]) and r["EI_edge"] == pytest.approx([1.2, 1.2])
    assert r["EI_flap"] == pytest.approx([1.3, 1.3]) and r["GJ"] == pytest.approx([1.4, 1.4])


def test_report_of_a_table_against_itself_has_unit_ratios_and_a_mass_gate():
    old = json.loads((REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json").read_text())
    deck = json.loads((REPO / "logs/l3v2/bd_variants/deck_table.json").read_text())
    clt = json.loads((REPO / "logs/l5_twoway/t79/clt_stations.json").read_text())
    r = G.report(old, old, deck, clt, G.load_yaml(YAML))
    for q in ("EA", "EI_edge", "EI_flap", "GJ"):
        assert r["vs_old"]["band_mean_0.20_0.85"][q] == pytest.approx(1.0, abs=1e-12)
    assert set(r["vs_clt"]["stations"]) == {f"{e:.2f}" for e in clt["etas"]}
    assert r["mass_gate"]["n"] == 14 or r["mass_gate"]["n"] > 10
    assert set(r["vs_deck"]["band_mean_0.25_0.65"]) == {"EA", "EI_edge", "EI_flap", "GJ"}
