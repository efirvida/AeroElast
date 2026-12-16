"""Tests of ``tools/l5tw_t60_plate.py`` (L5 T60 Q1b): the deck of the CalculiX plate and the plate spec read from a modes file."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t60_core as C  # noqa: E402
import l5tw_t60_plate as PL  # noqa: E402

SPEC = {"a": 0.7, "b": 0.5, "h": 0.004, "E": 7.0e10, "nu": 0.3, "n_long": 3, "n_short": 2}


def test_shear_term_of_the_t7_anchor_plate():
    # the T7 steel plate (b / h = 100, square): "Mindlin shear correction 0.06 %"
    assert C.shear_term(1.0, 1.0, 0.01, 210e9, 0.3) == pytest.approx(5.6e-4, rel=0.03)


def test_ccx_deck_has_the_s8r_grid_without_element_centre_nodes():
    deck = PL.ccx_plate_deck(SPEC, 3, 2, "both_steps")
    lines = deck.splitlines()
    n_nodes = sum(1 for ln in lines[lines.index("*NODE") + 1 :] if ln and ln[0].isdigit() and ln.count(",") == 3)
    assert n_nodes == (2 * 3 + 1) * (2 * 2 + 1) - 3 * 2
    assert sum(1 for ln in lines if ln and ln[0].isdigit() and ln.count(",") == 8) == 3 * 2  # one S8R element line per element: id + 8 nodes
    assert "*ELEMENT, TYPE=S8R, ELSET=EALL" in lines


def test_ccx_deck_edge_forces_add_up_to_the_edge_load_and_oppose():
    deck = PL.ccx_plate_deck(SPEC, 3, 2, "both_steps")
    first_step = deck.split("*STEP")[1]
    forces = [float(ln.split(",")[2]) for ln in first_step.splitlines() if ln and ln[0].isdigit() and ln.count(",") == 2 and ln.split(",")[1].strip() == "1"]
    assert sum(f for f in forces if f > 0) == pytest.approx(PL.P_REF * SPEC["b"])
    assert sum(f for f in forces if f < 0) == pytest.approx(-PL.P_REF * SPEC["b"])


def test_ccx_recipes_differ_only_by_the_load_of_the_buckle_step():
    both = PL.ccx_plate_deck(SPEC, 3, 2, "both_steps")
    static = PL.ccx_plate_deck(SPEC, 3, 2, "static_only")
    assert both.count("*CLOAD") == 2
    assert static.count("*CLOAD") == 1
    assert both.split("*BUCKLE")[0] == static.split("*BUCKLE")[0]


def test_spec_from_modes_reads_the_te95_lobe(tmp_path):
    lobe = {"span_extent_m": 0.9, "chord_extent_m": 0.5, "elements_per_half_wave_span": 9.4, "elements_per_half_wave_chord": 4.6}
    doc = {"modes": {"modes": [
        {"family": "tip_skin", "lambda": 1.3, "z_of_largest_node": 113.1},
        {"family": "te_95", "lambda": 1.53, "z_of_largest_node": 95.3, "lobe": lobe, "lobe_layups": {"stack": {"median_total_mm": 4.0}, "d11_median_Nm": 120.0, "d22_median_Nm": 30.0, "closed_form_area_share": 0.2}},
    ]}}
    p = tmp_path / "m.json"
    p.write_text(json.dumps(doc))
    spec = PL.spec_from_modes(p)
    assert spec["mode_lambda"] == pytest.approx(1.53)
    assert spec["h"] == pytest.approx(0.004)
    assert spec["a"] == pytest.approx(0.7)
    assert (spec["n_long"], spec["n_short"]) == (9, 5)
    assert spec["closed_form_Kirchhoff_N_per_m"] == pytest.approx(C.plate_iso_ncr(spec["a"], spec["b"], spec["h"], spec["E"], spec["nu"])[0])


def test_spec_from_modes_refuses_a_file_without_a_te95_mode(tmp_path):
    p = tmp_path / "m.json"
    p.write_text(json.dumps({"modes": {"modes": [{"family": "tip_skin"}]}}))
    with pytest.raises(RuntimeError):
        PL.spec_from_modes(p)


def test_spec_from_modes_uses_d22_when_the_chord_extent_is_the_long_one(tmp_path):
    lobe = {"span_extent_m": 0.3, "chord_extent_m": 0.36, "elements_per_half_wave_span": 3.0, "elements_per_half_wave_chord": 4.0}
    doc = {"modes": {"modes": [{"family": "te_95", "lambda": 1.5, "z_of_largest_node": 95.3, "lobe": lobe, "lobe_layups": {"stack": {"median_total_mm": 3.0}, "d11_median_Nm": 120.0, "d22_median_Nm": 30.0}}]}}
    p = tmp_path / "m.json"
    p.write_text(json.dumps(doc))
    spec = PL.spec_from_modes(p)
    assert spec["loaded_along"] == "chord"
    assert spec["D"] == pytest.approx(30.0)


def _cload_lines(deck: str):
    first_step = deck.split("*STEP")[1]
    rows = [ln.split(",") for ln in first_step.splitlines() if ln and ln[0].isdigit() and ln.count(",") == 2]
    return [(int(r[0]), int(r[1]), float(r[2])) for r in rows]


def _node_coords(deck: str) -> dict:
    lines = deck.splitlines()
    out = {}
    for ln in lines[lines.index("*NODE") + 1 :]:
        if not ln or not ln[0].isdigit() or ln.count(",") != 3:
            break
        i, x, y, _z = ln.split(",")
        out[int(i)] = (float(x), float(y))
    return out


def test_shear_case_edge_forces_are_self_equilibrated_and_carry_the_flows():
    deck = PL.ccx_plate_deck(SPEC, 3, 2, "both_steps", load="shear", ratio=0.8)
    f, xy = _cload_lines(deck), _node_coords(deck)
    a, b, tol = SPEC["a"], SPEC["b"], 1e-9
    assert sum(v for _n, d, v in f if d == 1) == pytest.approx(0.0, abs=1e-9)
    assert sum(v for _n, d, v in f if d == 2) == pytest.approx(0.0, abs=1e-9)
    # the shear flow P_REF: x = a edge +P_REF * b in y (x = 0 edge the opposite), y = b edge +P_REF * a in x (y = 0 edge the opposite); the tension corner terms cancel along each row
    assert sum(v for n, d, v in f if d == 2 and abs(xy[n][0] - a) < tol) == pytest.approx(PL.P_REF * b)
    assert sum(v for n, d, v in f if d == 2 and abs(xy[n][0]) < tol) == pytest.approx(-PL.P_REF * b)
    assert sum(v for n, d, v in f if d == 1 and abs(xy[n][1] - b) < tol) == pytest.approx(PL.P_REF * a)
    assert sum(v for n, d, v in f if d == 1 and abs(xy[n][1]) < tol) == pytest.approx(-PL.P_REF * a)
    # the tension: ratio * P_REF * b pulls the x = a edge outward (its dof-1 sum less the y-edge shear terms of its two corners)
    col_a = sum(v for n, d, v in f if d == 1 and abs(xy[n][0] - a) < tol)  # the two corner shear terms of this column (+ at y = b, - at y = 0) cancel
    assert col_a == pytest.approx(0.8 * PL.P_REF * b)


def test_shear_case_moment_about_the_plate_centre_vanishes():
    deck = PL.ccx_plate_deck(SPEC, 3, 2, "both_steps", load="shear", ratio=0.8)
    xy = _node_coords(deck)
    m = 0.0
    for n, d, v in _cload_lines(deck):
        x, y = xy[n][0] - SPEC["a"] / 2, xy[n][1] - SPEC["b"] / 2
        m += x * v if d == 2 else -y * v
    assert m == pytest.approx(0.0, abs=1e-6)


def test_compression_deck_is_unchanged_by_the_load_argument_default():
    assert PL.ccx_plate_deck(SPEC, 3, 2, "both_steps") == PL.ccx_plate_deck(SPEC, 3, 2, "both_steps", load="compression")


def test_closed_form_shear_square_plate_is_the_known_coefficient():
    spec = {"a": 1.0, "b": 1.0, "h": 0.01, "E": 210e9, "nu": 0.3}
    ncr = PL.shear_closed_form(spec, ratio=0.0, terms=16)
    d = 210e9 * 0.01**3 / (12 * (1 - 0.09))
    assert ncr * 1.0**2 / (math.pi**2 * d) == pytest.approx(9.325, rel=2e-3)  # T40: k_s = 9.325 of the square SS plate
