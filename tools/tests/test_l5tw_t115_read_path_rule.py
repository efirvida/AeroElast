"""L5 two-way T115 (independent verification, follow-up 1): the PATH RULE of ``tools/l5tw_t115_read.py`` and the G-sc-A rule "sum of the absolute station terms, not the signed change".

The path rule (which gates a number needs, README section 3 and 5) is the pure function ``row_gates`` and the mesh gates are the pure function ``mesh_gates``; both are fed synthetic rows here, so no test of
this file needs an untracked field.  Two tests reproduce the committed ``result.json`` (the first from its own rows, tracked; the second end to end from the stored fields, skipped when ``fields/`` is absent).
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t112 as T112  # noqa: E402
import l5tw_t115_read as R  # noqa: E402

T115 = REPO / "logs/l5_twoway/t115"
RUNS = ("N20_run", "N20_t14", "N30_t14")
RADII = ("0.5", "0.6", "0.8", "0.95")


# ---------------------------------------------------------------------------------------------------------------- (a) G-sc-A: the sum of absolute station terms, not the signed change
ST = [0.25, 0.40, 0.60]


def straight_case():
    z = np.linspace(0.5, 116.5, 233)
    X = np.column_stack([np.full_like(z, -0.3), np.zeros_like(z), z])
    F = np.column_stack([np.full_like(z, 30.0), np.full_like(z, 100.0), np.zeros_like(z)])
    axis = T112.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.zeros(2))
    ref_r = np.linspace(T112.HUB, 120.97, 53)
    prisms = {e: {"c_sc": -0.1, "h_sc": 0.0, "GJ": 1.0e8, "rings": 200} for e in ST}
    return X, F, axis, ref_r, np.zeros_like(ref_r), prisms


def shifted(p, eta, shift):
    q = {e: dict(v) for e, v in p.items()}
    q[eta]["c_sc"] += shift
    return q


def test_the_gate_is_on_the_sum_of_the_absolute_station_terms_and_not_on_the_signed_change():
    """Two stations with opposite c_sc shifts, each sized so that its own term is 0.01 deg: the signed change cancels (< 0.012) but the sum of the absolute terms is 0.02 deg > 0.012: the gate FAILS."""
    X, F, axis, ref_r, theta, p = straight_case()
    unit = {e: R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, shifted(p, e, 1.0e-3), axis, ST)["per_station"][str(e)]["c_sc"] for e in (0.25, 0.40)}
    fine = shifted(shifted(p, 0.25, +1.0e-3 * 0.01 / unit[0.25]), 0.40, -1.0e-3 * 0.01 / unit[0.40])
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, fine, axis, ST)
    assert out["per_station"]["0.25"]["c_sc"] == pytest.approx(0.01, rel=1e-9) and out["per_station"]["0.4"]["c_sc"] == pytest.approx(0.01, rel=1e-9)
    assert out["total_deg"] == pytest.approx(0.02, rel=1e-9) and out["total_deg"] > 0.012
    assert abs(out["delta_A_deg"]) < 0.012  # the signed change would have passed
    assert not out["pass"]


def test_the_gate_passes_when_the_sum_of_the_absolute_terms_is_within_the_tolerance():
    X, F, axis, ref_r, theta, p = straight_case()
    unit = {e: R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, shifted(p, e, 1.0e-3), axis, ST)["per_station"][str(e)]["c_sc"] for e in (0.25, 0.40)}
    fine = shifted(shifted(p, 0.25, +1.0e-3 * 0.005 / unit[0.25]), 0.40, -1.0e-3 * 0.005 / unit[0.40])
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, fine, axis, ST)
    assert out["total_deg"] == pytest.approx(0.01, rel=1e-9) and out["pass"]


# ---------------------------------------------------------------------------------------------------------------- (b) the path rule on synthetic rows
def rows(a_k=None, sc_a_pass=None):
    """``A`` of ``cmd_read``: ``{<run>_<op>: {<radius>: {A_K, G-sc-A: {pass}}}}`` for the three production runs and the two pair runs, both operators.  ``a_k``: (run, op, radius) -> A_K; ``sc_a_pass``: (run, op, radius) -> bool."""
    a_k, sc_a_pass = a_k or {}, sc_a_pass or {}
    A = {}
    for v in (*RUNS, "N30s", "N40s"):
        for op in R.OPS:
            A[f"{v}_{op}"] = {r: {"A_K": a_k.get((v, op, r), 1.0), "G-sc-A": {"pass": sc_a_pass.get((v, op, r), True)}} for r in RADII}
    return A


def gates(store=None, conserve=True, proof=True):
    store = store or {}
    g = {"G-ctl": {"pass": True}, "G-T": {"pass": True}, "G-box-F": {"pass": True}, "G-cfg": {"pass": True}, "G-proof": {"pass": proof}, "G-conserve": {"pass": conserve},
         "G-store-BE": {f"{v}_{op}": {"pass": store.get((v, op), True)} for v in (*RUNS, "N30s", "N40s") for op in R.OPS}}
    return g


def run_rows(A, g):
    g = {**g, **R.mesh_gates(A)}
    out = {}
    for v in RUNS:
        for op in R.OPS:
            for r in RADII:
                gg = R.row_gates(v, op, float(r), A, g)
                out[(v, op, r)] = (R.status_label(gg), [k for k, ok in gg.items() if not ok], gg)
    return out


def test_with_every_gate_passing_every_row_is_a_result_and_the_gate_names_follow_the_path_order():
    out = run_rows(rows(), gates())
    assert all(s == "RESULT" for s, _, _ in out.values())
    assert list(out[("N30_t14", "K", "0.6")][2]) == ["G-ctl", "G-T", "G-box-F", "G-cfg", "G-store-BE", "G-sc-A", "G-mesh"]
    assert list(out[("N30_t14", "K", "0.95")][2]) == ["G-ctl", "G-T", "G-box-F", "G-cfg", "G-store-BE", "G-sc-A", "G-mesh-fine", "G-proof"]
    assert list(out[("N20_t14", "K", "0.95")][2])[-2:] == ["G-mesh", "G-proof"]  # N20 at 0.95 R keeps T113's pair
    assert list(out[("N20_t14", "K", "0.5")][2])[-1] == "G-mesh"  # no G-proof below 0.9 R


def test_a_mesh_number_needs_g_sc_a_of_both_meshes_at_the_radius_and_for_the_same_operator():
    """G-sc-A of N20 `t14` fails at 0.8 R, K: the N30 `t14` number at 0.8 R (its own G-sc-A passes) is WITHHELD at G-mesh, and so is the N20 `run` number; the K_eff rows and the other radii are not affected."""
    out = run_rows(rows(sc_a_pass={("N20_t14", "K", "0.8"): False}), gates())
    assert out[("N30_t14", "K", "0.8")][:2] == ("WITHHELD (G-mesh)", ["G-mesh"])
    assert out[("N20_run", "K", "0.8")][1] == ["G-mesh"]
    assert out[("N20_t14", "K", "0.8")][1] == ["G-sc-A", "G-mesh"]
    assert out[("N30_t14", "Keff", "0.8")][0] == "RESULT" and out[("N30_t14", "K", "0.6")][0] == "RESULT"
    # and the same for G-sc-A of N30 `t14`: it withholds N20 `t14`
    out = run_rows(rows(sc_a_pass={("N30_t14", "Keff", "0.5"): False}), gates())
    assert out[("N20_t14", "Keff", "0.5")][:2] == ("WITHHELD (G-mesh)", ["G-mesh"]) and out[("N20_t14", "K", "0.5")][0] == "RESULT"


def test_a_mesh_number_needs_g_store_be_of_both_runs_of_the_pair():
    out = run_rows(rows(), gates(store={("N30_t14", "K"): False}))
    for r in RADII[:3]:
        assert out[("N20_t14", "K", r)][:2] == ("WITHHELD (G-mesh)", ["G-mesh"]), r  # its own store gate passes; the partner's fails
        assert out[("N30_t14", "K", r)][1] == ["G-store-BE", "G-mesh"], r
        assert out[("N20_t14", "Keff", r)][0] == "RESULT", r
    out = run_rows(rows(), gates(store={("N20_t14", "Keff"): False}))
    assert out[("N30_t14", "Keff", "0.6")][:2] == ("WITHHELD (G-mesh)", ["G-mesh"])


def test_n20_run_is_judged_on_the_t14_pair_and_its_own_store_gate():
    out = run_rows(rows(), gates(store={("N20_run", "K"): False}))
    assert out[("N20_run", "K", "0.6")][1] == ["G-store-BE"] and out[("N20_t14", "K", "0.6")][0] == "RESULT" and out[("N30_t14", "K", "0.6")][0] == "RESULT"


def test_the_g_mesh_pair_is_n20_t14_and_n30_t14_and_the_fine_pair_is_n30s_n40s():
    """dA equals |A_K(N20 t14) - A_K(N30 t14)| to 1e-12 whatever N20 `run` and the pair runs read; the fine gate is |A_K(N30s) - A_K(N40s)|."""
    a_k = {("N20_t14", "K", "0.6"): 0.2010, ("N30_t14", "K", "0.6"): 0.2048, ("N20_run", "K", "0.6"): 0.1974, ("N30s", "K", "0.6"): 0.2076, ("N40s", "K", "0.6"): 0.2011,
           ("N20_t14", "Keff", "0.95"): 1.7332, ("N30_t14", "Keff", "0.95"): 1.6593, ("N20_run", "Keff", "0.95"): 1.7199, ("N30s", "Keff", "0.95"): 1.6963, ("N40s", "Keff", "0.95"): 1.6190}
    mg = R.mesh_gates(rows(a_k=a_k))
    assert mg["G-mesh"]["K"]["0.6"]["dA"] == pytest.approx(abs(0.2010 - 0.2048), abs=1e-12) and mg["G-mesh"]["K"]["0.6"]["pass"]
    assert mg["G-mesh"]["Keff"]["0.95"]["dA"] == pytest.approx(abs(1.7332 - 1.6593), abs=1e-12) and not mg["G-mesh"]["Keff"]["0.95"]["pass"]
    assert mg["G-mesh-fine"]["K"]["0.6"]["dA"] == pytest.approx(abs(0.2076 - 0.2011), abs=1e-12)
    assert mg["G-mesh-fine"]["Keff"]["0.95"]["dA"] == pytest.approx(abs(1.6963 - 1.6190), abs=1e-12) and not mg["G-mesh-fine"]["Keff"]["0.95"]["pass"]
    assert set(mg) == {"G-mesh", "G-mesh-fine"} and set(mg["G-mesh"]) == {"K", "Keff"} and set(mg["G-mesh"]["K"]) == set(RADII)


def test_a_missing_or_nan_row_makes_the_mesh_gate_fail_not_pass():
    A = rows()
    A["N30_t14_K"]["0.6"]["A_K"] = float("nan")
    del A["N40s_Keff"]
    mg = R.mesh_gates(A)
    assert mg["G-mesh"]["K"]["0.6"] == {"pass": False, "reason": "pair missing"} and mg["G-mesh-fine"]["Keff"]["0.6"] == {"pass": False, "reason": "pair missing"}


def test_the_fine_pair_number_at_0p95_r_needs_the_conservation_of_the_mapped_load():
    """N30 `t14` at 0.95 R is judged on G-mesh-fine and G-conserve; with G-conserve failing it is WITHHELD at G-mesh-fine, and the N20 number (G-mesh) and the other radii do not depend on it."""
    out = run_rows(rows(), gates(conserve=False))
    assert out[("N30_t14", "K", "0.95")][:2] == ("WITHHELD (G-mesh-fine)", ["G-mesh-fine"])
    assert out[("N30_t14", "Keff", "0.95")][1] == ["G-mesh-fine"]
    assert out[("N20_t14", "K", "0.95")][0] == "RESULT" and out[("N30_t14", "K", "0.8")][0] == "RESULT"


def test_the_fine_pair_number_needs_g_store_be_of_both_pair_runs_and_not_the_t113_pair():
    out = run_rows(rows(), gates(store={("N40s", "K"): False}))
    assert out[("N30_t14", "K", "0.95")][:2] == ("WITHHELD (G-mesh-fine)", ["G-mesh-fine"]) and out[("N30_t14", "Keff", "0.95")][0] == "RESULT"
    out = run_rows(rows(), gates(store={("N30s", "Keff"): False}))
    assert out[("N30_t14", "Keff", "0.95")][1] == ["G-mesh-fine"]
    # the N20 / N30 pair does not gate the N30 number at 0.95 R: with G-mesh failing (dA 0.0546) and the fine pair passing it is a RESULT
    a_k = {("N20_t14", "K", "0.95"): 1.0454, ("N30_t14", "K", "0.95"): 0.9908}
    out = run_rows(rows(a_k=a_k), gates())
    assert out[("N30_t14", "K", "0.95")][0] == "RESULT" and out[("N20_t14", "K", "0.95")][:2] == ("WITHHELD (G-mesh)", ["G-mesh"])


def test_the_fine_pair_number_fails_when_the_fine_pair_difference_exceeds_the_tolerance():
    a_k = {("N30s", "K", "0.95"): 1.0203, ("N40s", "K", "0.95"): 0.9214}
    out = run_rows(rows(a_k=a_k), gates())
    assert out[("N30_t14", "K", "0.95")][:2] == ("WITHHELD (G-mesh-fine)", ["G-mesh-fine"]) and out[("N30_t14", "Keff", "0.95")][0] == "RESULT"


def test_g_proof_is_required_only_from_0p9_r_and_the_global_gates_come_first():
    out = run_rows(rows(), gates(proof=False))
    assert out[("N30_t14", "K", "0.8")][0] == "RESULT" and out[("N30_t14", "K", "0.95")][:2] == ("WITHHELD (G-proof)", ["G-proof"])


# ---------------------------------------------------------------------------------------------------------------- the committed result.json is reproduced by the pure functions (all 48 statuses)
COMMITTED = T115 / "result.json"


@pytest.mark.skipif(not COMMITTED.exists(), reason="committed T115 result.json not present")
def test_the_committed_result_is_reproduced_from_its_own_rows_by_the_pure_path_rule():
    res = json.loads(COMMITTED.read_text())
    mg = R.mesh_gates(res["A"])
    for gname in ("G-mesh", "G-mesh-fine"):
        assert mg[gname] == res["gates"][gname], gname  # dA bit for bit, pass flags, tolerances
    g = {**res["gates"], **mg}
    n = 0
    for key, rows_ in res["A"].items():
        v, op = key.rsplit("_", 1)
        if v in R.PAIR:
            continue
        for r, row in rows_.items():
            gg = R.row_gates(v, op, float(r), res["A"], g)
            assert gg == row["gates"] and R.status_label(gg) == row["status"] and [k for k, ok in gg.items() if not ok] == row["failed_gates"], (key, r)
            n += 1
    assert n == 24
    assert sum(1 for rows_ in res["A"].values() for row in rows_.values() if "status" in row) == 40  # 24 production rows + 16 pair rows labelled INFORMATION


FIELDS = T115 / "fields"
DECK = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"


@pytest.mark.skipif(not (COMMITTED.exists() and FIELDS.exists() and (REPO / "logs/l5_twoway/t113/fields").exists() and DECK.exists()), reason="stored T115 / T113 products (fields/ is untracked) or the deck are not present")
def test_cmd_read_on_the_stored_products_reproduces_the_committed_result_bit_for_bit(tmp_path):
    """The refactor of the path rule changes nothing: ``cmd_read`` on the stored T115 products gives the committed gates, statuses, failed gates, G-mesh / G-mesh-fine dA and G-sc-A totals exactly (about 2.5 min)."""
    for name in ("prism", "mesh", "fields", *(p.name for p in T115.glob("shell_N*.json"))):
        (tmp_path / name).symlink_to(T115 / name)
    os.environ.setdefault("IEA15_DECK_DIR", str(DECK))
    mp = pytest.MonkeyPatch()
    mp.setattr(R, "T115", tmp_path)  # merged_prisms reads this unit's own prism directory
    try:
        assert R.cmd_read(SimpleNamespace(out=tmp_path, result="result.json")) == 0
    finally:
        mp.undo()
    new, old = json.loads((tmp_path / "result.json").read_text()), json.loads(COMMITTED.read_text())
    assert new["gates"] == old["gates"]
    n = 0
    for key, rows_ in old["A"].items():
        for r, row in rows_.items():
            assert new["A"][key][r]["status"] == row["status"] and new["A"][key][r].get("failed_gates") == row.get("failed_gates") and new["A"][key][r].get("gates") == row.get("gates"), (key, r)
            assert new["A"][key][r]["A_K"] == row["A_K"] and new["A"][key][r]["A_K_tau"] == row["A_K_tau"], (key, r)
            if "G-sc-A" in row:
                assert new["A"][key][r]["G-sc-A"] == row["G-sc-A"], (key, r)
            n += 1
    assert n == 40  # 6 production keys + the 4 pair keys, 4 radii each: every row of ``A``
