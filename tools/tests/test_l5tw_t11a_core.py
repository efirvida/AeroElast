"""L5 two-way T11a: pure helpers of ``tools/l5tw_t11a_core.py`` (comparison rule, scaling law, proxy deck chain) and the pure parts of the drivers."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t11a_core as C  # noqa: E402
import l5tw_t11a_ours as O  # noqa: E402
import l5tw_t11a_setup as S  # noqa: E402
import l5tw_t8_core as C8  # noqa: E402


def rd(flap, edge, t06, t08, t095, axial=0.0):
    return {"tip_flap": flap, "tip_edge": edge, "tip_axial": axial, "twist": {0.6: t06, 0.8: t08, 0.95: t095}}


def test_reading_from_summ_and_json_agree():
    summ = {"tip_flap_y_m": 1.5, "tip_edge_x_m": -0.25, "tip_axial_z_m": 0.1, "twist_deg": {"0.6": 0.1, "0.8": 0.2, "0.95": 0.3}}
    a = C.reading_from_summ(summ)
    b = C.reading_from_json({"tip_flap": 1.5, "tip_edge": -0.25, "tip_axial": 0.1, "twist": {"0.6": 0.1, "0.8": 0.2, "0.95": 0.3}})
    assert a == b and a["twist"][0.95] == 0.3


def test_increment_and_floor_by_quantity():
    lin_o, lin_c = rd(10.0, 1.0, 0.1, 0.2, 0.3), rd(11.0, 1.1, 0.1, 0.25, 0.2)
    assert C.linear_floor(lin_o, lin_c) == pytest.approx({"tip_flap": 1.0, "tip_edge": 0.1, "tw0.6": 0.0, "tw0.8": 0.05, "tw0.95": 0.1})
    inc = C.increment(rd(9.0, 0.9, 0.1, 0.3, 0.5), lin_o)
    assert inc == pytest.approx({"tip_flap": -1.0, "tip_edge": -0.1, "tw0.6": 0.0, "tw0.8": 0.1, "tw0.95": 0.2})


def test_judge_uses_the_larger_of_floor_and_five_percent():
    # gap 0.04 against an increment of 1.0: 5 % band = 0.05 -> ok even with a zero floor
    assert C.judge(0.96, 1.0, 0.0)["ok"]
    # gap 0.06 > 0.05 band and > floor 0.01 -> not ok; a floor of 0.06 admits it
    assert not C.judge(0.94, 1.0, 0.01)["ok"]
    assert C.judge(0.94, 1.0, 0.0600001)["ok"]
    j = C.judge(2.0, 1.0, 0.1)
    assert j["gap"] == pytest.approx(1.0) and j["allowed"] == pytest.approx(0.1) and j["gap_over_allowed"] == pytest.approx(10.0) and j["gap_rel_ccx"] == pytest.approx(1.0)
    assert C.judge(0.0, 0.0, 0.0)["gap_over_allowed"] is None  # nothing allowed, nothing found: no ratio


def test_compare_increments_only_common_loads_and_verdict():
    lin = rd(10.0, 1.0, 0.1, 0.2, 0.3)
    ours = {0.1: rd(9.9, 1.0, 0.1, 0.2, 0.31), 1.0: rd(9.0, 0.9, 0.1, 0.2, 0.6), 0.5: rd(9.5, 1.0, 0.1, 0.2, 0.4)}
    ccx = {0.1: rd(9.9, 1.0, 0.1, 0.2, 0.31), 1.0: rd(9.0, 0.9, 0.1, 0.2, 0.3)}
    t = C.compare_increments(lin, ours, lin, ccx)
    assert sorted(t) == [0.1, 1.0]  # 0.5 only in ours
    v = C.verdict(t)
    assert v["per_lam"][0.1] == {"ok": 5, "n": 5} and v["per_lam"][1.0] == {"ok": 4, "n": 5} and not v["all_ok"]
    assert not t[1.0]["tw0.95"]["ok"] and t[1.0]["tip_flap"]["ok"]
    assert C.verdict({}) == {"per_lam": {}, "all_ok": False}


def test_half_fu_and_rel_l2():
    f = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]])
    u = np.array([[3.0, 1.0, 1.0], [5.0, 4.0, 1.0]])
    assert C.half_fu(f, u) == pytest.approx(0.5 * (3.0 + 8.0))
    b = np.array([[3.0, 4.0, 0.0], [np.nan, 0.0, 0.0], [0.0, 0.0, 0.0]])
    a = np.array([[3.0, 4.0, 1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 0.0]])
    assert C.rel_l2(a, b) == pytest.approx(1.0 / 5.0)  # the NaN row is dropped
    assert C.rel_l2(a, b, mask=[True, False, False]) == pytest.approx(1.0 / 5.0)
    assert np.isnan(C.rel_l2(a, b, mask=[False, False, True]))  # the only row kept has |b| = 0
    assert np.isnan(C.rel_l2(a, np.zeros_like(a)))


def test_march_state_reports_the_stop():
    march = {"converged": False, "lam": 0.049, "u": np.zeros(2), "halvings": 8, "attempts": 30, "states": [{"lam": 0.01}, {"lam": 0.02}]}
    st = C.march_state(march, [0.01, 0.02, 0.05])
    assert st == {"reached": [0.01, 0.02], "lam_stop": 0.049, "complete": False, "halvings": 8, "attempts": 30}
    done = C.march_state({"converged": True, "lam": 1.0, "u": 0, "halvings": 1, "attempts": 4, "states": [{"lam": 0.5}, {"lam": 1.0}]}, [0.5, 1.0])
    assert done["complete"] and done["reached"] == [0.5, 1.0]


def test_scaling_law_modulus_scale_equals_load_scale():
    """Duffing spring ``s (u + a u^3) = lam`` (the structure is ``s f_int(u)``): the modulus-``s`` solution at ``lam`` is the modulus-1 solution at ``lam / s``."""
    a, s = 0.3, 0.9607

    def solve(lam, mod, u=0.5):
        res = lambda x: mod * (x + a * x**3) - lam  # noqa: E731
        for _ in range(60):
            u -= res(u) / (mod * (1.0 + 3.0 * a * u**2))
        return u

    out = C8.newton(np.array([0.5]), lambda u: np.array([s * (u[0] + a * u[0] ** 3) - 0.7]), lambda u, rhs, free: rhs / (s * (1 + 3 * a * u[0] ** 2)), np.array([0]), 0.7, rtol=1e-12)
    assert out["converged"]
    assert solve(0.7, s) == pytest.approx(solve(0.7 / s, 1.0), rel=1e-12)
    assert solve(0.7, s) == pytest.approx(out["u"][0], rel=1e-10)
    # reading per unit load of the scaled proxy from the modulus-1 reading at lam / s
    lam = 0.7
    per_scaled = solve(lam, s) / lam
    per_from_base = C.scale_reading({"tip_flap": solve(lam / s, 1.0) / (lam / s), "tip_edge": 0.0, "twist": {0.6: 0.0}}, 1.0 / s)["tip_flap"]
    assert per_scaled == pytest.approx(per_from_base, rel=1e-12)


def test_scale_reading_scales_every_entry_including_twist():
    out = C.scale_reading(rd(2.0, -1.0, 0.1, 0.2, 0.3, axial=4.0), 0.5)
    assert out == rd(1.0, -0.5, 0.05, 0.1, 0.15, axial=2.0)


DECK = ("*NODE\n1, 0, 0, 0\n*MATERIAL, NAME=A\n*ELASTIC, TYPE=ENGINEERING CONSTANTS\n1, 2, 3, 4, 5, 6, 7, 8\n9\n*DENSITY\n1\n"
        "*SHELL SECTION, ELSET=ESEC0, COMPOSITE\n4.0E-02, , MAT_A, ORI\n1.0E-03, , MAT_B, ORI\n**\n"
        "*SHELL SECTION, ELSET=ESEC1, COMPOSITE\n2.0E-02, , MAT_A, ORI\n")


def test_proxy_deck_prefix_applies_the_t10_chain_and_the_young_scale():
    out = C.proxy_deck_prefix(DECK, 6.0e10, e0=3.0e10, nu=0.3, rho=1900.0, thickness=0.05)
    assert "COMPOSITE" not in out and "ENGINEERING" not in out
    assert out.count("*SHELL SECTION, ELSET=ESEC0, MATERIAL=ISO\n5.000000E-02\n") == 1 and "ELSET=ESEC1, MATERIAL=ISO\n5.000000E-02\n" in out
    assert "*MATERIAL, NAME=ISO\n*ELASTIC\n6.000000E+10, 0.300000\n*DENSITY\n1.900000E+03\n" in out
    assert "3.000000E+10" not in out and out.endswith("**\n")  # the marker line of the T10 deck follows
    assert out.index("NAME=ISO") < out.index("NAME=A")


def test_deck_with_steps_layout_is_the_t10_one():
    assert C.deck_with_steps("PRE**\n", "S\n") == "PRE**\n**\n** ===== T10 steps =====\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\nS\n"


def test_decks_equivalent_accepts_load_digits_only():
    a = "*X\n1, 1, 2.127256117670e+00\n2, 3, 5.0\n"
    assert C.decks_equivalent(a, a) == {"identical": True, "equivalent": True, "n_diff_lines": 0, "max_rel_diff": 0.0}
    b = "*X\n1, 1, 2.127256117669e+00\n2, 3, 5.0\n"
    r = C.decks_equivalent(a, b)
    assert not r["identical"] and r["equivalent"] and r["n_diff_lines"] == 1 and r["max_rel_diff"] < 1e-12
    assert not C.decks_equivalent(a, "*Y\n1, 1, 2.127256117670e+00\n2, 3, 5.0\n")["equivalent"]  # a non-load line differs
    assert not C.decks_equivalent(a, "*X\n1, 2, 2.127256117670e+00\n2, 3, 5.0\n")["equivalent"]  # another dof
    assert not C.decks_equivalent(a, "*X\n1, 1, 2.2\n2, 3, 5.0\n")["equivalent"]  # a real load change
    assert not C.decks_equivalent(a, a + "extra\n")["equivalent"]


def test_cload_from_deck_reads_the_first_card_only():
    deck = "*NODE\n1, 0, 0, 0\n*STEP\n*CLOAD, OP=NEW\n2, 1, 1.5\n2, 2, -2.0\n3, 3, 4.0e+00\n*NODE FILE\nU\n*END STEP\n*STEP\n*CLOAD, OP=NEW\n1, 1, 9.0\n*END STEP\n"
    f = C.cload_from_deck(deck, 3)
    assert f.shape == (3, 3) and f[1].tolist() == [1.5, -2.0, 0.0] and f[2].tolist() == [0.0, 0.0, 4.0] and not f[0].any()
    with pytest.raises(ValueError):
        C.cload_from_deck("*NODE\n", 3)


def test_targets_with_equivalent_merges_and_sorts():
    t = O.targets_with_equivalent([0.1, 1.0], 0.5)
    assert t == sorted(t) and 0.2 in t and 2.0 in t and 0.1 in t and 1.0 in t and len(t) == 4
    assert O.targets_with_equivalent([0.5], 1.0) == [0.5]


def test_uniform_properties_iso_shares_one_dict_over_every_set():
    props = {"SEC0": object(), "SEC1": object()}
    u = S.uniform_properties(props, "iso", 6.0e10)
    assert list(u) == ["SEC0", "SEC1"] and u["SEC0"] is u["SEC1"]
    assert u["SEC0"] == {"type": "isotropic", "e": 6.0e10, "nu": 0.3, "rho": 1900.0, "thickness": 0.05, "shear_correction": 5.0 / 6.0, "drilling_scale": 1.0}
    with pytest.raises(ValueError):
        S.uniform_properties(props, "nope", 1.0)


def test_read_ccx_parked_lin_missing_partial_wrong_mesh_and_ok(tmp_path):
    p = tmp_path / "ccx.json"
    assert C.read_ccx_parked_lin(p) is None  # not written yet
    p.write_text('{"ccx": {"uni_parked_')  # half written
    assert C.read_ccx_parked_lin(p) is None
    p.write_text(json.dumps({"mesh": "m20", "ccx": {}}))
    assert C.read_ccx_parked_lin(p) is None  # the linear case is not collected yet
    doc = {"mesh": "m20", "ccx": {"uni_parked_lin_a": {"1": {"tip_flap": 1.5, "tip_edge": 0.5, "tip_axial": 0.1, "twist": {"0.6": 0.1, "0.8": 0.2, "0.95": 0.3}}}}}
    p.write_text(json.dumps(doc))
    rd = C.read_ccx_parked_lin(p, "m20")
    assert rd["tip_flap"] == 1.5 and rd["twist"][0.95] == 0.3
    with pytest.raises(ValueError):
        C.read_ccx_parked_lin(p, "m8")
