"""L5 two-way T11a: the pure parts of ``tools/l5tw_t11a_report.py`` (key matching, modulus-scaled readings, field files, table rows) on synthetic inputs."""

import io
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t11a_core as C  # noqa: E402
import l5tw_t11a_report as R  # noqa: E402


def rd(flap, edge=0.0, t=(0.0, 0.0, 0.0)):
    return {"tip_flap": flap, "tip_edge": edge, "tip_axial": 0.0, "twist": {0.6: t[0], 0.8: t[1], 0.95: t[2]}}


def test_nearest_matches_float_keys_within_tolerance():
    d = {0.1: "a", 1.0409: "b"}
    assert R.nearest(d, 0.1 + 1e-12) == "a" and R.nearest(d, 1.0409) == "b" and R.nearest(d, 0.2) is None


def test_calibrated_reads_the_a_march_at_lam_over_s_and_scales_by_one_over_s():
    s = 0.5
    nl_a = {0.2: rd(10.0, t=(1.0, 2.0, 3.0)), 2.0: rd(8.0)}
    lin_b, nl_b = R.calibrated(nl_a, rd(12.0), s, [0.1, 1.0, 0.7])
    assert lin_b["tip_flap"] == pytest.approx(24.0)
    assert sorted(nl_b) == [0.1, 1.0] and nl_b[0.1]["tip_flap"] == pytest.approx(20.0) and nl_b[0.1]["twist"][0.95] == pytest.approx(6.0)
    assert nl_b[1.0]["tip_flap"] == pytest.approx(16.0)  # 0.7 / 0.5 = 1.4 is not in the march: skipped


def test_ours_nl_and_ccx_nl_of_key_by_float_load():
    ent = {"nl": {"0.1": {"lam": 0.1, "reading": json.loads(json.dumps(rd(1.0)))}, "1": {"lam": 1.0, "reading": rd(2.0)}}}  # a json round trip makes the twist keys strings
    assert sorted(R.ours_nl(ent)) == [0.1, 1.0] and R.ours_nl({}) == {} and R.ours_nl(ent)[0.1]["twist"][0.95] == 0.0
    out = R.ccx_nl_of({"0.1": {"tip_flap": 1.0, "tip_edge": 0.0, "tip_axial": 0.0, "twist": {"0.6": 0.1, "0.8": 0.2, "0.95": 0.3}}})
    assert list(out) == [0.1] and out[0.1]["twist"][0.95] == 0.3


def test_field_files_t10_and_ours_layouts():
    a, b = np.ones((2, 3)), 2 * np.ones((2, 3))
    buf = io.BytesIO()
    np.savez(buf, labels=np.array([0.1, 1.0]), u0=a, u1=b)
    buf.seek(0)
    f = R.t10_fields(np.load(buf))
    assert sorted(f) == [0.1, 1.0] and f[1.0][0, 0] == 2.0
    buf2 = io.BytesIO()
    np.savez(buf2, fa3=a, **{"parked_u_0.5": a, "parked_u_1": b, "rot_u_1": b})
    buf2.seek(0)
    o = R.ours_fields(np.load(buf2), "parked")
    assert sorted(o) == [0.5, 1.0]


def test_field_rows_work_and_distance_scale_with_s():
    f3 = np.array([[0.0, 2.0, 0.0]])
    u_c = {1.0: np.array([[0.0, 1.0, 0.0]])}
    u_a = {1.0: np.array([[0.0, 1.0, 0.0]]), 2.0: np.array([[0.0, 1.0, 0.0]])}
    same = R.field_rows(u_a, u_c, f3, [1.0])
    assert "| 1 | 1 | 1 | +0.000% | 0.0000% |" in same
    # B: ours read at lam / s = 2 (u identical here), W per unit = 1/2 f.u / lam with the ccx lam
    b = R.field_rows(u_a, u_c, f3, [1.0], s=0.5)
    assert "| 1 | 1 | 1 | +0.000% | 0.0000% |" in b
    assert R.field_rows({}, u_c, f3, [1.0]) == ["| lam | W ours [J] | W ccx [J] | W gap | rel L2 of u (ours - ccx) |", "|---|---|---|---|---|", ""]


def test_judge_rows_render_a_failing_quantity():
    lin = rd(10.0, 1.0, (0.1, 0.2, 0.3))
    tab = C.compare_increments(lin, {1.0: rd(9.0, 1.0, (0.1, 0.2, 0.6))}, lin, {1.0: rd(9.0, 1.0, (0.1, 0.2, 0.3))})
    text = "\n".join(R.judge_rows(tab, "demo"))
    assert "### demo" in text and "| 1 | tw0.95 |" in text and "**NO**" in text and "per lam ok/n: 1: 4/5" in text and "all ok: False" in text
    assert json.dumps(C.verdict(tab))  # serialisable


# ---------------------------------------------------------------------------------------------- tools/l5tw_t11a_trend.py
import l5tw_t11a_trend as T  # noqa: E402


def ours_doc(s=0.5):
    """ours json (twist keys as strings after a json round trip): linear flap 10, nonlinear 9.5 at lam 0.5 and 8 at 1; the march also holds lam / s."""
    def r(flap):
        return json.loads(json.dumps(rd(flap, 1.0, (0.1, 0.2, 0.3))))

    nl = {f"{lam:g}": {"lam": lam, "reading": r(f)} for lam, f in ((0.5, 9.5), (1.0, 8.0), (1.0, 8.0), (2.0, 7.0))}
    return {"mesh": "m", "n_nodes": 5, "parked": {"lin": {"reading": r(10.0)}, "nl": nl, "s_modulus_ratio": s,
                                                   "march": {"reached": [0.5, 1.0, 2.0], "complete": True, "halvings": 0}}}


def test_ratios_and_relative_flap_effect():
    d_o = dict.fromkeys(C.QUANTITIES, 2.0)
    d_c = dict.fromkeys(C.QUANTITIES, 1.0) | {"tip_edge": 0.0}
    r = T.ratios(d_o, d_c)
    assert r["tip_flap"] == 2.0 and r["tip_edge"] is None
    assert T.rel_flap_effect(rd(10.0), rd(9.0)) == pytest.approx(-0.1)


def test_summarize_ours_only_and_against_ccx_with_the_modulus_scaled_reading():
    ours = ours_doc()
    only = T.summarize(ours, None, None)
    assert only["rel_flap_ours"] == {0.5: pytest.approx(-0.05), 1.0: pytest.approx(-0.2)} and "lin_gap" not in only
    ccx_lin = rd(11.0, 1.0, (0.1, 0.2, 0.3))
    ccx_nl = {0.5: rd(10.4, 1.0, (0.1, 0.2, 0.3)), 1.0: rd(9.8, 1.0, (0.1, 0.2, 0.3))}
    out = T.summarize(ours, ccx_lin, ccx_nl)
    assert out["lin_gap"]["tip_flap_rel"] == pytest.approx(10.0 / 11.0 - 1.0)
    # A: D_ours(1) = -2.0 against D_ccx(1) = -1.2 per unit load
    assert out["ratio_A"][1.0]["tip_flap"] == pytest.approx(2.0 / 1.2)
    # B (s = 0.5): lin_B = 20, nl_B(1) = 2 * ours(2.0) = 14 -> D_B = -6 against -1.2
    assert out["ratio_B"][1.0]["tip_flap"] == pytest.approx(6.0 / 1.2)


def test_field_metrics_reads_ours_at_lam_over_s():
    f3 = np.array([[0.0, 2.0, 0.0]])
    f_o = {2.0: np.array([[0.0, 1.0, 0.0]])}
    f_c = {1.0: np.array([[0.0, 1.0, 0.0]])}
    assert T.field_metrics(f_o, f_c, f3, 1.0) is None  # ours has no field at lam = 1
    m = T.field_metrics(f_o, f_c, f3, 1.0, s=0.5)
    assert m["w_gap"] == pytest.approx(0.0) and m["l2"] == pytest.approx(0.0)


def test_render_has_a_row_per_mesh_and_marks_missing_ccx_as_na():
    ours = ours_doc()
    s = {8: T.summarize(ours, rd(11.0, 1.0, (0.1, 0.2, 0.3)), {0.5: rd(10.4, 1.0, (0.1, 0.2, 0.3)), 1.0: rd(9.8, 1.0, (0.1, 0.2, 0.3))}), 15: T.summarize(ours, None, None)}
    text = T.render(s)
    assert "| 8 |" in text and "| 15 |" in text and "n/a" in text and "D_ours / D_ccx (same E)" in text
