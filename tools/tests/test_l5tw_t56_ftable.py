"""Tests of the block builders of ``tools/l5tw_t56_ftable.py`` (L5 T56 follow-up F4)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t56_ftable as T  # noqa: E402


def reads(prod, box):
    return {"station": {"skin_arc": {"value": prod}, "box": {"value": box}, "skin_noTE_arc": {"value": box}}}


R = {
    "n20ok": reads(-4.0656, -3.3932),  # TE_rot -0.6724
    "n20og": reads(-3.7880, -2.8452),  # -0.9428
    "ccx_n20_P": reads(-4.0971, -3.4202),  # -0.6769
    "ccx_n20_R": reads(-7.2349, -2.6996),  # -4.5353
    "kg_n20_s1": reads(-3.7880, -2.8452),
    "kg_n20_s1.2372": reads(-4.4608, -2.8134),  # -1.6474
}


def test_f4_block_measured_predicted_and_scan():
    out = T.f4_block(R, lam_ours=1.3102, lam_ccx=1.059)
    assert out["measured"]["ours_amp"] == pytest.approx(0.9428 / 0.6724, rel=1e-3)
    assert out["measured"]["ccx_amp"] == pytest.approx(4.5353 / 0.6769, rel=1e-3)
    assert out["measured"]["ratio"] == pytest.approx(out["measured"]["ccx_amp"] / out["measured"]["ours_amp"])
    assert out["predicted_ratio"] == pytest.approx(4.25, abs=0.05)
    assert out["follows"] is True
    s = out["scan"]["1.2372"]
    assert s["te_rot"] == pytest.approx(-1.6474, abs=1e-4)
    assert out["scan_reading"]["class"] == "does_not_reproduce"


def test_f4_block_without_the_scan_fields_reports_what_is_missing():
    r = {k: v for k, v in R.items() if k.startswith(("n20", "ccx"))}
    out = T.f4_block(r, 1.3102, 1.059)
    assert out["scan"] == {} and out["scan_reading"] is None


def test_f4_block_scan_is_sorted_numerically_and_reports_the_scanned_point_nearest_to_ccx():
    r = dict(R)
    r["kg_n20_s1.3"] = reads(-7.6735, -3.1457)  # TE_rot -4.5278
    r["kg_n20_s1.24"] = reads(-4.4929, -2.8156)
    out = T.f4_block(r, 1.3102, 1.059)
    assert list(out["scan"]) == sorted(out["scan"], key=float)
    assert out["nearest_scan_to_ccx"]["s"] == pytest.approx(1.3)
    assert out["nearest_scan_to_ccx"]["rel_diff"] == pytest.approx(0.0017, abs=5e-4)
