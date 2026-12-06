"""Pure parts of tools/l5tw_t5d_cross.py (summary scalars, BeamDyn rescaling); no mesh, no BeamDyn, no aeroelast."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5d_cross as X  # noqa: E402


def test_summarize_profile_reads_the_tip_and_the_three_radii():
    z = np.linspace(0.0, 117.0, 118)
    flap = 1e-3 * z**2
    edge = -1e-2 * z
    twist = -0.04 * z
    s = X.summarize_profile(z, flap, edge, twist)
    assert s["tip_flap"] == pytest.approx(1e-3 * 117.0**2) and s["tip_edge"] == pytest.approx(-1.17)
    for x in (0.6, 0.8, 0.95):
        assert s[f"twist_{x}"] == pytest.approx(-0.04 * (x * 120.97 - 3.97))


def test_summarize_profile_extrapolates_a_tip_node_just_short_of_117_and_rejects_a_short_profile():
    z = np.linspace(0.0, 116.8, 100)
    s = X.summarize_profile(z, 2.0 * z, 0.0 * z, 0.0 * z)
    assert s["tip_flap"] == pytest.approx(234.0)
    with pytest.raises(ValueError):
        X.summarize_profile(np.linspace(0.0, 100.0, 50), np.zeros(50), np.zeros(50), np.zeros(50))  # 0.95 R is beyond the profile


def test_bd_total_rescales_a_small_load_run_to_full_load_and_is_exact_for_a_linear_response():
    z = np.linspace(0.0, 117.0, 5)
    base = {"z": z, "td": np.column_stack([0.5 * z, np.zeros(5), np.zeros(5)]), "twist_deg": np.zeros(5), "root": {}}
    delta = np.column_stack([z**2, -z, np.zeros(5)])
    loaded = {"z": z, "td": base["td"] + 0.01 * delta, "twist_deg": 0.01 * (-0.1 * z), "root": {"RootMyr": 3.0}}
    tot = X.bd_total(base, loaded, 0.01)
    assert tot["td"] == pytest.approx(base["td"] + delta)
    assert tot["twist_deg"] == pytest.approx(-0.1 * z)
    assert tot["root"] == {"RootMyr": 3.0}
    same = X.bd_total(base, {"z": z, "td": base["td"] + delta, "twist_deg": -0.1 * z, "root": {}}, 1.0)
    assert same["td"] == pytest.approx(base["td"] + delta)
