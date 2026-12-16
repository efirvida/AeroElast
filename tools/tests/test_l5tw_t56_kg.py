"""Tests of the pure parts of ``tools/l5tw_t56_kg.py`` and of the field discovery of ``tools/l5tw_t56_reads.py`` (L5 T56 follow-up F)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
kg = pytest.importorskip("l5tw_t56_kg")
reads = pytest.importorskip("l5tw_t56_reads")


def test_n_components_returns_integrated_resultants_not_stresses():
    tab = {"N_ss": np.array([10.0]), "sigma_cc": np.array([2.0e6]), "sigma_sc": np.array([-1.0e6]), "h": np.array([0.004])}
    n = kg.n_components(tab)
    assert n["N_ss"][0] == 10.0 and n["N_cc"][0] == pytest.approx(8000.0) and n["N_sc"][0] == pytest.approx(-4000.0)


def test_f1_flags_a_compressive_element_difference_that_the_whole_window_hides():
    # element 0 carries the peak and agrees; element 1 is compressive in ccx only and differs by 10 % of the peak
    h = np.array([0.01, 0.002])
    n_ss = np.array([1000.0, 50.0])
    ours = {"z": np.array([105.0, 106.0]), "region": np.array(["cap", "te"]), "h": h, "N_ss": n_ss, "sigma_ss": n_ss / h, "sigma_cc": np.array([1.0e5, 2.0e6]), "sigma_sc": np.array([0.0, 0.0])}
    theirs = {k: v.copy() for k, v in ours.items()}
    theirs["N_ss"] = np.array([1000.0, -50.0])  # 100 N/m apart = 10 % of the 1000 peak
    theirs["sigma_ss"] = theirs["N_ss"] / h
    out = kg.f1(ours, theirs)
    assert out["n_elements"] == 2 and out["n_compressive"] == 1
    assert out["all"]["N_ss"]["max_d"] == pytest.approx(0.1)
    assert out["verdict"] == "PRE-STRESS DIFFERS"
    assert out["worst_element"]["N_ss"]["region"] == "te"


def test_reads_discovery_finds_the_kg_scan_fields(tmp_path, monkeypatch):
    d = tmp_path / "kg"
    d.mkdir()
    np.savez(d / "kg_n20_s1.1.npz", U=np.zeros(1))
    monkeypatch.setattr(reads, "FILES", (d,))
    assert reads.discover() == {"kg_n20_s1.1": ("n20", d / "kg_n20_s1.1.npz")}


def test_reads_discovery_skips_the_non_field_arrays_of_the_kg_directory(tmp_path, monkeypatch):
    d = tmp_path / "kg"
    d.mkdir()
    np.savez(d / "kg_n20_F1_elements.npz", z=np.zeros(1))
    np.savez(d / "kg_n20_s1.npz", U=np.zeros(1))
    monkeypatch.setattr(reads, "FILES", (d,))
    assert list(reads.discover()) == ["kg_n20_s1"]
