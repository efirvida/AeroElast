"""Pure functions of ``tools/l3xm_t14_rated2e.py`` on synthetic inputs: no mesh, no solver, no result files
(odd/tasks/l3-cross-model-multiblade.md, T14, S10)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t14_rated2e as T  # noqa: E402


def test_import_has_no_side_effect():
    r = subprocess.run([sys.executable, "-c", "import l3xm_t14_rated2e"], cwd=str(TOOLS), capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert r.stdout == "" and r.stderr == ""


def test_pct_is_signed_relative_to_second_argument():
    assert T.pct(1.1, 1.0) == pytest.approx(10.0)
    assert T.pct(0.9, 1.0) == pytest.approx(-10.0)


def test_best_partners_returns_best_and_runner_up():
    assert T.best_partners(np.array([0.1, 0.95, 0.4, 0.3])) == (1, 0.95, 2, 0.4)


def test_decompose_ksp_is_the_whole_gap():
    """CCX equal to the shell without K_SP: removing K_SP closes the gap fully (share 1) and CCX needs no K_SP (implied 0)."""
    fp, fkg = 1.0, 1.1
    fksp = float(np.sqrt(fkg**2 - 0.05))
    d = T.decompose(fp, fkg, fksp, 1.0, fkg)
    assert d["ksp_share_of_gap"] == pytest.approx(1.0)
    assert d["ccx_implied_ksp_over_shell_ksp"] == pytest.approx(0.0)
    assert d["ccx_vs_shell_noksp_pct"] == pytest.approx(0.0)
    assert d["shift_shell_noksp_pct"] == pytest.approx(10.0)


def test_decompose_ccx_equals_shell_with_ksp():
    """CCX identical to the shell with K_SP: no gap, implied K_SP ratio 1."""
    fp, fkg, fksp = 1.0, 1.1, 1.05
    d = T.decompose(fp, fkg, fksp, fp, fksp)
    assert d["gap_hz2"] == pytest.approx(0.0)
    assert d["ccx_implied_ksp_over_shell_ksp"] == pytest.approx(1.0)
    assert d["ccx_vs_shell_ksp_pct"] == pytest.approx(0.0)


def test_decompose_gap_unrelated_to_ksp_has_zero_share():
    """K_SP changes nothing (f_noksp == f_ksp): the share is not defined as 1; the gap is entirely elsewhere."""
    d = T.decompose(1.0, 1.1, 1.1, 1.0, 1.2)
    assert d["d_ksp_hz2"] == 0.0
    assert d["ksp_share_of_gap"] == pytest.approx(0.0)
    assert np.isnan(d["ccx_implied_ksp_over_shell_ksp"])


def test_mac_identical_profiles_give_one_and_orthogonal_zero():
    bins = 6
    p = np.zeros((2, 3, bins))
    p[0, 0] = np.arange(1, bins + 1)  # edge-like
    p[1, 1] = np.arange(1, bins + 1)  # flap-like
    m = T.mac(p, p)
    np.testing.assert_allclose(np.diag(m), 1.0)
    np.testing.assert_allclose(m[0, 1], 0.0, atol=1e-12)


def test_profile_bins_span_and_shape():
    coords = np.column_stack([np.zeros(8), np.zeros(8), np.arange(8.0)])
    trans = np.zeros((1, 8, 3))
    trans[0, :, 1] = 2.0
    p = T._profile(coords, trans, bins=4)
    assert p.shape == (1, 3, 4)
    np.testing.assert_allclose(p[0, 1], 2.0)
    np.testing.assert_allclose(p[0, 0], 0.0)


def test_decompose_pure_inplane_spin_softening_is_minus_one_in_frot2_units():
    """f^2 -> f^2 - f_rot^2 (the Hz^2 form of -w^2 M on a purely in-plane mode): d_KSP / f_rot^2 = -1 and the K_G term is zero."""
    f, f_rot = 2.0, 0.3
    fksp = float(np.sqrt(f**2 - f_rot**2))
    d = T.decompose(f, f, fksp, f, fksp, f_rot)
    assert d["d_ksp_over_frot2"] == pytest.approx(-1.0)
    assert d["d_kg_over_frot2"] == pytest.approx(0.0)
    assert d["gap_over_frot2"] == pytest.approx(0.0)
