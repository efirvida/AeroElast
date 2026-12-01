"""Pure helpers of ``tools/l3xm_t2_run.py`` (BeamDyn deck / BeamDyn + SONATA harness, odd/tasks/l3-cross-model-multiblade.md T2, T8a): the modal
blade-file processing (v4 vs v5 MODAL DAMPING block, advisory R3-untested-modal-damping-skip), the SONATA station reader and the ``--sonata`` override.
Text files and numpy only: no OpenFAST run."""

from __future__ import annotations

import dataclasses
import re
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools"))

import l3xm_blade as B  # noqa: E402
import l3xm_t2_run as T  # noqa: E402

V4 = """------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------
Generated
---------------------- BLADE PARAMETERS --------------------------------------
2                      station_total - Number of blade input stations (-)
1                      damp_type   - Damping type: 0: no damping; 1: damped
---------------------- DAMPING COEFFICIENT------------------------------------
    mu1         mu2
 0.004048    0.003153
---------------------- DISTRIBUTED PROPERTIES---------------------------------
 0.000000000000000e+00
 1.0 0.0
"""
MODAL = (" ---------------------- MODAL DAMPING --------------------------------------\n"
         "1 n_modes - Number of modal damping coefficients (unused)\n"
         "0.0123 zeta - Modal damping coefficients (unused)\n")
V5 = V4.replace("---------------------- DISTRIBUTED PROPERTIES", MODAL + "---------------------- DISTRIBUTED PROPERTIES")


def _process(tmp_path, text):
    f = tmp_path / "blade.dat"
    f.write_text(text)
    return T.modal_blade_text()(f)


def test_v5_modal_damping_block_is_left_as_written(tmp_path):
    """A blade file that already has a MODAL DAMPING block (v5, e.g. the IEA-3.4 conversion) only gets damp_type 0: the block, with its own
    zeta, is neither duplicated nor rewritten."""
    out = _process(tmp_path, V5)
    assert out.count("MODAL DAMPING") == 1
    assert MODAL in out and "0.0123 zeta" in out
    assert out == V5.replace("1                      damp_type", "0                      damp_type")
    assert re.search(r"^0\s+damp_type", out, flags=re.M)


def test_v4_gets_the_unused_modal_damping_block_once(tmp_path):
    """A v4 blade file (no block) gets the unused block immediately before DISTRIBUTED PROPERTIES, damp_type 0, the rest unchanged."""
    out = _process(tmp_path, V4)
    assert out.count("MODAL DAMPING") == 1
    head, tail = out.split(" ---------------------- MODAL DAMPING")
    assert tail.split("---------------------- DISTRIBUTED PROPERTIES")[0].splitlines()[1:] == [
        "1 n_modes - Number of modal damping coefficients (unused)", "0 zeta - Modal damping coefficients (unused)"]
    assert re.search(r"^0\s+damp_type", head, flags=re.M)
    assert out.replace(" ---------------------- MODAL DAMPING --------------------------------------\n1 n_modes - Number of modal damping coefficients (unused)\n"
                       "0 zeta - Modal damping coefficients (unused)\n", "") == V4.replace("1                      damp_type", "0                      damp_type")


def test_modal_blade_text_is_idempotent(tmp_path):
    once = _process(tmp_path, V4)
    assert _process(tmp_path, once) == once


def test_v4_without_distributed_properties_header_is_rejected(tmp_path):
    with pytest.raises(ValueError, match="DISTRIBUTED PROPERTIES"):
        _process(tmp_path, V4.replace("DISTRIBUTED PROPERTIES", "OTHER"))


@pytest.mark.parametrize("key", ("iea22", "iea34"))
def test_shipped_decks_process(tmp_path, key):
    """The official blade files of the blades whose modal case is built from the decks (v4 style IEA-22, v5 IEA-3.4) go through the same function."""
    blade = B.get_blade(key)
    out = _process(tmp_path, blade.bd_blade.read_text())
    assert out.count("MODAL DAMPING") == 1 and re.search(r"^0\s+damp_type", out, flags=re.M)


# ---------------------------------------------------------------------------------------------------------------- SONATA station reader
def _station_dir(root, eta, scale):
    d = root / f"eta_{eta:.6f}"
    d.mkdir(parents=True)
    K = scale * np.eye(6)[None]
    M = 0.5 * scale * np.eye(6)[None]
    T.write_blade(B.IEA22.bd_blade, d / "any-name_BeamDyn_Blade.dat", [eta], K, M)


def test_sonata_tables_reads_any_blade_name_matches_and_interpolates(tmp_path):
    for eta, scale in ((0.2, 1.0), (0.6, 3.0)):
        _station_dir(tmp_path, eta, scale)
    blade = dataclasses.replace(B.IEA22, sonata={"adh": {"sources": (tmp_path,), "sections": None}})
    K, M, interp, used = T.sonata_tables(blade, "adh", [0.2, 0.4, 0.6000004])
    assert [k[0, 0] for k in K] == pytest.approx([1.0, 2.0, 3.0])
    assert [m[0, 0] for m in M] == pytest.approx([0.5, 1.0, 1.5])
    assert interp == [(0.4, 0.2, 0.6)]
    assert used["0.400000"].startswith("INTERPOLATED") and not used["0.200000"].startswith("INTERPOLATED")


def test_stale_dat_is_not_read(tmp_path):
    """``<dat>.stale`` (what ``l3xm_t9_sonata`` leaves after invalidating a station) is not a station result."""
    _station_dir(tmp_path, 0.2, 1.0)
    _station_dir(tmp_path, 0.6, 3.0)
    d = tmp_path / "eta_0.400000"
    d.mkdir()
    (d / "x_BeamDyn_Blade.dat.stale").write_text("garbage")
    blade = dataclasses.replace(B.IEA22, sonata={"adh": {"sources": (tmp_path,), "sections": None}})
    _K, _M, interp, _u = T.sonata_tables(blade, "adh", [0.4])
    assert interp == [(0.4, 0.2, 0.6)]


# ---------------------------------------------------------------------------------------------------------------- --sonata override
def test_sonata_override_sets_variants_and_leaves_the_rest():
    blade = T.sonata_override(B.IEA34, ["adh=a,b", "noadh=c"])
    assert T.variants(blade) == ("deck", "adh", "noadh")
    assert blade.sonata["adh"]["sources"] == (Path("a"), Path("b")) and blade.sonata["noadh"]["sources"] == (Path("c"),)
    assert blade.sonata["adh"]["sections"] is None
    assert dataclasses.replace(blade, sonata=None) == B.IEA34


def test_sonata_override_without_items_is_identity():
    assert T.sonata_override(B.IEA34, None) is B.IEA34
    assert T.variants(B.IEA34) == ("deck",)


@pytest.mark.parametrize("items", (["adh"], ["=x"], ["adh="], ["adh=a", "adh=b"]))
def test_sonata_override_rejects_malformed(items):
    with pytest.raises(ValueError):
        T.sonata_override(B.IEA22, items)
