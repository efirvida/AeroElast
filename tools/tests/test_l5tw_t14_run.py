"""Smoke tests of the L5 two-way T14 driver (tools/l5tw_t14_run.py): the CLI, and the BeamDyn stage end to end when the inputs and the driver binary exist."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
TOOLS = REPO / "tools"
MEANS = Path(os.environ.get("SCRATCH", "/nonexistent")) / "l5_twoway/t5f/n20_means.npz"
SONATA = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
BEAMDYN = Path(os.environ.get("BEAMDYN_DRIVER", "/scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver"))
DECK = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"


def test_cli_help_lists_the_documented_switches():
    out = subprocess.run([sys.executable, "-I", str(TOOLS / "l5tw_t14_run.py"), "--help"], capture_output=True, text=True, cwd=REPO, env={**os.environ, "PYTHONPATH": str(TOOLS)})
    assert out.returncode == 0, out.stderr[-500:]
    for flag in ("--means", "--sonata", "--work", "--out", "--chord-divisions", "--bd-only", "--no-tip"):
        assert flag in out.stdout


@pytest.mark.skipif(not (MEANS.exists() and SONATA.exists() and BEAMDYN.exists() and DECK.exists()), reason="needs the T5f means file, the SONATA blade, the deck and beamdyn_driver")
def test_beamdyn_stage_reproduces_the_t5f_linear_beamdyn_twist_and_the_states_add_up(tmp_path):
    out = tmp_path / "run.json"
    env = {**os.environ, "IEA15_DECK_DIR": str(DECK), "TMPDIR": str(tmp_path)}
    r = subprocess.run([sys.executable, str(TOOLS / "l5tw_t14_run.py"), "--means", str(MEANS), "--sonata", str(SONATA), "--work", str(tmp_path / "bd"), "--out", str(out),
                        "--bd-only", "--no-tip"], capture_output=True, text=True, cwd=REPO, env=env)
    assert r.returncode == 0, (r.stdout + r.stderr)[-1500:]
    d = json.loads(out.read_text())
    assert d["strips"]["sum_groups_max_abs_err"] < 1e-8
    cross = json.loads((REPO / "logs/l5_twoway/t5f/cross_n20.json").read_text())["bd"]
    full = d["bd"]["variants"]["full"]
    # same loads, same BeamDyn: the prototype bins from the coupling nodes only (strip z differs from the mesh strips by less than 0.1 m), so close, not identical
    assert full["total"]["0.6"] == pytest.approx(cross["up4_ours_lin"]["twist_0.6"], abs=5e-3)
    assert full["base"]["0.6"] == pytest.approx(cross["up4_noload"]["twist_0.6"], abs=1e-6)
    s = sum(d["bd"]["groups"][g]["inc"]["0.6"] for g in ("torque", "bend", "shear"))
    assert s == pytest.approx(full["inc"]["0.6"], abs=2e-2)  # BeamDyn is linear at scale 0.01: the states add up to the full response within the closure
    # the zeroed variants really remove the coupling: with K16/K26 and K36/K46/K56 zero the two variants are the same blade
    a, b = d["bd"]["variants"]["no_twist_coupling"], d["bd"]["variants"]["no_shear_twist"]
    assert a["inc"]["0.6"] == pytest.approx(b["inc"]["0.6"], abs=1e-12)  # the SONATA file carries no bend-twist / extension-twist coupling
    assert np.isfinite(d["sonata"]["k66"]).all()
