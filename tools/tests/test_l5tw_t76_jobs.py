"""L5 T76 (logs/l5_twoway/t76/README.md 3, gate G-R): the pure parts of the two job tools and the stored values their reproduction gates compare against.

``tools/l5tw_t76_shell.py`` and ``tools/l5tw_t76_bd.py`` are SLURM jobs (PETSc / MUMPS, the BeamDyn driver, the run's snapshot): they are verified by their gates (G-R R1, G-R R2, G-L, G-A3).  What is testable offline is pinned here:
the increment arithmetic and the two L180 numbers the gates read (a change of ``logs/l5_twoway/t68/bd_read.json`` must show up here, not as a silent change of the gate).  Written after the job code (no separate RED run for these helpers).
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t76_bd as BD  # noqa: E402
import l5tw_t76_shell as SH  # noqa: E402


def test_increment_is_the_response_per_unit_load_of_a_scaled_run():
    base = np.array([1.0, 2.0, 3.0])
    loaded = base + 0.01 * np.array([10.0, 20.0, 30.0])
    assert BD.increment(base, loaded, 0.01) == pytest.approx([10.0, 20.0, 30.0])


def test_the_stored_beamdyn_linear_total_tip_flap_is_l180s():
    assert BD.stored_bd_lin_tip() == pytest.approx(15.253208840000015, rel=1e-12)
    assert BD.LIN_SCALE == 0.01 and BD.BLADES == ("sonata", "deck")


def test_the_stored_shell_total_tip_flap_is_l180s():
    assert SH.stored_shell_tip() == pytest.approx(14.119445144642066, rel=1e-12)
    assert SH.TIP_Z == 117.0 and SH.FORCE_TIP_N == 1.0e6 and SH.LINE_N_PER_M == 5000.0
