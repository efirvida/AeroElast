"""L5 two-way T120: the correlation length of the post hoc description (``tools/l5tw_t120_read.py``)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t120_read as R  # noqa: E402


def test_the_correlation_length_of_a_sine_is_a_quarter_wave_and_of_noise_one_step():
    z = np.arange(0, 60, 0.05)
    assert R.correlation_length(z, np.sin(2 * np.pi * z / 4.0))["zero_m"] == pytest.approx(1.0, abs=0.1)
    assert R.correlation_length(z, np.random.default_rng(0).normal(size=len(z)))["half_m"] == pytest.approx(0.05)
