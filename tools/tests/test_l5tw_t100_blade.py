"""L5 T100 (logs/l5_twoway/t100/README.md section 3): the ring selection and the sweep geometry of T-b (pure parts of ``tools/l5tw_t100_blade.py``).  Written first (RED)."""

import sys
from pathlib import Path

import numpy as np


TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t100_blade as B  # noqa: E402


def test_the_ring_nearest_a_span_is_chosen_by_mean_blade_z():
    z_mean = np.array([10.0, 84.7, 99.6, 100.3, 101.0])
    assert B.nearest_ring(z_mean, 100.0) == 3
    assert B.nearest_ring(z_mean, 85.0) == 1


def test_the_load_point_and_direction_follow_the_section_frame_in_the_coned_frame():
    cone = np.array([[1.0, 0.0, 0.0], [0.0, 0.99, -0.14106735979665885], [0.0, 0.14106735979665885, 0.99]])  # any rotation: R_x
    c_hat, h_hat = np.array([-1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])
    r0 = np.array([0.0, -2.0, 100.0])
    P, F = B.load_in_rotor_frame(r0, c_hat, h_hat, p=0.1, force=1.0e4, rotation=cone, center=np.array([0.0, 0.0, -3.97]))
    centre = np.array([0.0, 0.0, -3.97])
    assert np.allclose(P, centre + cone @ ((r0 + 0.1 * c_hat) - centre))  # the point of the blade frame, coned about the hub
    assert np.allclose(F, 1.0e4 * (cone @ h_hat))  # a vector is rotated, not translated
