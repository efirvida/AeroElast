"""L5 T5e: element-validity metrics of tools/l5tw_t5e_localmode.py on hand-built quads."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from l5tw_t5e_localmode import corner_cosines, displacement_over_size  # noqa: E402

SQUARE = np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
QUAD = np.array([[0, 1, 2, 3]])


def test_flat_square_is_valid():
    assert abs(corner_cosines(SQUARE, QUAD)[0] - 1.0) < 1e-12


def test_node_pushed_through_the_element_is_folded():
    bent = SQUARE.copy()
    bent[2] = [-0.5, -0.5, 0.0]  # corner 2 pulled through the element: folded
    assert corner_cosines(bent, QUAD)[0] <= 0.0


def test_displacement_over_size_is_relative_to_the_longest_reference_edge():
    u = np.zeros((4, 3))
    u[2] = [3.0, 0.0, 0.0]
    assert abs(displacement_over_size(SQUARE, u, QUAD)[0] - 3.0 / 1.0) < 1e-12
