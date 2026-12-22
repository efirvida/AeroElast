"""L5 T102 (logs/l5_twoway/t102/README.md section 3, stage 2): the pure parts of ``tools/l5tw_t102_bd.py``.

Written BEFORE the module existed (RED first).  References are constructed by hand, never the module's own output:

* ``modify_keypoints``: the key-point block of a BeamDyn primary file (header ``kp_xr``, a units line, ``kp_total`` rows of ``x y z twist``) with the prebend / sweep off (``straight``) and / or the
  initial twist off (``untwist``): ONLY those columns change, the span coordinate, the row count and every other line stay byte for byte;
* ``eta_of_z``: the arc-length fraction of a span position on the key-point curve (the BeamDyn driver's point-load coordinate); on a straight axis it is ``z / L``;
* ``p0_from_units``: the zero-twist-rate position of a force swept in the chord from the stored unit responses (``Fx`` / ``Fy`` 2e4 N, ``Mz`` 3e4 N m): a response constructed with a known
  zero returns it; a load direction rotated away from ``h_hat`` returns a different, hand-computed zero;
* ``own_shift``: the move of a zero between two operators of the same BeamDyn blade.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t102_bd as B  # noqa: E402


def primary_text(n=50):
    head = ["--------- BEAMDYN with OpenFAST INPUT FILE ---", "title", "          1   member_total    - Total number of members (-)", f"         {n}   kp_total        - Total number of key points (-)",
            "     1     50                 - Member number; Number of key points in this member", "\t\t kp_xr \t\t\t kp_yr \t\t\t kp_zr \t\t\t initial_twist", "\t\t  (m)  \t\t\t  (m)  \t\t\t  (m)  \t\t   (deg)"]
    rows = [f"\t {0.01 * i:.5e} \t {0.002 * i:.5e} \t {2.0 * i:.5e} \t {15.0 - 0.3 * i:.5e} " for i in range(n)]
    tail = ["---------------------- MESH PARAMETER", "          3   order_elem", "tail line"]
    return "\n".join(head + rows + tail) + "\n"


def parse(text, n=50):
    lines = text.splitlines()
    i0 = next(i for i, ln in enumerate(lines) if "kp_xr" in ln) + 2
    return np.array([[float(v) for v in lines[i].split()[:4]] for i in range(i0, i0 + n)]), lines, i0


def test_modify_keypoints_straight_keeps_z_and_twist():
    t = primary_text()
    out = B.modify_keypoints(t, straight=True, untwist=False)
    a, la, i0 = parse(t)
    b, lb, _ = parse(out)
    np.testing.assert_array_equal(b[:, 2], a[:, 2])
    np.testing.assert_array_equal(b[:, 3], a[:, 3])
    assert np.all(b[:, 0] == 0.0) and np.all(b[:, 1] == 0.0)
    assert la[:i0] == lb[:i0] and la[i0 + 50:] == lb[i0 + 50:]


def test_modify_keypoints_untwist_keeps_axis():
    t = primary_text()
    out = B.modify_keypoints(t, straight=False, untwist=True)
    a, _, _ = parse(t)
    b, _, _ = parse(out)
    np.testing.assert_array_equal(b[:, :3], a[:, :3])
    assert np.all(b[:, 3] == 0.0)


def test_modify_keypoints_identity_and_both():
    t = primary_text()
    assert B.modify_keypoints(t, straight=False, untwist=False) == t
    b, _, _ = parse(B.modify_keypoints(t, straight=True, untwist=True))
    assert np.all(b[:, [0, 1, 3]] == 0.0)
    assert np.all(b[:, 2] == parse(t)[0][:, 2])


def test_modify_keypoints_rejects_a_file_without_the_block():
    with pytest.raises(ValueError, match="kp_xr"):
        B.modify_keypoints("no key points here\n", straight=True, untwist=False)


def test_eta_of_z_straight_axis_is_z_over_length():
    kp = np.column_stack([np.zeros(11), np.zeros(11), np.linspace(0.0, 100.0, 11)])
    assert B.eta_of_z(kp, 40.0) == pytest.approx(0.4, rel=1e-12)
    assert B.eta_of_z(kp, 0.0) == 0.0 and B.eta_of_z(kp, 100.0) == pytest.approx(1.0, rel=1e-12)


def test_eta_of_z_curved_axis_is_arc_fraction():
    z = np.linspace(0.0, 10.0, 101)
    kp = np.column_stack([0.3 * z, np.zeros_like(z), z])  # a straight but inclined axis: arc = z sqrt(1 + 0.09)
    assert B.eta_of_z(kp, 4.0) == pytest.approx(0.4, rel=1e-9)
    kp2 = np.column_stack([0.01 * z**2, np.zeros_like(z), z])
    e = B.eta_of_z(kp2, 5.0)
    assert 0.49 < e < 0.5  # the axis steepens outboard, so more arc lies beyond half the span: the fraction at half the span is just below one half
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp2, axis=0), axis=1))])
    assert e == pytest.approx(np.interp(5.0, z, arc) / arc[-1], rel=1e-12)


def test_p0_from_units_known_zero():
    # twist rate of a force F_y = F along h_hat = (0, 1, 0) at p c_hat, c_hat = (1, 0, 0): F (th_Fy / 2e4 + p th_Mz / 3e4) with th_Mz > 0
    th_Fy, th_Mz = 0.30, 0.50
    unit_a = {"Fx": 0.0, "Fy": 0.0, "Mz": 0.0}
    unit_b = {"Fx": 0.0, "Fy": th_Fy, "Mz": th_Mz}
    pos = np.linspace(-0.3, 0.3, 7)
    p0 = B.p0_from_units(unit_a, unit_b, 1.0e4, c_hat=(1.0, 0.0, 0.0), h_hat=(0.0, 1.0, 0.0), positions=pos)
    assert p0["p0"] == pytest.approx(-(th_Fy / 2.0e4) / (th_Mz / 3.0e4), rel=1e-12)
    assert p0["max_residual"] < 1e-12


def test_p0_from_units_depends_on_the_load_direction():
    unit_a = {"Fx": 0.0, "Fy": 0.0, "Mz": 0.0}
    unit_b = {"Fx": 0.2, "Fy": 0.3, "Mz": 0.5}
    pos = np.linspace(-0.3, 0.3, 7)
    h = np.array([np.sin(0.1), np.cos(0.1), 0.0])
    c = np.array([np.cos(0.1), -np.sin(0.1), 0.0])
    p0 = B.p0_from_units(unit_a, unit_b, 1.0e4, c_hat=c, h_hat=h, positions=pos)["p0"]
    # by hand: F = 1e4 h, d = p c, M_z = d_x F_y - d_y F_x = 1e4 p (c_x h_y - c_y h_x) = 1e4 p (cos^2 + sin^2) = 1e4 p
    th0 = 1e4 * (h[0] / 2e4 * 0.2 + h[1] / 2e4 * 0.3)
    slope = 1e4 / 3e4 * 0.5
    assert p0 == pytest.approx(-th0 / slope, rel=1e-12)
    assert abs(p0 - (-(0.3 / 2e4) / (0.5 / 3e4))) > 1e-4  # a different zero than for the unrotated direction


def test_own_shift_is_a_difference_of_zeros():
    assert B.own_shift({"p0": -0.05}, {"p0": -0.09}) == pytest.approx(0.04, rel=1e-12)
