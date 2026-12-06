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


def test_shell_reads_runs_the_production_twist_on_the_participant_frame_displacement_when_given():
    """A coned mesh: the common reads use the blade-frame displacement, the production strip read the participant's (rotor-frame) one (``U_prod``)."""
    zs = np.linspace(0.0, 117.0, 40)
    n_ring = 30  # slab_groups needs >= 24 nodes per 0.5 m slab
    ph = 2 * np.pi * np.arange(n_ring) / n_ring
    X = np.array([[0.5 * np.cos(p), 0.3 * np.sin(p), z + 0.05 * (i % 3)] for z in zs for i, p in enumerate(ph)])  # a non-planar ring per slab (rank 6)
    ring_of = [np.arange(k * n_ring, (k + 1) * n_ring) for k in range(len(zs))]

    class Prod:
        _ref_coords = X
        _strip_ring_indices = ring_of

        @staticmethod
        def _section_rotation(U, ring):
            return float(np.radians(U[ring, 0].mean()))  # the stub 'rotation' is the ring's mean x displacement in degrees

    kp = np.column_stack([np.zeros(10), np.zeros(10), np.linspace(0.0, 117.0, 10)])
    U_blade = np.zeros_like(X)
    U_rotor = np.zeros_like(X)
    U_rotor[:, 0] = 2.0
    idx = np.arange(len(X))
    base = X.copy()
    r0 = X5_shell_reads(Prod, idx, base, U_blade, kp, np.zeros_like(X))
    r1 = X5_shell_reads(Prod, idx, base, U_blade, kp, np.zeros_like(X), U_prod=U_rotor)
    assert all(v == pytest.approx(0.0) for v in r0["production_twist"].values())  # default: same array as the common reads
    assert all(v == pytest.approx(2.0) for v in r1["production_twist"].values())
    assert r0["tip_flap"] == pytest.approx(r1["tip_flap"])  # the common reads never see U_prod


def X5_shell_reads(prod, idx, X_blade, U_blade, kp, f3, **kw):  # noqa: N802
    return X.shell_reads(prod, idx, X_blade, U_blade, kp, f3, "t", **kw)
