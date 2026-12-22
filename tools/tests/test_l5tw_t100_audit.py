"""L5 T100 (logs/l5_twoway/t100/README.md section 3): the wrench audit and the component decomposition of the V1 realisation, on a synthetic straight blade with a known answer.

Written BEFORE ``tools/l5tw_t100_audit.py`` / ``tools/l5tw_t100_blade.shear_components`` existed (RED first).  References: linearity of the minimum-norm realisation (the six
component realisations add up to the realisation of the whole wrench, ``l5tw_t98_run.state_loads``), statics (net force, net moment about a point), and a deliberately built
self-equilibrated force system that must leave the wrench alone and change the second moments of the axial force.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5_oneway_bd_parity as bp  # noqa: E402
import l5tw_t98_run as R98  # noqa: E402
import l5tw_t100_audit as A  # noqa: E402
import l5tw_t100_blade as B  # noqa: E402


def straight_blade(n_strips=6, n_skin=12, web_strips=5):
    """Skin rings of ``n_skin`` nodes in the middle of each 0.5 m strip, two webs of 5 x 3 nodes in the first ``web_strips`` strips (as the T98 states test)."""
    X, kind = [], []
    for s in range(n_strips):
        zc = 0.5 * s + 0.25
        for a in 2.0 * np.pi * np.arange(n_skin) / n_skin:
            X.append([1.0 * np.cos(a), 0.6 * np.sin(a), zc])
            kind.append("skin")
        if s < web_strips:
            for xw in (-0.3, 0.3):
                for y in np.linspace(-0.4, 0.4, 5):
                    for dz in (-0.2, 0.0, 0.2):
                        X.append([xw, y, zc + dz])
                        kind.append("web")
    return np.array(X), np.array(kind)


@pytest.fixture(scope="module")
def blade():
    X, kind = straight_blade()
    rng = np.random.default_rng(11)
    coupling = kind == "skin"
    f = np.zeros_like(X)
    f[coupling] = rng.normal(size=(int(coupling.sum()), 3)) * np.array([1.0, 2.0, 0.3])
    kp_bd = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 10.0]])
    return {"X": X, "kind": kind, "f": f, "coupling": coupling, "kp": kp_bd, "support": np.flatnonzero(coupling)}


def test_the_six_component_realisations_add_up_to_the_shear_state_through_the_skin_and_through_the_webs(blade):
    loads, meta = R98.state_loads(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    comps, cmeta = B.shear_components(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    assert set(comps) == {"Fx", "Fy", "Fz", "Mx", "My", "Mz"}
    skin = sum(c["skin"] for c in comps.values())
    web = sum(c["web"] for c in comps.values())
    assert np.abs(skin - loads["shear"]).max() < 1e-9
    assert np.abs(web - loads["shear_web"]).max() < 1e-9
    assert cmeta["web_realisation_fallback_strips"] == meta["web_realisation_fallback_strips"]


def test_each_component_realisation_carries_exactly_its_own_wrench_column(blade):
    comps, cmeta = B.shear_components(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    X, k = blade["X"], np.floor(blade["X"][:, 2] / bp.STRIP_M).astype(int)
    for name, col in (("Fy", 1), ("Mz", 5)):
        for realisation in ("skin", "web"):
            f = comps[name][realisation]
            for i, b in enumerate(np.unique(k)):
                if realisation == "web" and i in cmeta["web_realisation_fallback_strips"]:
                    continue
                m = k == b
                r0 = bp.ref_axis_mesh(blade["kp"], float(cmeta["z_strips"][i]))[0]
                F, M = A.wrench_about(X[m], f[m], r0)
                w = np.concatenate([F, M])
                want = np.zeros(6)
                want[col] = cmeta["shear_wrench"][i][col]
                assert np.abs(w - want).max() < 1e-9 * (1.0 + np.abs(cmeta["shear_wrench"][i]).max()), (name, realisation, i)


def test_the_wrench_audit_reports_identical_wrenches_for_two_realisations_and_flags_a_net_force(blade):
    loads, meta = R98.state_loads(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    ok = A.audit_realisations(blade["X"], loads["shear"], loads["shear_web"], blade["kp"], meta["z_strips"], bp)
    assert ok["max_rel_force"] < 1e-9 and ok["max_rel_moment"] < 1e-9 and ok["max_rel_moment_other_point"] < 1e-9
    bad = loads["shear_web"].copy()
    m = np.floor(blade["X"][:, 2] / bp.STRIP_M).astype(int) == 2
    bad[np.flatnonzero(m)[0]] += np.array([0.0, 5.0, 0.0])  # a stray net force in one strip
    flagged = A.audit_realisations(blade["X"], loads["shear"], bad, blade["kp"], meta["z_strips"], bp)
    assert flagged["max_rel_force"] > 1e-3 and flagged["worst_strip_force"] == 2


def test_a_self_equilibrated_axial_quadrupole_has_no_wrench_and_a_nonzero_second_moment():
    X = np.array([[1.0, 1.0, 5.0], [-1.0, -1.0, 5.0], [1.0, -1.0, 5.0], [-1.0, 1.0, 5.0]])
    f = np.zeros((4, 3))
    f[:, 2] = [1.0, 1.0, -1.0, -1.0]  # axial forces +1 at (1, 1) and (-1, -1), -1 at (1, -1) and (-1, 1)
    F, M = A.wrench_about(X, f, np.array([0.0, 0.0, 5.0]))
    assert np.abs(F).max() < 1e-12 and np.abs(M).max() < 1e-12  # no net force and no moment about the centre
    F2, M2 = A.wrench_about(X, f, np.array([0.3, -0.2, 4.0]))
    assert np.abs(F2).max() < 1e-12 and np.abs(M2).max() < 1e-12  # nor about any other point
    s2 = A.axial_second_moments(X, f, np.array([0.0, 0.0, 5.0]), np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    assert s2["sum_fz_c_h"] == pytest.approx(4.0) and s2["sum_fz_c2"] == pytest.approx(0.0, abs=1e-12)  # invisible to the wrench, visible to the second moment sum f_z c h


def test_a_moment_only_component_is_not_flagged_for_the_round_off_of_its_zero_force(blade):
    """The first smoke flagged the ``Fy`` component's net MOMENT (5.0) and the ``Mz`` component's net FORCE (11.5): ratios of two round-off numbers.  The relative difference of a
    wrench component is taken against the largest value of that component over the strips of the field (a floor), not against its own zero."""
    comps, cmeta = B.shear_components(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    for name in ("Fy", "Mz", "Mx"):
        out = A.audit_realisations(blade["X"], comps[name]["skin"], comps[name]["web"], blade["kp"], cmeta["z_strips"], bp)
        # 1e-6: the normal equations of ``distribute_wrench`` on the synthetic web set (two planes) are ill-conditioned (relative moment error 7e-8 observed); the real blade's shear
        # state agrees to 1e-13 and the audit reports the real numbers
        assert out["max_rel_force"] < 1e-6 and out["max_rel_moment"] < 1e-6 and out["max_rel_moment_other_point"] < 1e-6, name


def test_the_second_moment_table_sums_the_axial_force_moments_over_the_strips_of_a_window(blade):
    loads, meta = R98.state_loads(bp, blade["X"], blade["f"], blade["kp"], blade["support"], blade["coupling"])
    t = A.second_moment_table(blade["X"], loads["shear"], loads["shear_web"], blade["kp"], meta["z_strips"], bp, np.array([-1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    assert t["n_strips"] == meta["n_strips"]
    for rel in ("skin", "web"):
        assert set(t[rel]) == {"sum_fz_c2", "sum_fz_c_h", "sum_fz_h2", "sum_abs_fz"}
    # an independent sum over all strips of the web field about each strip's r0
    X, k = blade["X"], np.floor(blade["X"][:, 2] / bp.STRIP_M).astype(int)
    want = 0.0
    for i, b in enumerate(np.unique(k)):
        m = k == b
        r0 = bp.ref_axis_mesh(blade["kp"], float(meta["z_strips"][i]))[0]
        d = X[m] - r0
        want += float(np.sum(loads["shear_web"][m][:, 2] * (d @ np.array([-1.0, 0.0, 0.0])) * (d @ np.array([0.0, 1.0, 0.0]))))
    assert t["web"]["sum_fz_c_h"] == pytest.approx(want, rel=1e-12, abs=1e-12)
