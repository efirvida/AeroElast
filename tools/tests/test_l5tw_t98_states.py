"""L5 T98 (logs/l5_twoway/t98/README.md section 2): the state loads of ``tools/l5tw_t98_run.state_loads`` on a synthetic straight blade.

DECLARED DEVIATION from test-first: ``state_loads`` (the glue of the T14 states and of the web realisation V1) was written BEFORE this test; the identities below are the statements of
``l5tw_t14_core`` (the states add to the strip wrench) and of the pre-set (V1 is statically equivalent to the skin realisation), checked here on data with a known answer.
"""

import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5_oneway_bd_parity as bp  # noqa: E402
import l5tw_t98_run as R  # noqa: E402


def straight_blade(n_strips=6, n_skin=12, web_strips=5):
    """Skin rings of ``n_skin`` nodes at the middle of each 0.5 m strip and web nodes (two webs of 5 x 3 nodes) in the first ``web_strips`` strips."""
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


def test_the_four_states_add_to_the_field_and_the_web_realisation_is_statically_equivalent_to_the_skin_one():
    X, kind = straight_blade()
    rng = np.random.default_rng(7)
    coupling = kind == "skin"
    f = np.zeros_like(X)
    f[coupling] = rng.normal(size=(int(coupling.sum()), 3))
    kp_bd = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 10.0]])
    loads, meta = R.state_loads(bp, X, f, kp_bd, np.flatnonzero(coupling), coupling)
    total = loads["torque"] + loads["bend"] + loads["shear"] + loads["intro"]
    assert np.abs(total - f).max() < 1e-12
    assert meta["n_strips"] == 6
    assert meta["sum_groups_max_abs_err"] < 1e-9  # torque + bend + shear = the strip wrench (T14 identity)
    assert meta["web_realisation_fallback_strips"] == [5]  # the last strip has no web node: it keeps the skin realisation
    assert meta["n_web_realised"] == 5
    k = np.floor(X[:, 2] / bp.STRIP_M).astype(int)
    for i, b in enumerate(np.unique(k)):
        m = k == b
        r0 = bp.ref_axis_mesh(kp_bd, float(meta["z_strips"][i]))[0]
        fs, fw = loads["shear"][m], loads["shear_web"][m]
        assert np.abs(fs.sum(0) - fw.sum(0)).max() < 1e-9
        assert np.abs(np.cross(X[m] - r0, fs).sum(0) - np.cross(X[m] - r0, fw).sum(0)).max() < 1e-9
        if i < 5:
            assert np.abs(fw[kind[m] == "skin"]).max() == 0.0  # realised through the web nodes only
            assert np.abs(fw[kind[m] == "web"]).max() > 0.0
        else:
            assert np.abs(fw[kind[m] == "skin"]).max() > 0.0  # fallback: the skin realisation
    assert meta["shear_web_resultant_err_N"] < 1e-9
