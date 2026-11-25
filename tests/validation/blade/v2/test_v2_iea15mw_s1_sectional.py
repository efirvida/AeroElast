"""S-1 on the windIO v2 blade: sectional EI / mass / GJ / EA vs BeamDyn (v2 counterpart of group 38).

Same reference (official BeamDyn 6x6 deck, elastic-centre principal EI), same metrics (mid-span 0.2-0.85 of the
tip z, mean |rel err| of EI_edge, EI_flap, m(r), GJ, EA(CLT)), same tolerance (5 %, ``_TOL`` as in
``tests/test_iea15mw_s1_sectional.py``), same extractions (tangent-frame curvature EI on two tip-load solves, lumped
mass partition, static torsion GJ with the end-ring wall shear flow, direct CLT EA).  Only the mesh and the station
membership differ: ``build_v2_blade(0.25, skin_reference="mid")`` with the v2 extractor of
``tests/support/v2_sectional.py`` (stations = ring-to-ring bays; evaluated on the 49 bays of the reference-axis grid,
as v1 uses ``native_bay_centres``).  See docs/validation/_pending/63-v2_blade_sectional_distribution/NOTES.md.

S28 (odd/tasks/l3-v2-closure.md, T48a): every deck reference is the stiffness of the SAME load case the shell applies,
from the deck's full 6x6 (``tools/beam_reference.load_beamdyn_load_case``): GJ = 1/(K^-1)[5,5] (pure end torque, the
Saint-Venant wall flow of ``run_s1_sectional.ea_gj_from_static_response``), EI_edge/EI_flap = 1/(K^-1)[3,3] / [4,4] (the
tip force's section resultant is a moment about one axis, read about global X/Y projected normal to the tangent,
``postprocess/sectional.py::_ei_tangent_frame``; the deck frame is the untwisted blade frame, so no rotation), EA = K33
(the CLT section integral is a uniform axial strain with zero curvature).  The previous references (elastic-centre
principal EI, raw K66) stay available as ``reference="principal"`` and are printed beside, with the raw K66/K44/K55.

Marks: slow (4 static solves on the 28 k-node mesh; run it as a SLURM job, never on a login node).
"""

from __future__ import annotations

import sys

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")

from tests.support.assertions import assert_residual_below  # noqa: E402
from tests.support.paths import REPO_ROOT  # noqa: E402
from tests.support.v2_blade import build_v2_blade, mesh_identity  # noqa: E402
from tests.support.v2_sectional import (  # noqa: E402
    V2SectionalExtractor,
    bay_centres_v2,
    ea_gj_from_static_response_v2,
    ring_ids_for_v2_mesh,
)

sys.path.insert(0, str(REPO_ROOT / "tools"))

from beam_reference import load_beamdyn_blade, load_beamdyn_load_case  # noqa: E402

ELEMENT_SIZE = 0.25
SKIN_REFERENCE = "mid"
#: Maintainer rule 2026-10-16 (every L3 tolerance <= 5 %), identical to the v1 test.
_TOL = 0.05
_REF = ("BeamDyn blade deck of the official IEA 15 MW reference turbine (IEA-15-240-RWT_BeamDyn_blade.dat, "
        "6x6 section matrices; each stiffness is that of the load case the shell applies, from the full 6x6: "
        "GJ = 1/(K^-1)[6,6], EI = 1/(K^-1)[4,4] / [5,5], EA = K33; S28)")


def _interp(x_src, y_src, x_dst):
    return np.interp(x_dst, x_src, y_src)


def compute_s1_v2(element_size=ELEMENT_SIZE, skin_reference=SKIN_REFERENCE):
    """All S-1 channels of the v2 blade (shared by the test fixture and the sbatch driver)."""
    deck = REPO_ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
    bd = load_beamdyn_blade(deck)
    lc = load_beamdyn_load_case(deck)
    mesh, props = build_v2_blade(element_size, skin_reference=skin_reference)
    print(mesh_identity(mesh), flush=True)  # S8: a number that cannot be traced to a mesh is not evidence
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    stations = bay_centres_v2()
    sec = ext.extract(stations=stations)  # mass path
    z_static, ei_flap, ei_edge = ext.ei_from_static_response(props, frame="tangent", stations=stations)
    # GJ is read with the box fit (caps + webs): the all-node rigid fit reads the in-plane distortion of the skin and
    # TE panels as twist, a measured ~3 pp bias on this blade; with the box fit the FE GJ agrees with the independent
    # thin-wall Bredt integral of the same section to 0.5 % on average over 0.2-0.85 (odd/tasks/l3-v2-closure.md L31).
    # EI keeps the all-node fit: the box fit does not change it (-3.97 -> -3.79 %, same document).
    z_eg, _ea_resp, gj_static, ea_clt = ea_gj_from_static_response_v2(
        mesh, props, numad_data=mesh.numad_mesh_data, stations=stations, ring_ids=ring, fit_nodes="box")
    mid = (z_static > 0.2 * z_static.max()) & (z_static < 0.85 * z_static.max())
    return {
        "z": z_static, "mid": mid,
        "ei_flap": ei_flap, "ei_edge": ei_edge,
        "ei_flap_bd": _interp(bd.z, bd.ei_flap_ec, z_static),
        "ei_edge_bd": _interp(bd.z, bd.ei_edge_ec, z_static),
        "z_mass": sec.z, "mass": sec.mass_dens,
        "mass_bd": _interp(bd.z, bd.mass_dens, sec.z),
        "gj": gj_static, "gj_bd": _interp(bd.z, bd.gj, z_eg),
        "ea": ea_clt, "ea_bd": _interp(bd.z, bd.ea, z_eg),
        # S28: the deck stiffness of the load case the shell applies (full 6x6) and the raw diagonals beside it
        "ei_flap_bd_lc": _interp(lc.z, lc.ei_flap_moment, z_static),
        "ei_edge_bd_lc": _interp(lc.z, lc.ei_edge_moment, z_static),
        "gj_bd_lc": _interp(lc.z, lc.gj_torque, z_eg),
        "ea_bd_lc": _interp(lc.z, lc.ea_strain, z_eg),
        "k44_bd": _interp(lc.z, lc.k44, z_static), "k55_bd": _interp(lc.z, lc.k55, z_static),
        "k66_bd": _interp(lc.z, lc.k66, z_eg), "k33_bd": _interp(lc.z, lc.k33, z_eg),
        "z_eg": z_eg,
    }


_REFERENCES = ("principal", "load_case")


def mid_errors(r, reference="principal"):
    """(mean |rel err|, signed mean rel err) per channel over 0.2-0.85 of the tip z.

    ``reference="principal"`` (default, what every consumer before T48a read): elastic-centre principal EI and raw K66 / K33.
    ``reference="load_case"`` (S28): the deck stiffness of the load case the shell applies (``ei_*_bd_lc``, ``gj_bd_lc``,
    ``ea_bd_lc``).  Mass has one reference.
    """
    if reference not in _REFERENCES:
        raise ValueError(f"reference must be one of {_REFERENCES}, got {reference!r}")
    lc = reference == "load_case"
    out = {}
    for name, (z, a, b) in {
        "edgewise_ei": (r["z"], r["ei_edge"], r["ei_edge_bd_lc" if lc else "ei_edge_bd"]),
        "flapwise_ei": (r["z"], r["ei_flap"], r["ei_flap_bd_lc" if lc else "ei_flap_bd"]),
        "mass": (r["z_mass"], r["mass"], r["mass_bd"]),
        "gj": (r["z"], r["gj"], r["gj_bd_lc" if lc else "gj_bd"]),
        "ea": (r["z"], r["ea"], r["ea_bd_lc" if lc else "ea_bd"]),
    }.items():
        m = r["mid"] if name in ("edgewise_ei", "flapwise_ei") else (z > 0.2 * z.max()) & (z < 0.85 * z.max())
        rel = a[m] / b[m] - 1
        out[name] = (float(np.nanmean(np.abs(rel))), float(np.nanmean(rel)))
    return out


def report_s1(r):
    """Print, per quantity, the mid-span (0.2-0.85) mean of the raw deck K, the load-case deck value and the shell value
    side by side, then the mean |rel err| / signed mean against each reference (S28: nothing hidden behind the asserted one)."""
    mid = r["mid"]
    zz = r["z_eg"]
    mid_eg = (zz > 0.2 * zz.max()) & (zz < 0.85 * zz.max())
    rows = [  # name, raw deck, load-case deck, shell, principal deck, mask
        ("EI_edge  [GNm2] (K44 | 1/Kinv44 | principal)", r["k44_bd"], r["ei_edge_bd_lc"], r["ei_edge"], r["ei_edge_bd"], mid),
        ("EI_flap  [GNm2] (K55 | 1/Kinv55 | principal)", r["k55_bd"], r["ei_flap_bd_lc"], r["ei_flap"], r["ei_flap_bd"], mid),
        ("GJ       [GNm2] (K66 | 1/Kinv66 | raw K66)", r["k66_bd"], r["gj_bd_lc"], r["gj"], r["gj_bd"], mid_eg),
        ("EA       [GN]   (K33 | K33 strain | raw K33)", r["k33_bd"], r["ea_bd_lc"], r["ea"], r["ea_bd"], mid_eg),
    ]
    print("[S1 S28] mid-span 0.2-0.85 means; columns: raw deck | load-case deck | shell | principal/raw deck", flush=True)
    for name, raw, lcd, shell, prin, m in rows:
        print(f"[S1 S28] {name}: {np.nanmean(raw[m])/1e9:9.3f} | {np.nanmean(lcd[m])/1e9:9.3f} | "
              f"{np.nanmean(shell[m])/1e9:9.3f} | {np.nanmean(prin[m])/1e9:9.3f}", flush=True)
    for ref in _REFERENCES:
        e = mid_errors(r, reference=ref)
        print(f"[S1 S28] mean |rel err| / signed mean vs {ref:9s}: "
              + "  ".join(f"{k}={100*v[0]:.2f}/{100*v[1]:+.2f}%" for k, v in e.items()), flush=True)


@pytest.mark.slow
class TestV2S1SectionalProperties:
    @pytest.fixture(scope="class")
    def s1_results(self):
        r = compute_s1_v2()
        report_s1(r)
        return r

    def test_edgewise_ei_matches_beamdyn(self, s1_results):
        """EI_edge mid-span mean |rel err| vs the BeamDyn load-case EI (S28) below 5 %."""
        err = mid_errors(s1_results, reference="load_case")["edgewise_ei"][0]
        assert_residual_below(err, tol=_TOL, kind="code", reference_name=_REF,
                              what="S-1 EI_edge mid-span mean |rel err| (windIO v2 mesh)")

    def test_flapwise_ei_within_band(self, s1_results):
        """EI_flap mid-span mean |rel err| vs the BeamDyn load-case EI (S28) below 5 %."""
        err = mid_errors(s1_results, reference="load_case")["flapwise_ei"][0]
        assert_residual_below(err, tol=_TOL, kind="code", reference_name=_REF,
                              what="S-1 EI_flap mid-span mean |rel err| (windIO v2 mesh)")

    def test_mass_distribution_matches_beamdyn(self, s1_results):
        """Mass per unit length mid-span mean |rel err| vs BeamDyn below 5 %."""
        err = mid_errors(s1_results)["mass"][0]
        assert_residual_below(err, tol=_TOL, kind="code", reference_name=_REF,
                              what="S-1 m(r) mid-span mean |rel err| (windIO v2 mesh)")

    def test_gj_distribution_matches_beamdyn(self, s1_results):
        """GJ(r) mid-span mean |rel err| vs BeamDyn 1/(K^-1)[6,6] (pure torque, S28) below 5 % (static torsion, end-ring wall shear flow)."""
        err = mid_errors(s1_results, reference="load_case")["gj"][0]
        assert_residual_below(err, tol=_TOL, kind="code", reference_name=_REF,
                              what="S-1 GJ(r) mid-span mean |rel err| (windIO v2 mesh)")

    def test_ea_clt_distribution_matches_beamdyn(self, s1_results):
        """EA(r) from the direct CLT section integral, mid-span mean |rel err| vs BeamDyn K33 (uniform strain, S28) below 5 %."""
        err = mid_errors(s1_results, reference="load_case")["ea"][0]
        assert_residual_below(err, tol=_TOL, kind="code", reference_name=_REF,
                              what="S-1 EA(r) CLT mid-span mean |rel err| (windIO v2 mesh)")
