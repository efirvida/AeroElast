"""L5 T99 (logs/l5_twoway/t99/README.md section 4): the verification cases V1-V4 and their closed-form references.

The references are pure numpy (tested without a solver in ``tests/test_l5tw_t99_verify.py``).  ``run_v1`` .. ``run_v4`` build the section with ``l5tw_t99_mesh``, solve it with ``l5tw_t99_solve`` (b3_secfem) and
return ``rows[q] = (value, reference, error)`` with the error relative to the reference, or the absolute error divided by the c-extent W of the case for a centre (README section 4).  Frame: c toward the TE,
h toward the suction side (the T79 frame); every case is placed OFF the origin.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t99_map as MP  # noqa: E402
import l5tw_t99_mesh as MS  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
E_ISO, NU_ISO, RHO_ISO = 210e9, 0.3, 7800.0
ISO = {"kind": "iso", "name": "iso", "E": E_ISO, "nu": NU_ISO, "rho": RHO_ISO}


# ---------------------------------------------------------------------------------------------------- closed forms
def rect_refs(a: float, b: float, E: float, nu: float) -> dict:
    """Isotropic rectangle, ``a`` along c and ``b`` along h.  J: Saint-Venant series J = L w^3 [1/3 - (64 w / (pi^5 L)) sum_{n odd} tanh(n pi L / (2 w)) / n^5], L >= w."""
    G = E / (2 * (1 + nu))
    L, w = max(a, b), min(a, b)
    n = np.arange(1, 400, 2)
    J = L * w**3 * (1.0 / 3.0 - 64.0 * w / (np.pi**5 * L) * np.sum(np.tanh(n * np.pi * L / (2.0 * w)) / n**5))
    return {"A": a * b, "EA": E * a * b, "EI_edge": E * b * a**3 / 12.0, "EI_flap": E * a * b**3 / 12.0, "J": float(J), "GJ": G * float(J), "G": G}


def cowper_rect(nu: float) -> float:
    """Cowper (1966) shear coefficient of a rectangular section, k = 10 (1 + nu) / (12 + 11 nu) (quoted, not opened: informational)."""
    return 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu)


def cowper_tube(m: float, nu: float) -> float:
    """Cowper (1966) shear coefficient of a circular tube, m = Ri / Ro: 6 (1 + nu) (1 + m^2)^2 / [(7 + 6 nu) (1 + m^2)^2 + (20 + 12 nu) m^2] (quoted, not opened: informational)."""
    q = (1.0 + m * m) ** 2
    return 6.0 * (1.0 + nu) * q / ((7.0 + 6.0 * nu) * q + (20.0 + 12.0 * nu) * m * m)


def tube_refs(r_mid: float, t: float, E: float, nu: float) -> dict:
    ro, ri = r_mid + t / 2.0, r_mid - t / 2.0
    G = E / (2 * (1 + nu))
    A = np.pi * (ro**2 - ri**2)
    return {"A": A, "EA": E * A, "EI": E * np.pi * (ro**4 - ri**4) / 4.0, "GJ": G * np.pi * (ro**4 - ri**4) / 2.0, "G": G, "k": cowper_tube(ri / ro, nu)}


def ref_box_single(b, a, t_left, t_right, t_flange):
    """Single-cell rectangular box, mid-line width b (c), height a (h): c of the shear centre from the centre of the mid-line rectangle (closed form of the cut-and-close solution, force along h).
    The same formula as ``tools/tests/test_l5tw_t97_shear_centre.py::ref_box_single`` (pinned to it by ``test_single_cell_box_formula_is_t97s``)."""
    q0_over_k = -a * b * (b + t_flange * a / t_right) / (2.0 * (2.0 * b / t_flange + a / t_right + a / t_left))
    m_over_k = a * b * (2.0 * q0_over_k + t_flange * a * b / 2.0) + a**3 * b * (t_right - t_left) / 24.0
    phi = a**2 * b * t_flange / 2.0 + a**3 * (t_left + t_right) / 12.0
    return m_over_k / phi


def rect_set_moments(rects) -> dict:
    """Exact area, centroid and second moments about the centroid of a set of axis-aligned rectangles ``(c0, h0, c1, h1, weight)`` (a negative weight is a hole)."""
    A = Sc = Sh = Icc0 = Ihh0 = Ich0 = 0.0
    for c0, h0, c1, h1, w in rects:
        a = (c1 - c0) * (h1 - h0)
        cc, hc = 0.5 * (c0 + c1), 0.5 * (h0 + h1)
        A += w * a
        Sc += w * a * cc
        Sh += w * a * hc
        Icc0 += w * ((h1 - h0) * (c1**3 - c0**3) / 3.0)
        Ihh0 += w * ((c1 - c0) * (h1**3 - h0**3) / 3.0)
        Ich0 += w * ((c1**2 - c0**2) * (h1**2 - h0**2) / 4.0)
    c, h = Sc / A, Sh / A
    return {"A": A, "c": c, "h": h, "I_cc": Icc0 - A * c * c, "I_hh": Ihh0 - A * h * h, "I_ch": Ich0 - A * c * h}


def rotate_point(p, deg: float) -> np.ndarray:
    a = np.radians(deg)
    return np.array([np.cos(a) * p[0] - np.sin(a) * p[1], np.sin(a) * p[0] + np.cos(a) * p[1]])


def box_refs(width, height, left, right, top, bottom, center, E: float = E_ISO, nu: float = NU_ISO) -> dict:
    """Single-cell isotropic box of outer ``width`` x ``height`` about ``center`` = (c, h): the thin-wall shear centre (T97's adapter correction: (tl - tr) / 4 + the mid-line closed form, valid for equal flanges
    top = bottom), the exact centroid and second moments of the wall ring, and the Bredt torsion constant of the mid-line."""
    if abs(top - bottom) > 1e-15:
        raise ValueError("the closed form needs equal flanges")
    cx, cy = center
    c_rel = (left - right) / 4.0 + ref_box_single(width - (left + right) / 2.0, height - top, left, right, top)
    ring = rect_set_moments([(-width / 2, -height / 2, width / 2, height / 2, 1.0), (-width / 2 + left, -height / 2 + bottom, width / 2 - right, height / 2 - top, -1.0)])
    bm, hm = width - (left + right) / 2.0, height - top
    G = E / (2 * (1 + nu))
    j_bredt = 4.0 * (bm * hm) ** 2 / (2.0 * bm / top + hm / left + hm / right)
    return {"c_sc": cx + c_rel, "h_sc": cy, "A": ring["A"], "EA": E * ring["A"], "ec_c": cx + ring["c"], "ec_h": cy + ring["h"], "I_cc": ring["I_cc"], "I_hh": ring["I_hh"], "I_ch": ring["I_ch"],
            "EI_edge": E * ring["I_cc"], "EI_flap": E * ring["I_hh"], "GJ_bredt": G * j_bredt}


# ---------------------------------------------------------------------------------------------------- the cases (solver needed)
def _solve(mesh, materials, workdir, solver: str = "secfem"):
    """K -> the quantities, by b3_secfem (``secfem``, degree 2 on the given triangles) or OpenSG (``opensg``, quadratic triangles built from them)."""
    if solver == "secfem":
        import l5tw_t99_solve as SV

        return MP.quantities_from_K(SV.solve_mesh(mesh, materials, workdir)["K"])
    if solver == "opensg":
        import l5tw_t99_opensg as OS

        return MP.quantities_from_K(OS.solve_mesh_opensg(mesh, materials, workdir)["K"])
    raise ValueError(f"unknown solver {solver!r}")


def _rel(v, r):
    return (v - r) / r


def run_v1(level: str, workdir, solver: str = "secfem") -> dict:
    """V1: isotropic rectangle 0.30 (c) x 0.12 (h), centroid at (0.20, -0.10)."""
    a, b, ctr = 0.30, 0.12, (0.20, -0.10)
    m = MS.rectangle_mesh(a, b, ctr, MS.LEVELS[level])
    m.material_names = ["iso"]
    q = _solve(m, {"iso": ISO}, workdir, solver)
    ref = rect_refs(a, b, E_ISO, NU_ISO)
    k = cowper_rect(NU_ISO)
    return {"EA": (q["EA"], ref["EA"], _rel(q["EA"], ref["EA"])), "EI_edge": (q["EI_edge_ec"], ref["EI_edge"], _rel(q["EI_edge_ec"], ref["EI_edge"])),
            "EI_flap": (q["EI_flap_ec"], ref["EI_flap"], _rel(q["EI_flap_ec"], ref["EI_flap"])), "GJ": (q["GJ"], ref["GJ"], _rel(q["GJ"], ref["GJ"])),
            "ec_c": (q["ec_c"], ctr[0], (q["ec_c"] - ctr[0]) / a), "ec_h": (q["ec_h"], ctr[1], (q["ec_h"] - ctr[1]) / a), "c_sc": (q["c_sc"], ctr[0], (q["c_sc"] - ctr[0]) / a),
            "h_sc": (q["h_sc"], ctr[1], (q["h_sc"] - ctr[1]) / a),
            "K11_over_cowper": (q["K11"], k * ref["G"] * ref["A"], _rel(q["K11"], k * ref["G"] * ref["A"])), "K22_over_cowper": (q["K22"], k * ref["G"] * ref["A"], _rel(q["K22"], k * ref["G"] * ref["A"]))}


def run_v2(level: str, workdir, solver: str = "secfem") -> dict:
    """V2: thin circular tube, mid radius 0.5, wall 0.01, centre (0.30, -0.20)."""
    r, t, ctr = 0.5, 0.01, (0.30, -0.20)
    m = MS.tube_mesh(r, t, ctr, MS.LEVELS[level])
    m.material_names = ["iso"]
    q = _solve(m, {"iso": ISO}, workdir, solver)
    ref = tube_refs(r, t, E_ISO, NU_ISO)
    D = 2 * r
    k_ref = ref["k"] * ref["G"] * ref["A"]
    return {"EA": (q["EA"], ref["EA"], _rel(q["EA"], ref["EA"])), "EI_edge": (q["EI_edge_ec"], ref["EI"], _rel(q["EI_edge_ec"], ref["EI"])), "EI_flap": (q["EI_flap_ec"], ref["EI"], _rel(q["EI_flap_ec"], ref["EI"])),
            "GJ": (q["GJ"], ref["GJ"], _rel(q["GJ"], ref["GJ"])), "c_sc": (q["c_sc"], ctr[0], (q["c_sc"] - ctr[0]) / D), "h_sc": (q["h_sc"], ctr[1], (q["h_sc"] - ctr[1]) / D),
            "K11_over_cowper": (q["K11"], k_ref, _rel(q["K11"], k_ref))}


def run_v3(level: str, workdir, rot_deg: float = 0.0, solver: str = "secfem") -> dict:
    """V3: single-cell box, outer 1.0 x 0.5, left wall 0.012, right wall 0.004, flanges 0.008, isotropic, centred at (0.30, 0.10); ``rot_deg`` 0 or 90 exchanges the roles of c and h."""
    if rot_deg not in (0.0, 90.0):
        raise ValueError("rot_deg must be 0 or 90")
    W, H, tl, tr, tf, ctr = 1.0, 0.5, 0.012, 0.004, 0.008, (0.30, 0.10)
    m = MS.box_mesh(W, H, tl, tr, tf, tf, ctr, MS.LEVELS[level])
    m.material_names = ["iso"]
    ref = box_refs(W, H, tl, tr, tf, tf, ctr)
    if rot_deg:
        m = MS.rotate_mesh(m, rot_deg)
        sc = rotate_point([ref["c_sc"], ref["h_sc"]], rot_deg)
        ref = {**ref, "c_sc": sc[0], "h_sc": sc[1]}
    q = _solve(m, {"iso": ISO}, workdir, solver)
    return {"c_sc": (q["c_sc"], ref["c_sc"], (q["c_sc"] - ref["c_sc"]) / W), "h_sc": (q["h_sc"], ref["h_sc"], (q["h_sc"] - ref["h_sc"]) / W), "EA": (q["EA"], ref["EA"], _rel(q["EA"], ref["EA"])),
            **_v3_ei(q, ref)}


def _v3_ei(q, ref):
    """EI about the elastic centre: the principal values (hi = 'edge', lo = 'flap') of the solid against the exact principal values of the ring (symmetric about h = 0: I_ch = 0), in either orientation."""
    hi_ref, lo_ref = max(ref["EI_edge"], ref["EI_flap"]), min(ref["EI_edge"], ref["EI_flap"])
    return {"EI_edge": (q["EI_edge_ec"], hi_ref, _rel(q["EI_edge_ec"], hi_ref)), "EI_flap": (q["EI_flap_ec"], lo_ref, _rel(q["EI_flap_ec"], lo_ref))}


V4_STACKS = {  # outer -> inner, (yaml material name, thickness)
    "top": [("CarbonUD", 0.004), ("glass_uni", 0.003)],
    "bottom": [("glass_uni", 0.004), ("CarbonUD", 0.002)],
    "left": [("glass_triax", 0.004)],
    "right": [("glass_triax", 0.003)],
    "web": [("glass_triax", 0.004)],
}


def v4_reference(width: float = 2.0, height: float = 1.0, web_c: float = 0.3, stacks: dict | None = None) -> dict:
    """The thin-wall tool of T97 on the V4 section (box centred on the origin): c_sc, h_sc, EA, the principal bending values about the elastic centre, GJ (T79 Bredt + the walls' own term)."""
    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y
    import l5tw_t97_shear_centre as SC

    st = stacks or V4_STACKS
    mats = Y.load(YAML).mats
    o = S.Outline.rectangle(width, height, 6000)

    def stack_of(p):
        if p[0] > width / 2 - 1e-9:
            name = "right"
        elif p[0] < -width / 2 + 1e-9:
            name = "left"
        else:
            name = "top" if p[1] > 0 else "bottom"
        return [(mats[n], t) for n, t in st[name]]

    web = S.Web(a=(web_c, height / 2), b=(web_c, -height / 2), plies=[(mats[n], t) for n, t in st["web"]])
    res = S.integrate(o, [stack_of(p) for p in o.P], [web])
    sol = SC.solve(SC.network_from_section(o, res, [web]))
    lam = np.linalg.eigvalsh(np.asarray(sol.B))
    gj = S.torsion(o, res, [web]).gj
    return {"c_sc": sol.c_sc, "h_sc": sol.h_sc, "ec_c": float(sol.ec[0]), "ec_h": float(sol.ec[1]), "EA": float(sol.EA), "EI_lo": float(lam[0]), "EI_hi": float(lam[1]), "GJ": float(gj)}


def run_v4(level: str, workdir, solver: str = "secfem") -> dict:
    """V4: two-cell composite box, outer 2.0 x 1.0 about (0.10, -0.05), web at 0.30 from the box centre, the yaml's own 3D materials in 0-degree stacks of ``V4_STACKS``; reference = T97's thin-wall tool."""
    W, H, web_c, ctr = 2.0, 1.0, 0.3, (0.10, -0.05)
    mats = MS.yaml_materials(YAML)
    names = sorted({n for s in V4_STACKS.values() for n, _ in s})
    idx = {n: i for i, n in enumerate(names)}
    conv = lambda s: [(idx[n], t) for n, t in s]  # noqa: E731
    m = MS.two_cell_box_mesh(W, H, web_c, V4_STACKS["web"][0][1], conv(V4_STACKS["left"]), conv(V4_STACKS["right"]), conv(V4_STACKS["top"]), conv(V4_STACKS["bottom"]), ctr, MS.LEVELS[level],
                             web_mat=idx[V4_STACKS["web"][0][0]])
    m.material_names = list(names)
    q = _solve(m, mats, workdir, solver)
    ref = v4_reference(W, H, web_c)
    return {"c_sc": (q["c_sc"], ref["c_sc"] + ctr[0], (q["c_sc"] - ref["c_sc"] - ctr[0]) / W), "h_sc": (q["h_sc"], ref["h_sc"] + ctr[1], (q["h_sc"] - ref["h_sc"] - ctr[1]) / W),
            "EA": (q["EA"], ref["EA"], _rel(q["EA"], ref["EA"])), "EI_edge": (q["EI_edge_ec"], ref["EI_hi"], _rel(q["EI_edge_ec"], ref["EI_hi"])),
            "EI_flap": (q["EI_flap_ec"], ref["EI_lo"], _rel(q["EI_flap_ec"], ref["EI_lo"])), "GJ": (q["GJ"], ref["GJ"], _rel(q["GJ"], ref["GJ"])),
            "ec_c": (q["ec_c"], ref["ec_c"] + ctr[0], (q["ec_c"] - ref["ec_c"] - ctr[0]) / W), "ec_h": (q["ec_h"], ref["ec_h"] + ctr[1], (q["ec_h"] - ref["ec_h"] - ctr[1]) / W)}
