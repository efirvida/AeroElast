"""Prismatic closed thin-walled composite tubes built with the v2 blade's own laminate/inset machinery (T48c, S30).

What is reused from the v2 blade (nothing is re-implemented):

* the laminate assembly: ``tests.support.v2_blade.mesh_from_raw`` (``build_rust_properties`` on a numad-style dict,
  one ``SEC{i}`` element set per distinct layup, RCM renumbering, ``RootNodes`` from the eta rows);
* the OML -> mid-surface node inset: ``v2_blade._inset`` (area-weighted skin normal, area-weighted per-element
  ``midplane_offset_m``), through ``mesh_from_raw(raw, "mid")``;
* the S-1 extractors: ``tests.support.v2_sectional`` (``ring_ids_for_v2_mesh``, ``ea_gj_from_static_response_v2``,
  ``V2SectionalExtractor.ei_from_static_response(frame="tangent")``).

Only the raw arrays are synthetic: a structured quad tube whose nodes sit on the OML (circle of radius ``R_o``), with
windIO-style stacks (ply list from the OML inward, ``MappedStack`` semantics: layers sorted by increasing element
normal, i.e. INNER ply first, ``midplane_offset_m = -h/2``).  The element normal is the outward normal (node order
``(i,j) (i+1,j) (i+1,j+1) (i,j+1)``: theta-hat x z-hat = r-hat).

Closed form (independent reference, ``closed_form_tube``), circular OML radius ``R_o``, arcs ``k`` of angular extent
``[t0_k, t1_k]`` with a uniform laminate of thickness ``h_k`` stacked inward (``R_i = R_o - h_k``, ``r_m = R_o - h_k/2``):

* membrane compliance ``a = A^-1`` (3x3, CLT ``A = sum Qbar_p h_p``; Jones, *Mechanics of Composite Materials* 2nd ed.,
  Sec. 4.3; Reddy, *Mechanics of Laminated Composite Plates and Shells* 2nd ed., Sec. 3.3).  The wall of a beam has
  ``N_y = 0`` (free hoop) and ``N_xy = 0`` under axial force and bending (an axisymmetric/linear-in-y state carries no
  shear flow), so the axial membrane stiffness is ``E' = 1/a11 = A11 - [A12 A16] [[A22 A26],[A26 A66]]^-1 [A12 A16]^T``
  -- the full membrane-compliance form, which differs from ``A11 - A12^2/A22`` whenever ``A16, A26 != 0``.  The wall
  carries ``q = T/(2 A_m)`` and no axial resultant under a pure torque, so its shear compliance is ``a66``.
* ``EA = sum_k E'_k r_mk dtheta_k``;
* ``EI_xx = sum_k (E'_k/h_k) INT INT (r sin(t) - y_c)^2 r dr dt`` (smeared modulus ``E'/h`` over the real annular sector
  ``[R_i, R_o]``, so the thick-wall terms and the radial offset of the arcs of different thickness are exact; ``EI_yy``
  with ``cos``); ``y_c = sum E_s INT INT r sin(t) r dr dt / EA`` is the neutral axis (the "Steiner" term of
  arcs of different thickness lives here);
* ``GJ = 4 A_m^2 / sum_k a66_k r_mk dtheta_k`` (Bredt), ``A_m = 1/2 sum_k r_mk^2 dtheta_k``.

Neglected terms (``thin_wall_bound``): the ply-layout terms of the bending of the wall, ``2 B11/(r_m A11)`` (ply
offset coupling) and ``|D11 - A11 h^2/12|/(r_m^2 A11)`` (ply D versus the smeared plate), and ``(h/r_m)^2`` for
axial/torsion; the radial step walls ``2 dh / (2 pi r_m)`` that the Bredt mid-line ignores for a wall of variable thickness.
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import numpy as np

# --------------------------------------------------------------------------- materials (windIO format)
#: windIO ``G = [G12, G13, G23]``, ``nu = [nu12, nu13, nu23]`` (as in the official IEA-15 yaml); ``glass_uni`` and
#: ``glass_biax`` carry the yaml numbers, ``soft_foam`` is E_core / E_biax = 1e-3.
MATERIALS = {
    "glass_uni": {"E": [44.6e9, 17.0e9, 16.7e9], "nu": [0.262, 0.35, 0.264], "G": [3.27e9, 3.48e9, 3.5e9], "rho": 1940.0},
    "glass_biax": {"E": [11.1e9, 11.1e9, 16.7e9], "nu": [0.5, 0.0, 0.066], "G": [13.53e9, 3.49e9, 3.49e9], "rho": 1940.0},
    "soft_foam": {"E": 11.1e6, "nu": 0.3, "G": None, "rho": 130.0},
}


def _ply_constants(name: str):
    m = MATERIALS[name]
    if np.ndim(m["E"]):
        return float(m["E"][0]), float(m["E"][1]), float(m["nu"][0]), float(m["G"][0])
    e, nu = float(m["E"]), float(m["nu"])
    return e, e, nu, e / (2 * (1 + nu))


def abd(layup_bottom_up) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """CLT ``(A, B, D)`` of ``[(material, thickness, angle_deg), ...]`` listed from the INNER ply outward (z from -h/2)."""
    h = sum(t for _, t, _ in layup_bottom_up)
    a, b, d = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    z0 = -h / 2
    for name, t, ang in layup_bottom_up:
        e1, e2, nu12, g12 = _ply_constants(name)
        s = np.array([[1 / e1, -nu12 / e1, 0], [-nu12 / e1, 1 / e2, 0], [0, 0, 1 / g12]])  # engineering shear strain
        q = np.linalg.inv(s)
        th = np.deg2rad(ang)
        c, sn = np.cos(th), np.sin(th)
        t_inv = np.array([[c * c, sn * sn, -2 * c * sn], [sn * sn, c * c, 2 * c * sn], [c * sn, -c * sn, c * c - sn * sn]])
        t_eps = np.array([[c * c, sn * sn, c * sn], [sn * sn, c * c, -c * sn], [-2 * c * sn, 2 * c * sn, c * c - sn * sn]])
        qbar = t_inv @ q @ t_eps  # Qbar = T^-1 Q R T R^-1 with engineering shear (Jones 2.84)
        z1 = z0 + t
        a += qbar * t
        b += qbar * (z1**2 - z0**2) / 2
        d += qbar * (z1**3 - z0**3) / 3
        z0 = z1
    return a, b, d


# --------------------------------------------------------------------------- arcs and the closed form
@dataclass(frozen=True)
class Arc:
    """An angular sector ``[theta0, theta1]`` [deg] with one laminate; ``stack`` is windIO-style (OML inward)."""
    theta0: float
    theta1: float
    stack: tuple  # ((material, thickness, angle_deg), ...) first ply at the OML

    @property
    def h(self) -> float:
        return float(sum(t for _, t, _ in self.stack))

    @property
    def bottom_up(self) -> list:
        """Mesh order (``MappedStack``: increasing element normal z, i.e. inner ply first, normal outward)."""
        return [[m, round(float(t), 14), float(a)] for m, t, a in reversed(self.stack)]


def _mid_extension(arc: Arc):
    a, b, d = abd(arc.bottom_up)
    comp = np.linalg.inv(a)
    return a, b, d, comp


def closed_form_tube(arcs, r_o: float) -> dict:
    """EA, EI about x (``ei_flap``: y-bending) and y (``ei_edge``), GJ and the neutral axis; formulas in the module doc."""
    ea = 0.0
    sy = sx = 0.0  # first moments of E_s over the annular sectors
    pieces = []
    for arc in arcs:
        _, _, _, comp = _mid_extension(arc)
        e_eff, a66 = 1.0 / comp[0, 0], comp[2, 2]
        h, r_i = arc.h, r_o - arc.h
        t0, t1 = np.deg2rad(arc.theta0), np.deg2rad(arc.theta1)
        e_s = e_eff / h
        ea += e_s * (t1 - t0) * (r_o**2 - r_i**2) / 2
        sy += e_s * (r_o**3 - r_i**3) / 3 * (np.cos(t0) - np.cos(t1))
        sx += e_s * (r_o**3 - r_i**3) / 3 * (np.sin(t1) - np.sin(t0))
        pieces.append((e_s, r_i, t0, t1, a66, r_o - h / 2))
    yc, xc = sy / ea, sx / ea
    ei_xx = ei_yy = 0.0
    area_m = perim_a66 = 0.0
    for e_s, r_i, t0, t1, a66, r_m in pieces:
        dt = t1 - t0
        i_sin2 = dt / 2 - (np.sin(2 * t1) - np.sin(2 * t0)) / 4
        i_cos2 = dt / 2 + (np.sin(2 * t1) - np.sin(2 * t0)) / 4
        r4, r3, r2 = (r_o**4 - r_i**4) / 4, (r_o**3 - r_i**3) / 3, (r_o**2 - r_i**2) / 2
        s1, c1 = np.cos(t0) - np.cos(t1), np.sin(t1) - np.sin(t0)
        ei_xx += e_s * (r4 * i_sin2 - 2 * yc * r3 * s1 + yc**2 * r2 * dt)
        ei_yy += e_s * (r4 * i_cos2 - 2 * xc * r3 * c1 + xc**2 * r2 * dt)
        area_m += 0.5 * r_m**2 * dt
        perim_a66 += a66 * r_m * dt
    return {"ea": ea, "ei_flap": ei_xx, "ei_edge": ei_yy, "gj": 4 * area_m**2 / perim_a66, "xc": xc, "yc": yc}


def _condensed(a, b, d):
    """Axial extension/bending coefficients with ``N_y = N_xy = 0`` and ``kappa_y = kappa_xy = 0`` (tube wall).

    ``A~ = A11 - A1j Ajj^-1 Aj1`` (= 1/a11 only when the bending rows are not condensed), ``B~ = B11 - A1j Ajj^-1 Bj1``,
    ``D~ = D11 - B1j Ajj^-1 Bj1`` with ``j`` in (y, xy).
    """
    inv = np.linalg.inv(a[1:, 1:])
    return (a[0, 0] - a[0, 1:] @ inv @ a[1:, 0], b[0, 0] - a[0, 1:] @ inv @ b[1:, 0], d[0, 0] - b[0, 1:] @ inv @ b[1:, 0])


def ea_at_point(cf: dict, point_xy) -> float:
    """Axial stiffness of the load case "pure axial force at ``point_xy``, strain read at the same point".

    The S-1 EA(response) loads the tip nodes with equal forces (resultant at the node centroid ``P``) and reads the mean
    axial displacement of each station's nodes (the displacement at ``P``): with the neutral axis ``C`` away from ``P``
    the force also bends, ``eps(P) = F (1/EA + (y_P-y_C)^2/EI_xx + (x_P-x_C)^2/EI_yy)``, so ``F/eps(P)`` is below the
    neutral-axis ``EA`` (equal to it for a section symmetric about both axes).  Beam theory, no FE input but ``P``.
    """
    x, y = point_xy
    return 1.0 / (1.0 / cf["ea"] + (y - cf["yc"]) ** 2 / cf["ei_flap"] + (x - cf["xc"]) ** 2 / cf["ei_edge"])


def thin_wall_bound(arcs, r_o: float) -> dict:
    """A-priori relative bound of the neglected thin-wall terms (module doc), per quantity.

    ``ei``: ``2|B~|/(r_m A~) + |D~ - A~ h^2/12|/(r_m^2 A~)`` (worst arc; ``_condensed`` coefficients of the raw ABD, the
    ply-layout coupling of the wall bending that the smeared annular sector does not see); ``ea``: ``(h/r_m)^2``;
    ``gj``: ``(h/r_m)^2`` plus, for a wall of variable thickness, the radial step walls the Bredt mid-line ignores,
    ``n_steps * dh / (2 pi r_m)`` (two steps around a closed ring).  Computed from the laminate alone, before any FE run.
    """
    ei = ea = 0.0
    for arc in arcs:
        a, b, d, _ = _mid_extension(arc)
        a_t, b_t, d_t = _condensed(a, b, d)
        r_m = r_o - arc.h / 2
        ei = max(ei, 2 * abs(b_t) / (r_m * a_t) + abs(d_t - a_t * arc.h**2 / 12) / (r_m**2 * a_t))
        ea = max(ea, (arc.h / r_m) ** 2)
    hs = [arc.h for arc in arcs]
    gj = ea + (0.0 if max(hs) - min(hs) < 1e-12 else 2 * (max(hs) - min(hs)) / (2 * np.pi * (r_o - max(hs) / 2)))
    return {"ei": ei, "ea": ea, "gj": gj}


# --------------------------------------------------------------------------- the raw arrays and the mesh
def tube_raw(arcs, r_o: float, length: float, n_circ: int, tag: str = "tube", aspect: float = 1.0) -> dict:
    """Raw v2-blade arrays (``v2_blade.mesh_from_raw`` input) of a prismatic tube; nodes on the OML.

    ``n_circ`` elements around (arc boundaries must fall on node angles), ``n_z`` rows chosen for unit aspect at the
    OML (``dz ~ 2 pi r_o / n_circ``).
    """
    from tests.support import v2_blade as vb

    n_z = max(4, int(round(length / (aspect * 2 * np.pi * r_o / n_circ))))
    th = 2 * np.pi * np.arange(n_circ) / n_circ
    z = np.linspace(0.0, length, n_z + 1)
    nodes = np.array([[r_o * np.cos(t), r_o * np.sin(t), zz] for zz in z for t in th])
    nid = lambda i, j: (i % n_circ) + n_circ * j  # noqa: E731
    elements, layup_id, normals, offsets, params = [], [], [], [], []
    layups, bounds = [], np.array([[a.theta0, a.theta1] for a in arcs], float)
    for arc in arcs:
        layups.append([list(p) for p in arc.bottom_up])
    for j in range(n_z):
        for i in range(n_circ):
            tm = np.degrees((th[i] + np.pi / n_circ)) % 360.0
            k = [m for m, (t0, t1) in enumerate(bounds) if t0 <= tm < t1 or t0 <= tm + 360.0 < t1]
            if len(k) != 1:
                raise ValueError(f"element angle {tm} deg falls in {len(k)} arcs")
            elements.append([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)])
            layup_id.append(k[0])
            tmr = np.deg2rad(tm)
            normals.append([np.cos(tmr), np.sin(tmr), 0.0])
            offsets.append(-arcs[k[0]].h / 2)
            params.append([[z[j] / length, 0], [z[j] / length, 1], [z[j + 1] / length, 1], [z[j + 1] / length, 0]])
    elements = np.array(elements, dtype=np.int64)
    if sorted(set(layup_id)) != list(range(len(arcs))):
        raise ValueError("an arc has no element (refine the mesh or fix the arc boundaries)")
    mats = {}
    for arc in arcs:
        for m, _, _ in arc.stack:
            mat = MATERIALS[m]
            mats[m] = {"E": mat["E"], "nu": mat["nu"], "G": mat["G"], "rho": mat["rho"]}
    tables = {"layups": layups, "materials": mats, "surfaces": ["skin"]}
    return {
        "nodes": nodes, "elements": elements, "surfaces": np.array(["skin"] * len(elements)),
        "params": np.array(params, float), "layup_id": np.array(layup_id, dtype=np.int64),
        "normals": np.array(normals, float), "offsets": np.array(offsets, float),
        "areas": vb._element_areas(nodes, elements),
        "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
        "key": f"{tag}-R{r_o}-L{length}-N{n_circ}-AR{aspect}",
    }


def build_tube(arcs, r_o: float, length: float, n_circ: int, tag: str = "tube", aspect: float = 1.0,
               skin_reference: str = "mid"):
    """``(mesh, props)`` through the blade's ``mesh_from_raw`` (skin reference ``"mid"`` = the production inset)."""
    from tests.support import v2_blade as vb

    raw = tube_raw(arcs, r_o, length, n_circ, tag + "-" + skin_reference, aspect)
    vb._MEMO[raw["key"]] = raw  # the S-1 ring recovery reads the raw arrays of a mesh through the process memo
    mesh, props = vb.mesh_from_raw(raw, skin_reference)
    mesh.v2_info.update({"element_size": float("nan")})
    return mesh, props


def extract_tube(mesh, props, length: float, window=(0.35, 0.65)) -> dict:
    """S-1 extraction on the tube: window means of EA(response), EA(CLT), GJ, EI_flap, EI_edge (+ spread over the window)."""
    from tests.support.v2_sectional import (
        V2SectionalExtractor,
        ea_gj_from_static_response_v2,
        ring_ids_for_v2_mesh,
    )

    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    z_ei, ei_flap, ei_edge = ext.ei_from_static_response(props, frame="tangent", stations=None, fit_nodes="all")
    z_eg, ea_resp, gj, ea_clt = ea_gj_from_static_response_v2(
        mesh, props, numad_data=mesh.numad_mesh_data, stations=None, ring_ids=ring, fit_nodes="all")
    out = {"centroid_xy": tuple(float(c) for c in np.asarray(mesh.coords_array)[
        (np.asarray(mesh.coords_array)[:, 2] > window[0] * length) & (np.asarray(mesh.coords_array)[:, 2] < window[1] * length)
    ][:, :2].mean(axis=0))}
    for name, z, v in (("ei_flap", z_ei, ei_flap), ("ei_edge", z_ei, ei_edge), ("ea", z_eg, ea_resp),
                       ("ea_clt", z_eg, ea_clt), ("gj", z_eg, gj)):
        m = (z > window[0] * length) & (z < window[1] * length)
        out[name] = (float(np.nanmean(v[m])), float(np.nanmax(v[m]) - np.nanmin(v[m])) / float(np.nanmean(v[m])))
    return out
