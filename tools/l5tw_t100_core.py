"""L5 two-way T100 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t100/README.md``): where is the shear centre of the shell, and why does the same strip resultant applied
through the web or through the skin change the twist?

Building blocks, none of which edits the mesher, the shell element or a stored product:

* ``constant_section_source``: a windIO v2 source with every grid of the blade replaced by its value at one station (the mesher's own interpolation kinds), so that the mesher itself
  builds a straight, untwisted prism of that station (T-a);
* ``axes_from_twist`` / ``reference_xy``: the chord (toward the TE) and suction axes of the mesher's frame and the reference-axis point of the prism, from the same formulas as
  ``geometry.py::_build_windio2_frames`` / ``_build_windio2_surface``;
* ``rigid_body_transform``: the tip (or one ring) as a rigid BODY (six master dofs; unlike ``l5tw_t98_core``, whose ring is rigid in plane with free warping), the exact elimination
  ``K_B = T^t K T`` reused from ``l5tw_t98_core.reduce_system``; ``wrench_at_master``: a point force as a wrench on the master;
* ``thin_wall_prism`` + ``sweep_prism``: the procedure of T-a on any prismatic thin-walled section built with the SAME shell element (``MeshAssembler``, isotropic ``ShellProperty``): a
  cantilever with a rigid tip section, a transverse tip force swept over positions in the section, the twist RATE read in the middle of the span; the position of zero twist rate is the
  shear centre and the slope of the rate against the position is ``F / GJ``;
* small pure helpers: ``fit_sweep``, ``slope_over``, ``strip_wrench``.
"""

from __future__ import annotations

import copy

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.interpolate import PchipInterpolator

PCHIP_FIELDS = ("chord", "twist", "rthick", "section_offset_y")


# ---------------------------------------------------------------------------------------------------------------
# the constant-section source
# ---------------------------------------------------------------------------------------------------------------
def constant_section_source(src: dict, eta0: float, length: float, chord_slope: float | None = None, rthick_slope: float | None = None, twist_slope: float | None = None,
                            offset_slope: float | None = None) -> dict:
    """A deep copy of the windIO v2 source whose blade is the section at ``eta0`` extruded over ``length`` metres.

    Every ``{grid, values}`` under ``components.blade`` becomes ``{grid: [0, 1], values: [v, v]}``, ``v`` the value at ``eta0``: PCHIP for the reference axis (x, y), ``chord``, ``twist``,
    ``rthick`` and ``section_offset_y`` (the kinds ``geometry.py`` evaluates), linear for every other grid (the topology evaluates layer, anchor and web curves linearly on their native
    grids: ``windio2_topology.BoundaryCurve.at``, ``windio2_laminate.NativeField.at``).  The reference-axis z grid becomes ``[0, length]``.  The airfoil of a windIO v2 station is a
    function of ``rthick`` only (``geometry.py::_build_windio2_surface``), so a constant ``rthick`` is a constant airfoil.

    ``chord_slope`` (m / m): the chord instead varies linearly along the prism, ``c(z) = c0 + s (z - length / 2)`` (the section at the middle is the station's), every other grid
    constant: the taper of the blade without its twist, prebend or layup variation.  ``rthick_slope`` (1 / m) likewise for the relative thickness (the airfoil is a loft in ``rthick``): with both,
    the section thickness follows the blade's ``d(chord x rthick) / dz``.  ``twist_slope`` (deg / m) and ``offset_slope`` (m / m, the section offset ``section_offset_y``, which keeps the reference axis
    at a fixed fraction of the chord when it follows the chord) likewise.
    """
    out = copy.deepcopy(src)

    def walk(node, path):
        if isinstance(node, dict):
            if "grid" in node and "values" in node:
                grid, values = np.asarray(node["grid"], float), np.asarray(node["values"], float)
                if path[-2:] == ["reference_axis", "z"]:
                    return {"grid": [0.0, 1.0], "values": [0.0, float(length)]}
                pchip = (len(path) >= 2 and path[-2] == "reference_axis") or (path[-1] in PCHIP_FIELDS and "outer_shape" in path)
                v = float(PchipInterpolator(grid, values)(eta0)) if pchip else float(np.interp(eta0, grid, values))
                for field, slope in (("chord", chord_slope), ("rthick", rthick_slope), ("twist", twist_slope), ("section_offset_y", offset_slope)):
                    if slope is not None and path[-1] == field and "outer_shape" in path:
                        return {"grid": [0.0, 1.0], "values": [v - slope * length / 2.0, v + slope * length / 2.0]}
                return {"grid": [0.0, 1.0], "values": [v, v]}
            return {k: walk(v, [*path, k]) for k, v in node.items()}
        if isinstance(node, list):
            return [walk(v, [*path, str(v.get("name", i)) if isinstance(v, dict) else str(i)]) for i, v in enumerate(node)]
        return node

    out["components"]["blade"] = walk(src["components"]["blade"], ["blade"])
    return out


def axes_from_twist(twist_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """``(c_hat, h_hat)`` of the mesher's frame of a straight blade at ``twist_deg`` (deg): chord toward the trailing edge and the suction side, as 3-vectors.

    ``geometry.py::_build_windio2_frames``: ``Rz(angle)`` with ``angle = -twist`` (the zero-twist correction is 0 for a straight axis) then ``to_numad`` ``(x, y) -> (-y, x)``;
    local x is the suction coordinate and local y the chord coordinate (``update_oml_geometry``).
    """
    a = -np.radians(twist_deg)
    ca, sa = np.cos(a), np.sin(a)
    c_local, h_local = np.array([-sa, ca]), np.array([ca, sa])  # Rz(a) applied to e_y (chord) and e_x (suction)
    to = lambda v: np.array([-v[1], v[0], 0.0])  # noqa: E731
    return to(c_local), to(h_local)


def reference_xy(src: dict) -> np.ndarray:
    """The reference-axis point of a constant-section source in the mesher's frame: windIO ``(x, y)`` -> NuMAD ``(-y, x)`` (``to_numad``)."""
    axis = src["components"]["blade"]["reference_axis"]
    return np.array([-float(axis["y"]["values"][0]), float(axis["x"]["values"][0])])


# ---------------------------------------------------------------------------------------------------------------
# rigid-body ring and the wrench
# ---------------------------------------------------------------------------------------------------------------
def rigid_body_transform(coords, nodes, master: int, n_dof: int, dpn: int = 6) -> tuple[sp.csr_matrix, np.ndarray]:
    """``(T, active)``: the nodes ``nodes`` move as ONE rigid body whose six unknowns are the dofs of the node ``nodes[master]``.

    ``u_i = u_m + theta_m x (X_i - X_m)``, ``theta_i = theta_m``; every other dof maps to itself.  An exact elimination (use ``l5tw_t98_core.reduce_system``).
    """
    if dpn != 6:
        raise ValueError("six dofs per node")
    X = np.asarray(coords, float)
    nodes = np.asarray(nodes, dtype=np.intp)
    m = int(nodes[master])
    slaves = nodes[nodes != m]
    d = X[slaves] - X[m]
    base_s, base_m = dpn * slaves, dpn * m
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(np.atleast_1d(r))
        cols.append(np.atleast_1d(c))
        vals.append(np.atleast_1d(np.asarray(v, float)))

    for c in range(3):
        add(base_s + c, np.full(len(slaves), base_m + c), np.ones(len(slaves)))  # u_i = u_m + ...
        add(base_s + 3 + c, np.full(len(slaves), base_m + 3 + c), np.ones(len(slaves)))  # theta_i = theta_m
    # (theta x d)_x = theta_y d_z - theta_z d_y ; _y = theta_z d_x - theta_x d_z ; _z = theta_x d_y - theta_y d_x
    for r_c, (c1, s1, c2, s2) in enumerate([(4, +1, 5, -1), (5, +1, 3, -1), (3, +1, 4, -1)]):
        a1, a2 = {0: (2, 1), 1: (0, 2), 2: (1, 0)}[r_c]
        add(base_s + r_c, np.full(len(slaves), base_m + c1), s1 * d[:, a1])
        add(base_s + r_c, np.full(len(slaves), base_m + c2), s2 * d[:, a2])
    is_slave = np.zeros(len(X), bool)
    is_slave[slaves] = True
    keep = np.flatnonzero(~np.repeat(is_slave, dpn))
    add(keep, keep, np.ones(len(keep)))
    T = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_dof, n_dof)).tocsr()
    T.sum_duplicates()
    T.eliminate_zeros()
    active = np.ones(n_dof, bool)
    active[(base_s[:, None] + np.arange(6)[None, :]).ravel()] = False
    return T, active


def wrench_at_master(force, point, master_xyz) -> tuple[np.ndarray, np.ndarray]:
    """A point force ``force`` at ``point`` as the wrench on the master at ``master_xyz``: ``(force, (point - master) x force)``."""
    F = np.asarray(force, float)
    return F, np.cross(np.asarray(point, float) - np.asarray(master_xyz, float), F)


def strip_wrench(X, f, r0) -> tuple[np.ndarray, np.ndarray]:
    """Net force and moment about ``r0`` of the nodal forces ``f`` at ``X`` (all three components)."""
    X, f = np.asarray(X, float), np.asarray(f, float)
    return f.sum(axis=0), np.cross(X - np.asarray(r0, float), f).sum(axis=0)


# ---------------------------------------------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------------------------------------------
def fit_sweep(p, rate) -> dict:
    """Least-squares line ``rate = slope (p - p0)``: ``p0`` the zero, ``slope``, ``intercept`` and the largest residual."""
    p, rate = np.asarray(p, float), np.asarray(rate, float)
    slope, intercept = np.polyfit(p, rate, 1)
    res = rate - (slope * p + intercept)
    return {"p0": float(-intercept / slope), "slope": float(slope), "intercept": float(intercept), "max_residual": float(np.abs(res).max())}


def slope_over(z, y, z0: float, z1: float) -> float:
    """Least-squares slope of ``y(z)`` over ``z0 <= z <= z1``."""
    z, y = np.asarray(z, float), np.asarray(y, float)
    m = (z >= z0) & (z <= z1)
    if m.sum() < 3:
        raise ValueError(f"only {int(m.sum())} points in [{z0}, {z1}]")
    return float(np.polyfit(z[m], y[m], 1)[0])


# ---------------------------------------------------------------------------------------------------------------
# prisms
# ---------------------------------------------------------------------------------------------------------------
def thin_wall_prism(corners, thickness, n_per_wall: int, length: float, n_z: int, E: float, nu: float, span_direction=(0.0, 0.0, 1.0)) -> dict:
    """A prismatic closed thin-walled shell of the section whose mid-line is the polygon ``corners`` (M, 2), wall ``i`` from vertex ``i`` to ``i + 1`` with thickness ``thickness[i]``.

    Each wall is cut into ``n_per_wall`` elements; ``n_z`` element rows along z; the SAME element, assembler and property class as the blade (``MeshAssembler``, ``ShellProperty``).
    Returns the mesh, the assembler, node coordinates ``X`` in assembler order, the node index arrays of the rings (``rings[j]`` at ``z = j L / n_z``) and ``K`` (csr).
    """
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    corners = np.asarray(corners, float)
    m = len(corners)
    if len(thickness) != m:
        raise ValueError("one thickness per wall")
    pts = []
    for i in range(m):
        a, b = corners[i], corners[(i + 1) % m]
        for k in range(n_per_wall):
            pts.append(a + (b - a) * k / n_per_wall)
    n_ring = len(pts)
    wall_of = np.repeat(np.arange(m), n_per_wall)
    mesh = MeshModel()
    nodes = {}
    for j in range(n_z + 1):
        for i, p in enumerate(pts):
            nodes[i, j] = Node([p[0], p[1], length * j / n_z], geometric_node=False)
            mesh.add_node(nodes[i, j])
    sets: dict[float, set] = {}
    for j in range(n_z):
        for i in range(n_ring):
            i2 = (i + 1) % n_ring
            e = MeshElement(nodes=[nodes[i, j], nodes[i2, j], nodes[i2, j + 1], nodes[i, j + 1]], element_type=ElementType.quad)
            mesh.add_element(e)
            sets.setdefault(float(thickness[wall_of[i]]), set()).add(e)
    material = IsotropicMaterial(name="mat", E=E, nu=nu, rho=2700.0)
    props = {}
    for t, els in sets.items():
        name = f"T{t:.6g}"
        mesh.add_element_set(ElementSet(name, els))
        props[name] = ShellProperty(material, t)
    asm = MeshAssembler(mesh=mesh, model={"elements": {"span_direction": list(span_direction), "element_family": ElementFamily.SHELL, "properties": props}})
    X = np.zeros((len(asm.nodes), 3))
    ids = np.zeros((n_ring, n_z + 1), dtype=int)
    for (i, j), nd in nodes.items():
        idx = asm.node_id_to_index[nd.id]
        X[idx] = nd.coords
        ids[i, j] = idx
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()
    return {"mesh": mesh, "asm": asm, "X": X, "rings": [ids[:, j] for j in range(n_z + 1)], "K": K, "length": float(length), "E": E, "nu": nu, "G": E / (2.0 * (1.0 + nu))}


def scipy_solver(K, free):
    """Factor ``K[free, free]`` once (``splu``); returns ``solve(f_full) -> u_full``."""
    free = np.asarray(free, dtype=np.int64)
    lu = spla.splu(sp.csr_matrix(K)[free][:, free].tocsc())
    n = K.shape[0]

    def solve(f):
        u = np.zeros(n)
        u[free] = lu.solve(np.asarray(f, float)[free])
        return u

    return solve


def slab_rotations(X, U, rings, group: int = 3, masks: dict | None = None) -> dict:
    """``{name: (z, w_z)}``: the rigid-slab rotation ``w_z`` [rad] of every group of ``group`` consecutive rings, over the node sets ``masks`` (default: all nodes).

    The rigid fit is ``l5tw_t5d_core.rigid_slab_fit`` (6 parameters, exact for any small rigid motion).
    """
    import l5tw_t5d_core as C5

    out = {}
    for name, mask in (masks or {"all": np.ones(len(X), bool)}).items():
        z, w = [], []
        for j in range(0, len(rings) - group + 1):
            idx = np.concatenate(rings[j:j + group])
            idx = idx[mask[idx]]
            if len(idx) < 8:
                continue
            _t, om = C5.rigid_slab_fit(X[idx], U[idx], X[idx].mean(axis=0))
            z.append(float(X[idx, 2].mean()))
            w.append(float(om[2]))
        out[name] = (np.array(z), np.array(w))
    return out


def extrapolate_to_zero_lever(p0_a: float, lever_a: float, p0_b: float, lever_b: float) -> dict:
    """The zero-twist-rate position of two windows at the levers ``lever_a``, ``lever_b`` (distance of the window from the load): the straight line through them evaluated at lever 0.

    ``p0(lever) = e - kappa lever``: ``e`` (``p0_lever0``) is the shear centre under a pure shear force (no bending moment at the section), ``kappa`` the bending-torsion coupling
    expressed as a zero-position shift per metre of lever.
    """
    kappa = (p0_b - p0_a) / (lever_a - lever_b)
    return {"p0_lever0": float(p0_a + kappa * lever_a), "kappa": float(kappa)}


WINDOWS = {"w1": (0.30, 0.45), "w2": (0.55, 0.70), "mid": (0.35, 0.65)}  # fractions of the length where the twist rate is read


def sweep_prism(pr: dict, c_hat, h_hat, ref_xy, positions_c, positions_h, force: float = 1.0e3, solver=None, masks: dict | None = None, group: int = 3,
                inplane_rigid_groups=None, span_dir=(0.0, 0.0, 1.0)) -> dict:
    """T-a on a prism: clamp the root ring, make the tip ring a rigid body, sweep a transverse tip force and read the twist rate in the span.

    ``c_sc``: force ``force`` along ``h_hat`` at the point ``ref + p c_hat`` over ``positions_c``; ``h_sc``: force along ``c_hat`` at ``ref + p h_hat`` over ``positions_h``.  The zero of the
    twist rate in a window is the position of the force that does not twist the section there; with a bending-torsion coupling it depends on the distance of the window from the load
    (the bending moment): two windows (``w1``, ``w2``) give the zero at lever 0 by :func:`extrapolate_to_zero_lever` (``c_sc`` / ``h_sc``, the shear centre under pure shear) and the middle
    window the ``*_mid`` values.  A pure tip torque gives ``GJ_torque``; tip moments about ``c_hat`` and ``h_hat`` give ``bend_twist_*`` (rate under the moment over the rate under a torque
    of the same size).  ``solver(K_B, free)`` -> ``solve(f)`` (default: scipy ``splu``).  ``masks`` as in :func:`slab_rotations`; the first mask is the primary read.
    ``inplane_rigid_groups``: node groups (disjoint, away from the root and tip rings) whose in-plane motion is rigid with free warping (``l5tw_t98_core.build_transform``): the
    rigid-section assumption of the thin-wall theory, composed with the rigid tip.
    """
    from l5tw_t98_core import build_transform, reduce_system

    X, K, rings, L = pr["X"], pr["K"], pr["rings"], pr["length"]
    n_dof = K.shape[0]
    free_mask = np.ones(n_dof, bool)
    for i in rings[0]:
        free_mask[6 * i:6 * i + 6] = False
    tip = rings[-1]
    T, active = rigid_body_transform(X, tip, 0, n_dof)
    if inplane_rigid_groups:
        T_ring, active_ring, _info = build_transform(X, inplane_rigid_groups, span_dir, n_dof)
        T, active = T_ring @ T, active & active_ring  # disjoint node sets: the two eliminations commute
    KB, _f0, free_B = reduce_system(K, np.zeros(n_dof), T, active, free_mask)
    solve_B = (solver or scipy_solver)(KB, free_B)
    xm = X[tip[0]]
    z_tip = float(X[tip, 2].mean())
    ref = np.array([ref_xy[0], ref_xy[1], z_tip])
    c_hat, h_hat = np.asarray(c_hat, float), np.asarray(h_hat, float)
    names = list((masks or {"all": None}).keys())

    def run(force_vec=None, point=None, moment=None):
        f = np.zeros(n_dof)
        F, M = np.zeros(3), np.zeros(3)
        if point is not None:
            F, M = wrench_at_master(force_vec, point, xm)
        if moment is not None:
            M = np.asarray(moment, float)
        f[6 * tip[0]:6 * tip[0] + 3], f[6 * tip[0] + 3:6 * tip[0] + 6] = F, M
        u = T @ solve_B(T.T @ f)
        U = np.column_stack([u[0::6], u[1::6], u[2::6]])
        rot = slab_rotations(X, U, rings, group, masks)
        return {nm: {w: slope_over(z, om, lo * L, hi * L) for w, (lo, hi) in WINDOWS.items()} for nm, (z, om) in rot.items()}

    rates_c = [run(force * h_hat, ref + p * c_hat) for p in positions_c]
    rates_h = [run(force * c_hat, ref + p * h_hat) for p in positions_h]
    torque = run(moment=[0.0, 0.0, 1.0e3])
    m_c, m_h = run(moment=1.0e3 * c_hat), run(moment=1.0e3 * h_hat)
    lever = {w: L - 0.5 * (lo + hi) * L for w, (lo, hi) in WINDOWS.items()}
    out: dict = {"reads": {}, "levers": lever}
    for nm in names:
        r = {}
        for tag, rates, pos in (("c", rates_c, positions_c), ("h", rates_h, positions_h)):
            fits = {w: fit_sweep(pos, [x[nm][w] for x in rates]) for w in WINDOWS}
            ex = extrapolate_to_zero_lever(fits["w1"]["p0"], lever["w1"], fits["w2"]["p0"], lever["w2"])
            scale = max(abs(x[nm]["mid"]) for x in rates)
            r.update({f"{tag}_sc": ex["p0_lever0"], f"{tag}_sc_mid": fits["mid"]["p0"], f"{tag}_sc_w1": fits["w1"]["p0"], f"{tag}_sc_w2": fits["w2"]["p0"], f"kappa_{tag}": ex["kappa"],
                      f"GJ_from_sweep_{tag}": force / abs(fits["mid"]["slope"]), f"linearity_{tag}": fits["mid"]["max_residual"] / scale, f"rates_{tag}": [x[nm]["mid"] for x in rates]})
        r["GJ_torque"] = 1.0e3 / abs(torque[nm]["mid"])
        r["bend_twist_c"], r["bend_twist_h"] = m_c[nm]["mid"] / torque[nm]["mid"], m_h[nm]["mid"] / torque[nm]["mid"]
        out["reads"][nm] = r
    first = out["reads"][names[0]]
    out.update({k: first[k] for k in ("c_sc", "h_sc", "c_sc_mid", "h_sc_mid", "linearity_c", "linearity_h", "GJ_torque", "bend_twist_c", "bend_twist_h")})
    out["kappa"] = first["kappa_c"]
    out["GJ_from_sweep"] = 0.5 * (first["GJ_from_sweep_c"] + first["GJ_from_sweep_h"])
    out["positions_c"], out["positions_h"] = list(map(float, positions_c)), list(map(float, positions_h))
    return out


# ---------------------------------------------------------------------------------------------------------------
# the blade: section axes of a ring, the BeamDyn line, segment arithmetic
# ---------------------------------------------------------------------------------------------------------------
def ring_axes(ring_xyz) -> tuple[np.ndarray, np.ndarray, float]:
    """``(c_hat, h_hat, chord)`` of a blade ring (straight-blade frame, the x-y plane is the section): the chord is the farthest pair of the outline, ``c_hat`` points from the leading to
    the trailing edge (the trailing edge is the end at the smaller mesh x, ``axes_from_twist``), ``h_hat = (c_y, -c_x, 0)`` toward the suction side."""
    P = np.asarray(ring_xyz, float)[:, :2]
    d = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    i, j = np.unravel_index(np.argmax(d), d.shape)
    v = P[j] - P[i]
    chord = float(np.linalg.norm(v))
    v = v / chord
    if v[0] > 0.0:
        v = -v
    return np.array([v[0], v[1], 0.0]), np.array([v[1], -v[0], 0.0]), chord


def bd_line(unit: dict, force, d_point) -> float:
    """Linear BeamDyn twist of a force ``force`` (blade frame) at the point ``d_point = P - r0`` from the stored unit tip responses (T14: ``Fx``, ``Fy`` 2e4 N and ``Mz`` 3e4 N m at the
    reference-axis point, the same twist unit): ``(F_x / 2e4) th_Fx + (F_y / 2e4) th_Fy + (M_z / 3e4) th_Mz`` with ``M_z = d_x F_y - d_y F_x``."""
    F, d = np.asarray(force, float), np.asarray(d_point, float)
    mz = d[0] * F[1] - d[1] * F[0]
    return float(F[0] / 2.0e4 * unit["Fx"] + F[1] / 2.0e4 * unit["Fy"] + mz / 3.0e4 * unit["Mz"])


def segment_zero(p, theta_a, theta_b) -> dict:
    """Zero position of the twist accumulated between two readings: ``fit_sweep`` of ``theta_b - theta_a`` over the positions ``p``."""
    return fit_sweep(p, np.asarray(theta_b, float) - np.asarray(theta_a, float))


def gj_weighted_mean(eta, c, gj, a: float, b: float) -> float:
    """``int c / GJ d eta / int 1 / GJ d eta`` over ``[a, b]`` with ``c`` and ``1 / GJ`` piecewise linear between the stations: the offset a unit shear force twists a segment about."""
    eta, c, w = np.asarray(eta, float), np.asarray(c, float), 1.0 / np.asarray(gj, float)
    g = np.linspace(a, b, 2001)
    cg, wg = np.interp(g, eta, c), np.interp(g, eta, w)
    return float(np.trapezoid(cg * wg, g) / np.trapezoid(wg, g))


def lever_sweep_prism(pr: dict, c_hat, h_hat, ref_xy, positions_c, load_levels, window=(0.30, 0.45), force: float = 1.0e3, solver=None, masks: dict | None = None, group: int = 3,
                      inplane_rigid_groups=None, span_dir=(0.0, 0.0, 1.0)) -> dict:
    """The zero-twist position of a force along ``h_hat`` swept in ``c_hat`` through ONE rigid ring ``rings[level]`` (the structure beyond it is unloaded), read in a FIXED window of the
    span (fractions of the length), for several ``load_levels``: ``lever = z_load - z_window_centre`` is the distance that sets the bending moment at the window.  ``p0(lever) = e0 - kappa lever``
    fitted over the levels: ``e0`` the shear centre under pure shear, ``kappa`` the bending-moment dependence (taper, twist, bend-twist coupling).  The in-plane-rigid groups that touch
    the loaded ring are dropped for that level.
    """
    from l5tw_t98_core import build_transform, reduce_system

    X, K, rings, L = pr["X"], pr["K"], pr["rings"], pr["length"]
    n_dof = K.shape[0]
    free_mask = np.ones(n_dof, bool)
    for i in rings[0]:
        free_mask[6 * i:6 * i + 6] = False
    names = list((masks or {"all": None}).keys())
    c_hat, h_hat = np.asarray(c_hat, float), np.asarray(h_hat, float)
    lo, hi = window
    levels = []
    for lev in load_levels:
        loaded = rings[lev]
        T, active = rigid_body_transform(X, loaded, 0, n_dof)
        groups = [g for g in (inplane_rigid_groups or []) if not set(map(int, g)) & set(map(int, loaded))]
        if groups:
            T_ring, active_ring, _info = build_transform(X, groups, span_dir, n_dof)
            T, active = T_ring @ T, active & active_ring
        KB, _f0, free_B = reduce_system(K, np.zeros(n_dof), T, active, free_mask)
        solve_B = (solver or scipy_solver)(KB, free_B)
        z_load = float(X[loaded, 2].mean())
        xm = X[loaded[0]]
        ref = np.array([ref_xy[0], ref_xy[1], z_load])
        rates = []
        for p in positions_c:
            F, M = wrench_at_master(force * h_hat, ref + p * c_hat, xm)
            f = np.zeros(n_dof)
            f[6 * loaded[0]:6 * loaded[0] + 3], f[6 * loaded[0] + 3:6 * loaded[0] + 6] = F, M
            u = T @ solve_B(T.T @ f)
            U = np.column_stack([u[0::6], u[1::6], u[2::6]])
            rot = slab_rotations(X, U, rings, group, masks)
            rates.append({nm: slope_over(z, om, lo * L, hi * L) for nm, (z, om) in rot.items()})
        lever = z_load - 0.5 * (lo + hi) * L
        fits = {nm: fit_sweep(positions_c, [r[nm] for r in rates]) for nm in names}
        levels.append({"level": int(lev), "z_load": z_load, "lever": float(lever), "p0": fits[names[0]]["p0"], "slope": fits[names[0]]["slope"], "max_residual": fits[names[0]]["max_residual"],
                       "reads": {nm: {"p0": fits[nm]["p0"], "GJ": force / abs(fits[nm]["slope"])} for nm in names}})
    levels.sort(key=lambda d: d["lever"])
    lev_arr, p0_arr = np.array([d["lever"] for d in levels]), np.array([d["p0"] for d in levels])
    slope, e0 = np.polyfit(lev_arr, p0_arr, 1) if len(levels) > 1 else (0.0, p0_arr[0])
    return {"levels": levels, "e0": float(e0), "kappa": float(-slope), "window": list(window)}
