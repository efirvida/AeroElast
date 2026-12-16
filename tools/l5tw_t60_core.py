"""L5 two-way T60 (odd/tasks/l5-two-way.md T60; S5 S15 S16): the readings written in ``logs/l5_twoway/t60/README.md`` Parts 2-5, as pure functions.

Q1a (family of a buckling mode, the discretisation / formulation rule, the lobe of a mode and its elements per half-wave), Q1b (closed-form plate buckling loads,
classical laminate theory flags, consistent edge forces of a quadratic element edge, the plate reading), Q2a (split of a membrane stress into span / chord / shear parts,
the K_G work per part, principal resultants, three origin estimates), Q2b (the stack match rule).  No I/O, no solver: every threshold is the one written in the README before the measurement.
"""

from __future__ import annotations

import math

import numpy as np

TOL_D = 0.05  # Part 2: the codes agree when the lambda difference at the finest common mesh is below 5 %
SLACK_D = 0.01  # Part 2: "does not increase" / "does not decrease" is judged with 1 percentage point of slack
PLATE_CLEAN = 0.02  # Part 3: within 2 % of the closed form
PLATE_FAULT = 0.05  # Part 3: more than 5 % off the refined closed form is a fault of that code
PLATE_SLACK = 0.001  # amendment A10: "not growing" from x4 to x8 is judged with 0.1 percentage point of slack (a plateau is not growth)
LOCAL_LOBE_M = 0.6  # amendment A12: a mode whose 5 % lobe is shorter than this along the span, with its largest node at the web end, is a web-end mode whatever its web share
LOBE_FRACTION = 0.05  # Part 2: the lobe is made of the nodes whose normal displacement is at least 5 % of the peak
FACTOR = 1.5  # Part 4: E1 / E3 "within a factor 1.5"
HALF = 0.5  # Part 4: E2 attribution threshold
STACK_TOL = 0.05  # Part 5: 5 % on the thicknesses
STACK_ABS_MM = 0.05  # Part 5: or 0.05 mm on a thin layer


# ------------------------------------------------------------------ Part 2: Q1a


def rel_diff(value: float, reference: float) -> float:
    """``|value - reference| / |reference|``."""
    return abs(value - reference) / abs(reference)


def family_of(mode: dict) -> str:
    """Family of a buckling mode from ``web_share`` (translational energy on web-element nodes), ``z_largest`` (z of the largest node, m) and ``te_share`` (share in the trailing-edge region).

    ``web_end``: web share >= 0.5 and z in [111.5, 112.8]; ``tip_skin`` (amendment A4: any shape whose largest node is at z >= 111.5 m with web share < 0.5, i.e. the shell of the last 5.5 m, the web end
    included); ``te_95``: z in [94, 97] and TE share >= 0.9; ``other``.  Amendment A12: ``web_end`` also takes a localised mode (``lobe_span_extent_m`` below 0.6 m, when given) with its largest node at z in [111.5, 112.8].
    """
    web, z, te = mode["web_share"], mode["z_largest"], mode["te_share"]
    local = mode.get("lobe_span_extent_m", float("inf")) < LOCAL_LOBE_M
    if (web >= 0.5 or local) and 111.5 <= z <= 112.8:
        return "web_end"
    if z >= 111.5 and web < 0.5:
        return "tip_skin"
    if 94.0 <= z <= 97.0 and te >= 0.9:
        return "te_95"
    return "other"


def q1a_verdict(d_by_mesh: dict[int, float], tol: float = TOL_D, slack: float = SLACK_D) -> dict:
    """README Part 2: ``d_by_mesh = {N: |lambda_ours - lambda_ccx| / lambda_ccx}`` on the meshes where both codes have the family.

    DISCRETISATION: ``d`` at the finest common mesh below ``tol`` and ``d`` does not increase with N (each step at most ``slack`` up).
    FORMULATION: ``d`` at the finest common mesh at least ``tol`` and not smaller than the coarsest ``d`` less ``slack``.
    Anything else, and any case with fewer than two common meshes (no trend), is NOT DECIDED.
    """
    meshes = sorted(d_by_mesh)
    ds = [d_by_mesh[n] for n in meshes]
    out = {"meshes": meshes, "d": ds, "finest_common_mesh": meshes[-1] if meshes else None, "d_finest": ds[-1] if ds else None}
    if len(ds) < 2:
        return {**out, "verdict": "NOT DECIDED", "reason": "fewer than two common meshes: no trend"}
    non_increasing = all(b <= a + slack for a, b in zip(ds, ds[1:], strict=False))
    if ds[-1] < tol and non_increasing:
        return {**out, "verdict": "DISCRETISATION", "reason": f"d {ds[-1]:.3f} < {tol} at N = {meshes[-1]} and not increasing"}
    if ds[-1] >= tol and ds[-1] >= ds[0] - slack:
        return {**out, "verdict": "FORMULATION", "reason": f"d {ds[-1]:.3f} >= {tol} at N = {meshes[-1]} and not decreasing"}
    return {**out, "verdict": "NOT DECIDED", "reason": "neither rule holds (the trend is reported, not extrapolated)"}


def lobe_extent(nodes: np.ndarray, un: np.ndarray, elements: list, peak: int, span: np.ndarray, chord: np.ndarray, region=None, fraction: float = LOBE_FRACTION) -> dict:
    """Lobe of the largest node of a buckling shape and its size in elements.

    ``nodes`` (n, 3), ``un`` (n,) displacement normal to the surface, ``elements`` lists of node indices, ``peak`` the index of the largest node.  The lobe is the set of nodes connected through
    element edges whose ``un`` has the sign of ``un[peak]`` and magnitude of at least ``fraction`` of the largest ``|un|``.  The extents are those of the elements that touch the lobe (so the
    lobe is bounded by its nodal line, one element wide at most), along ``span`` and ``chord`` (unit vectors); the median edge lengths are those of the touched elements, an edge being a span edge
    when ``|edge . span| > 0.7 |edge|`` and a chord edge otherwise; ``elements_per_half_wave_* = extent / median edge``.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    un = np.asarray(un, float)
    umax = np.abs(un).max()
    if umax == 0.0 or un[peak] == 0.0:
        raise ValueError("the shape is zero at the peak node")
    sign = np.sign(un[peak])
    inside = sign * un >= fraction * umax
    rows, cols = [], []
    for el in elements:
        for k in range(len(el)):
            a, b = el[k], el[(k + 1) % len(el)]
            if inside[a] and inside[b]:
                rows.append(a)
                cols.append(b)
    n = len(nodes)
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    _, label = connected_components(graph, directed=False)
    lobe = np.flatnonzero((label == label[peak]) & inside)
    in_lobe = np.zeros(n, bool)
    in_lobe[lobe] = True
    touched = [el for el in elements if in_lobe[list(el)].any()]
    pts = nodes[sorted({i for el in touched for i in el})]
    ext_span, ext_chord = float(np.ptp(pts @ span)), float(np.ptp(pts @ chord))
    along, across = [], []
    for el in touched:
        for k in range(len(el)):
            d = nodes[el[(k + 1) % len(el)]] - nodes[el[k]]
            ln = float(np.linalg.norm(d))
            (along if abs(d @ span) > 0.7 * ln else across).append(ln)
    med_s = float(np.median(along)) if along else None
    med_c = float(np.median(across)) if across else None
    out = {"nodes": lobe, "n_nodes": int(len(lobe)), "span_extent_m": ext_span, "chord_extent_m": ext_chord, "median_edge_span_m": med_s, "median_edge_chord_m": med_c,
           "elements_per_half_wave_span": ext_span / med_s if med_s else None, "elements_per_half_wave_chord": ext_chord / med_c if med_c else None}
    if region is not None:
        out["regions"] = sorted({str(r) for r in np.asarray(region, dtype=object)[lobe]})
    return out


# ------------------------------------------------------------------ Part 3: Q1b


def plate_iso_ncr(a: float, b: float, h: float, e: float, nu: float, m_max: int = 60) -> tuple[float, int]:
    """Classical critical edge load ``N_cr`` [N/m] of a simply supported isotropic rectangle ``a`` (loaded direction) x ``b`` under uniform compression, ``k = min_m (m b / a + a / (m b))^2``; returns ``(N_cr, m)``."""
    d = e * h**3 / (12.0 * (1.0 - nu**2))
    k, m = min(((m * b / a + a / (m * b)) ** 2, m) for m in range(1, m_max + 1))
    return k * math.pi**2 * d / b**2, m


def plate_ortho_ncr(a: float, b: float, d11: float, d12: float, d22: float, d66: float, m_max: int = 60) -> tuple[float, int]:
    """Critical edge load of a simply supported specially orthotropic plate (``D_16 = D_26 = 0``, no coupling), loaded along ``a``: ``min_m pi^2 / b^2 [D11 (m b / a)^2 + 2 (D12 + 2 D66) + D22 (a / (m b))^2]``."""
    best = min(((d11 * (m * b / a) ** 2 + 2.0 * (d12 + 2.0 * d66) + d22 * (a / (m * b)) ** 2), m) for m in range(1, m_max + 1))
    return math.pi**2 / b**2 * best[0], best[1]


def equivalent_iso_modulus(d11: float, h: float, nu: float) -> float:
    """Modulus ``E`` of the isotropic plate of thickness ``h`` and Poisson ratio ``nu`` whose bending rigidity ``E h^3 / (12 (1 - nu^2))`` equals ``d11``."""
    return 12.0 * d11 * (1.0 - nu**2) / h**3


def _q_bar(ply: dict) -> np.ndarray:
    e1, e2, g12, nu12 = ply["E1"], ply["E2"], ply["G12"], ply["nu12"]
    nu21 = nu12 * e2 / e1
    den = 1.0 - nu12 * nu21
    q = np.array([[e1 / den, nu12 * e2 / den, 0.0], [nu12 * e2 / den, e2 / den, 0.0], [0.0, 0.0, g12]])
    th = math.radians(ply.get("angle_deg", 0.0))
    c, s = math.cos(th), math.sin(th)
    t = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])  # stress transformation (plane stress, engineering shear)
    r = np.diag([1.0, 1.0, 2.0])
    return np.linalg.inv(t) @ q @ r @ t @ np.linalg.inv(r)


def laminate_abd(plies: list[dict]) -> dict:
    """Classical laminate theory ``A``, ``B``, ``D`` (3 x 3, plies listed from the bottom, keys ``E1 E2 G12 nu12 t angle_deg``, SI units)."""
    total = sum(p["t"] for p in plies)
    a, b, d = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    z0 = -total / 2.0
    for p in plies:
        qb = _q_bar(p)
        zm = z0 + p["t"] / 2.0
        a += qb * p["t"]
        b += qb * p["t"] * zm
        d += qb * (p["t"] * zm**2 + p["t"] ** 3 / 12.0)
        z0 += p["t"]
    return {"A": a, "B": b, "D": d}


def laminate_flags(abd: dict, h: float, tol: float = 0.05) -> dict:
    """Whether the closed form of a specially orthotropic plate applies: ``b_ratio = max|B| h / max|D|`` and ``d16_ratio = max(|D16|, |D26|) / sqrt(D11 D22)`` both at most ``tol``."""
    d, b = abd["D"], abd["B"]
    b_ratio = float(np.abs(b).max() * h / np.abs(d).max())
    d16 = float(max(abs(d[0, 2]), abs(d[1, 2])) / math.sqrt(d[0, 0] * d[1, 1]))
    return {"b_ratio": b_ratio, "d16_ratio": d16, "closed_form_available": bool(b_ratio <= tol and d16 <= tol)}


def edge_nodal_weights(n_elements: int, length: float) -> list[float]:
    """Consistent nodal weights (length units) of a uniform line load on a straight edge of ``n_elements`` quadratic elements: ``L_e / 6`` per corner side and ``4 L_e / 6`` per mid-side node; ``2 n + 1`` nodes in order."""
    le = length / n_elements
    w = [0.0] * (2 * n_elements + 1)
    for k in range(n_elements):
        w[2 * k] += le / 6.0
        w[2 * k + 1] += 4.0 * le / 6.0
        w[2 * k + 2] += le / 6.0
    return w


def plate_reading(errors: dict[int, float]) -> dict:
    """README Part 3 on ``errors = {refinement level: lambda / closed form - 1}`` (levels 1 = the blade's elements per half-wave, 2, 4, 8).

    CLEAN: ``|error|`` at levels 4 and 8 at most 2 % and not growing from 4 to 8 (0.1 percentage point of slack, amendment A10).  AT FAULT: ``|error|`` at the finest level above 5 %.  Anything else INCONCLUSIVE.
    """
    levels = sorted(errors)
    e = {k: abs(v) for k, v in errors.items()}
    fine, mid = levels[-1], levels[-2]
    if e[fine] > PLATE_FAULT:
        cls = "AT FAULT"
    elif e[mid] <= PLATE_CLEAN and e[fine] <= PLATE_CLEAN and e[fine] <= e[mid] + PLATE_SLACK:
        cls = "CLEAN"
    else:
        cls = "INCONCLUSIVE"
    return {"class": cls, "error_at_blade_resolution": errors[levels[0]], "error_finest": errors[fine], "errors": {int(k): errors[k] for k in levels}}


# ------------------------------------------------------------------ Part 4: Q2a


def split_components(sigma: np.ndarray, e1: np.ndarray, e3: np.ndarray, span: np.ndarray) -> dict:
    """Split an element membrane stress ``[sxx, syy, sxy]`` (element axes ``e1``, ``e2 = e3 x e1``) into its span-span, chord-chord and span-chord parts, each returned in the element's own Voigt ``[sxx, syy, sxy]``.

    ``s`` = ``span`` projected on the element plane, ``c = e3 x s``; the three parts add up to ``sigma`` exactly.
    """
    e2 = np.cross(e3, e1)
    t = sigma[0] * np.outer(e1, e1) + sigma[1] * np.outer(e2, e2) + sigma[2] * (np.outer(e1, e2) + np.outer(e2, e1))
    s = span - (span @ e3) * e3
    s = s / np.linalg.norm(s)
    c = np.cross(e3, s)
    parts = {"ss": (s @ t @ s) * np.outer(s, s), "cc": (c @ t @ c) * np.outer(c, c), "sc": (s @ t @ c) * (np.outer(s, c) + np.outer(c, s))}
    return {k: np.array([e1 @ x @ e1, e2 @ x @ e2, e1 @ x @ e2]) for k, x in parts.items()}


def component_values(sigma: np.ndarray, e1: np.ndarray, e3: np.ndarray, span: np.ndarray) -> tuple[float, float, float]:
    """``(sigma_ss, sigma_cc, sigma_sc)`` of an element stress ``[sxx, syy, sxy]`` in the frame ``s`` = ``span`` projected on the element plane, ``c = e3 x s`` (the frame of ``split_components``)."""
    e2 = np.cross(e3, e1)
    t = sigma[0] * np.outer(e1, e1) + sigma[1] * np.outer(e2, e2) + sigma[2] * (np.outer(e1, e2) + np.outer(e2, e1))
    s = span - (span @ e3) * e3
    s = s / np.linalg.norm(s)
    c = np.cross(e3, s)
    return float(s @ t @ s), float(c @ t @ c), float(s @ t @ c)


def cut_resultants(corners: np.ndarray, e3: np.ndarray, n: np.ndarray, span: np.ndarray, zc: float, origin: np.ndarray) -> dict:
    """Force and torque carried through the plane ``z = zc`` (``z`` along ``span``) by a set of elements with constant resultant tensors ``n`` (N/m, global frame).

    Same construction as ``l5tw_t39_prestress.cut_force``: in each cut element the plane meets two edges in ``p1``, ``p2``; with the in-surface normal ``nu = e3 x (p2 - p1) / |p2 - p1|`` oriented
    outboard the traction is ``N nu`` and the force on the segment ``|p2 - p1| N nu``.  Returns the span force ``F_span``, the transverse force vector ``F_transverse`` (the part of the total
    force not along the span) and the torque ``M_span = ((m - origin) x F) . span`` summed over the segments (``m`` the segment midpoint).  ``corners`` (k, 4, 3) with NaN rows for a triangle's missing fourth corner.
    """
    f_tot, m_tot, n_cut = np.zeros(3), 0.0, 0
    for k in range(len(corners)):
        p = corners[k]
        p = p[~np.isnan(p[:, 0])]
        zz = p @ span - zc
        pts = [p[a] + (p[(a + 1) % len(p)] - p[a]) * (zz[a] / (zz[a] - zz[(a + 1) % len(p)])) for a in range(len(p)) if zz[a] * zz[(a + 1) % len(p)] < 0]
        if len(pts) != 2:
            continue
        seg = pts[1] - pts[0]
        length = float(np.linalg.norm(seg))
        nu = np.cross(e3[k], seg / length)
        nu = nu * np.sign(nu @ span)
        force = length * (n[k] @ nu)
        f_tot += force
        m_tot += float(np.cross(0.5 * (pts[0] + pts[1]) - origin, force) @ span)
        n_cut += 1
    f_span = float(f_tot @ span)
    return {"F_span": f_span, "F_transverse": f_tot - f_span * span, "M_span": m_tot, "n_cut": n_cut}


def line_inclination(points: np.ndarray, span: np.ndarray) -> float:
    """Angle [rad] between the span and the straight line fitted (least squares in ``z = points . span``) through ``points``: ``atan(|d_perp|)`` for ``d = dp / dz``."""
    z = points @ span
    a = np.column_stack([np.ones_like(z), z])
    coef = np.linalg.lstsq(a, points, rcond=None)[0]
    d = coef[1]
    d_perp = d - (d @ span) * span
    return float(math.atan2(np.linalg.norm(d_perp), d @ span))


def kg_work_fractions(parts: dict[str, float], phi_k_phi: float) -> dict:
    """``c_k = -phi^T K_G^(k) phi / (phi^T K phi)`` for the parts ``ss`` / ``cc`` / ``sc``; ``sum c_k = 1 / lambda`` for ``(K + lambda K_G) phi = 0``.

    Returns ``c``, ``inverse_lambda``, ``lambda``, ``fraction`` (``c_k / sum c``), ``driver`` (the part with the largest positive ``c_k``).  A mode with ``sum c <= 0`` has no destabilising work: ``ValueError``.
    """
    c = {k: -v / phi_k_phi for k, v in parts.items()}
    inv = sum(c.values())
    if inv <= 0.0:
        raise ValueError("no destabilising geometric-stiffness work in this mode")
    return {"c": c, "inverse_lambda": inv, "lambda": 1.0 / inv, "fraction": {k: v / inv for k, v in c.items()}, "driver": max(c, key=c.get)}


def principal(n_ss: float, n_cc: float, n_sc: float) -> tuple[float, float, float]:
    """Principal in-surface resultants ``(N1 >= N2)`` and the angle [deg, 0-90] between the span and the direction of ``N2`` (the compressive one when ``N2 < 0``)."""
    mean, rad = 0.5 * (n_ss + n_cc), math.hypot(0.5 * (n_ss - n_cc), n_sc)
    theta_major = 0.5 * math.degrees(math.atan2(2.0 * n_sc, n_ss - n_cc))
    ang = (theta_major + 90.0) % 180.0
    return mean + rad, mean - rad, 180.0 - ang if ang > 90.0 else ang


def _within_factor(measured: float, predicted: float, factor: float = FACTOR) -> bool:
    if predicted == 0.0 or measured == 0.0:
        return predicted == measured
    r = abs(measured / predicted)
    return 1.0 / factor <= r <= factor


def e1_reading(measured_ratio: float, alpha_rad: float) -> dict:
    """README Part 4 E1: a uniaxial state along a traction-free edge inclined ``alpha`` to the span has ``N_sc / N_ss = tan(alpha)``; explains iff the measured ratio is within a factor 1.5 of it."""
    pred = math.tan(alpha_rad)
    return {"predicted_ratio": pred, "measured_ratio": measured_ratio, "explains": bool(_within_factor(measured_ratio, pred))}


def e2_reading(n_sc_total: float, n_sc_axial: float, n_sc_transverse: float) -> dict:
    """README Part 4 E2: shear attributed to the axial pull (``|N_sc(axial)| >= 0.5 |N_sc(total)|``), to the transverse components (same for ``transverse``), both (``mixed``) or ``neither``."""
    ax, tr = abs(n_sc_axial) >= HALF * abs(n_sc_total), abs(n_sc_transverse) >= HALF * abs(n_sc_total)
    return {"attribution": "mixed" if ax and tr else "axial" if ax else "transverse" if tr else "neither", "axial_over_total": n_sc_axial / n_sc_total, "transverse_over_total": n_sc_transverse / n_sc_total}


def e3_reading(torque: float, area: float, n_sc_measured: float, pull: float) -> dict:
    """README Part 4 E3: Bredt-Batho flow of the aft cell ``q = T / (2 A)`` against the measured median ``N_sc`` (counts iff within a factor 1.5) and the equivalent offset ``T / F_c`` of the centrifugal pull."""
    q = torque / (2.0 * area)
    return {"q_estimate": q, "n_sc_measured": n_sc_measured, "counts": bool(_within_factor(n_sc_measured, q)), "offset_m": torque / pull}


# ------------------------------------------------------------------ Part 5: Q2b


def stack_match(mesh: dict, yaml: dict) -> dict:
    """README Part 5 (a)-(c) on ``{"median_total_mm", "per_material_mm": {name: mm}}`` of the meshed TE panel and of the yaml's: (a) median total within 5 %, (b) per material within 5 % or 0.05 mm, (c) no yaml layer above 0.05 mm absent from the mesh."""
    fails = []
    a = abs(mesh["median_total_mm"] - yaml["median_total_mm"]) / yaml["median_total_mm"]
    if a > STACK_TOL:
        fails.append(f"(a) median total thickness: mesh {mesh['median_total_mm']:.3f} mm vs yaml {yaml['median_total_mm']:.3f} mm ({a * 100:.1f} %)")
    for name, y in yaml["per_material_mm"].items():
        if y <= STACK_ABS_MM:
            continue
        if name not in mesh["per_material_mm"]:
            fails.append(f"(c) yaml layer {name} ({y:.3f} mm) absent from the mesh")
        elif abs(mesh["per_material_mm"][name] - y) > max(STACK_ABS_MM, STACK_TOL * y):
            fails.append(f"(b) material {name}: mesh {mesh['per_material_mm'][name]:.3f} mm vs yaml {y:.3f} mm")
    return {"match": not fails, "failures": fails}


def web_floor_acts_only_below_1mm(yaml_mm: float, mesh_mm: float) -> bool:
    """README Part 5 (d): the web thickness of the mesh is the yaml's, except that a yaml thickness below 1 mm is lifted to the 1 mm floor (within 5 % or 0.05 mm)."""
    expected = max(yaml_mm, 1.0)
    return abs(mesh_mm - expected) <= max(STACK_ABS_MM, STACK_TOL * expected)


def weighted_quantile(values, weights, q: float) -> float:
    """Smallest value whose cumulative weight reaches the fraction ``q`` of the total weight."""
    v, w = np.asarray(values, float), np.asarray(weights, float)
    order = np.argsort(v, kind="stable")
    cum = np.cumsum(w[order])
    return float(v[order][np.searchsorted(cum, q * cum[-1], side="left")])


def stack_summary(layups: list, weights) -> dict:
    """Summary of a set of laminates ``[(material, thickness [m], angle), ...]`` each with a weight (element area, or 1 per arc sample): the weighted median / mean / min / max of the total thickness [mm], per
    material the weighted median, mean and max of the per-laminate sum [mm], and the most common distinct laminates with their weight share."""
    w = np.asarray(weights, float)
    totals = np.array([sum(t for _m, t, _a in lay) * 1e3 for lay in layups])
    mats = sorted({m for lay in layups for m, _t, _a in lay})
    per = {m: np.array([sum(t for mm, t, _a in lay if mm == m) * 1e3 for lay in layups]) for m in mats}
    groups: dict = {}
    for lay, wi in zip(layups, w, strict=True):
        key = tuple((m, round(t * 1e3, 2)) for m, t, _a in lay)
        groups[key] = groups.get(key, 0.0) + wi
    top = sorted(groups.items(), key=lambda kv: -kv[1])[:5]
    return {"n_elements": len(layups), "median_total_mm": weighted_quantile(totals, w, 0.5), "mean_total_mm": float((totals * w).sum() / w.sum()), "total_mm_min_max": [float(totals.min()), float(totals.max())],
            "per_material_mm": {m: weighted_quantile(v, w, 0.5) for m, v in per.items()}, "per_material_mean_mm": {m: float((v * w).sum() / w.sum()) for m, v in per.items()},
            "per_material_max_mm": {m: float(v.max()) for m, v in per.items()}, "top_layups": [{"layup_mm": list(k), "area_share": float(v / w.sum())} for k, v in top]}


def plate_spec(lobe: dict, h_m: float, d11: float, nu: float = 0.3, cap: float = 1.4) -> dict:
    """README Part 3 amendment A1: the equivalent isotropic plate of a mode's lobe.

    Loaded direction ``a`` = the longer of the lobe's span / chord extents, ``b`` the shorter, ``a / b`` capped at ``cap`` (``sqrt(2)`` is the limit above which the closed-form mode has two half-waves);
    ``n_long`` / ``n_short`` = the lobe's elements per half-wave in the long / short direction rounded to the nearest integer, at least 2; ``E`` such that ``E h^3 / (12 (1 - nu^2)) = d11``.
    """
    es, ec = lobe["span_extent_m"], lobe["chord_extent_m"]
    span_long = es >= ec
    long_ext, short_ext = (es, ec) if span_long else (ec, es)
    n_long, n_short = (lobe["elements_per_half_wave_span"], lobe["elements_per_half_wave_chord"]) if span_long else (lobe["elements_per_half_wave_chord"], lobe["elements_per_half_wave_span"])
    ratio = min(long_ext / short_ext, cap)
    return {"loaded_along": "span" if span_long else "chord", "a": ratio * short_ext, "b": short_ext, "h": h_m, "nu": nu, "E": equivalent_iso_modulus(d11, h_m, nu), "D": d11,
            "n_long": max(2, round(n_long)), "n_short": max(2, round(n_short)), "aspect": ratio}


def shear_term(a: float, b: float, h: float, e: float, nu: float, kappa: float = 5.0 / 6.0) -> float:
    """First-order Mindlin shear correction of the simply supported plate: ``N_cr(Mindlin) ~ N_cr(Kirchhoff) / (1 + term)`` with ``term = pi^2 D (1 / a^2 + 1 / b^2) / (kappa G h)`` (the one quoted by the T7 anchor test)."""
    d = e * h**3 / (12.0 * (1.0 - nu**2))
    g = e / (2.0 * (1.0 + nu))
    return math.pi**2 * d * (1.0 / a**2 + 1.0 / b**2) / (kappa * g * h)


def ply_from_material(material: dict, t: float, angle_deg: float) -> dict:
    """Plane-stress ply of a mesh material (``numad_mesh_data["materials"]`` entry: ``elastic`` with ``E``, ``nu``, ``G`` either lists ``[1-2-3]`` / ``[12, 13, 23]`` or scalars); axis 1 is the fibre / span direction."""
    el = material["elastic"]
    if isinstance(el["E"], (list, tuple)):
        return {"E1": el["E"][0], "E2": el["E"][1], "G12": el["G"][0], "nu12": el["nu"][0], "t": t, "angle_deg": angle_deg}
    return {"E1": el["E"], "E2": el["E"], "G12": el["G"], "nu12": el["nu"], "t": t, "angle_deg": angle_deg}


def lowest_by_family(modes: list[dict]) -> dict:
    """Lowest buckling factor of each family of a mode list (``lambda`` may be ``None`` for a mode without one) and of all of them (key ``all``), each with its family and z of the largest node."""
    out: dict = {}
    for m in modes:
        if m.get("lambda") is None:
            continue
        rec = {"lambda": float(m["lambda"]), "family": m["family"], "z_of_largest_node": m.get("z_of_largest_node")}
        for key in (m["family"], "all"):
            if key not in out or rec["lambda"] < out[key]["lambda"]:
                out[key] = rec
    return out


def paired_d(ours: dict[int, dict], ccx: dict[int, dict], family: str) -> dict[int, float]:
    """``{N: |lambda_ours - lambda_ccx| / lambda_ccx}`` of the lowest factor of ``family`` (key ``all`` = lambda_1) on every mesh where both codes have it (arguments: ``lowest_by_family`` per mesh)."""
    return {n: rel_diff(ours[n][family]["lambda"], ccx[n][family]["lambda"]) for n in sorted(set(ours) & set(ccx)) if family in ours[n] and family in ccx[n]}


def spectrum_usable(lambdas, shift: float = 1.0, tol: float = 1.5e-3, n: int = 6) -> bool:
    """False when the ``n`` lowest factors of a CalculiX ``*BUCKLE`` all lie within ``tol`` of its shift (the cluster of T40's N30 run and of ccx N22: 1.3e-3 and 2.3e-3 of the spread of 20 factors); fewer than ``n`` factors are all inspected."""
    low = sorted(lambdas)[:n]
    return not (len(low) >= 3 and all(abs(v - shift) <= tol for v in low))
