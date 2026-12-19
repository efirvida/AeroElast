"""L5 T76 (logs/l5_twoway/t76/README.md): pure helpers of the flap-stiffness reconciliation, shell vs BeamDyn.

Arithmetic only: ratios and the chain shell / deck / SONATA, Euler-Bernoulli responses from sectional stiffness, the segment decomposition of a tip-flap difference, the exact four-term split of README 3 R-2, the
scaling of the L178 (f) sensitivity, the statement rule R-5, the synthetic strip loads and the gates (limits written in the README before any number was computed).  No PETSc, BeamDyn or snapshot is needed;
the jobs are ``tools/l5tw_t76_shell.py`` and ``tools/l5tw_t76_bd.py``, the reading is ``tools/l5tw_t76_read.py``.  Tests: ``tools/tests/test_l5tw_t76_core.py``.
"""

from __future__ import annotations

import numpy as np

# Gates and thresholds of README 3 (pre-set).
GATE_REPRO_REL = 1e-6  # G-R: shell total tip flap and BeamDyn SONATA linear total tip flap against L180's stored values
GATE_CLOSURE_REL_L2 = 1e-4  # G-R (R1): relative L2 of (twin U - the run's mean U), T68 G-A1
GATE_LOAD_FORCE_REL = 1e-6  # G-L: resultant of the synthetic nodal field against sum(Np L)
GATE_FLAP_FRACTION = 0.99  # G-L: flap share of the blade-frame resultant
GATE_SEGMENT_CLOSURE_REL = 0.02  # G-S
GATE_EB_PP = 1.0  # G-E
SCALING_TOLERANCE_REL = 0.25  # R-4
STATEMENT_TOLERANCE_PP = 1.0  # R-5
SHARE_CARRIES, SHARE_MOSTLY = 0.8, 0.5  # R-3, the T68 thresholds


# ------------------------------------------------------------------------------------------------------------
# ratios and the chain
# ------------------------------------------------------------------------------------------------------------
def ratio_pct(a: float, b: float) -> float:
    """``100 (a / b - 1)``: the signed percentage of ``a`` over its reference ``b``."""
    return 100.0 * (float(a) / float(b) - 1.0)


def chain(r_first: float, r_second: float) -> float:
    """``(1 + r_first)(1 + r_second) - 1``: shell / deck composed with deck / SONATA gives shell / SONATA (fractions, not percentages)."""
    return (1.0 + r_first) * (1.0 + r_second) - 1.0


def table_row(shell: float, bd_sonata: float, bd_deck: float) -> dict:
    """The three ratios of one load case and state (all under identical loads, one mesh) and the identity error of the chain."""
    r_s, r_d, r_ds = shell / bd_sonata - 1.0, shell / bd_deck - 1.0, bd_deck / bd_sonata - 1.0
    return {"r_vs_sonata": r_s, "r_vs_deck": r_d, "r_deck_vs_sonata": r_ds, "chain_error": chain(r_d, r_ds) - r_s}


def uniform_ei_prediction(ei_ratio: float) -> float:
    """Tip-flap ratio (fraction) of a beam whose EI is ``ei_ratio`` times the reference's EVERYWHERE, under any load (parked): ``1 / ratio - 1``."""
    return 1.0 / float(ei_ratio) - 1.0


def rotating_uniform_prediction(w_parked: float, w_rot: float, ei_ratio: float) -> float:
    """Tip-flap ratio (fraction) of the rotating beam when only K is ``ei_ratio`` times stiffer and the centrifugal stiffness stays: with stiffness 1 / w, ``s_K = 1 / w_parked``, ``s_rot = 1 / w_rot``,
    ``w'_rot / w_rot - 1 = s_rot / (ei_ratio s_K + s_rot - s_K) - 1`` (a tip-compliance picture: the stiffnesses add)."""
    s_k, s_rot = 1.0 / float(w_parked), 1.0 / float(w_rot)
    return s_rot / (float(ei_ratio) * s_k + s_rot - s_k) - 1.0


# ------------------------------------------------------------------------------------------------------------
# sections and Euler-Bernoulli
# ------------------------------------------------------------------------------------------------------------
def ei_flap_min(k6) -> float:
    """EI_flap of a 6x6 section stiffness: the smaller of ``1 / (K^-1)[i, i]`` for the two bending axes i = 3, 4 (0-based), i.e. the bending stiffness after every other resultant is left free."""
    kinv = np.linalg.inv(np.asarray(k6, float))
    return float(min(1.0 / kinv[3, 3], 1.0 / kinv[4, 4]))


def parse_beamdyn_blade(text: str):
    """``(eta, K, M)`` of a BeamDyn blade file: ``eta`` (n,), ``K`` and ``M`` (n, 6, 6), read after the DISTRIBUTED PROPERTIES line (a station = one number, then six rows of K, six rows of M)."""
    lines = text.splitlines()
    start = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln.upper())
    rows = [ln.split() for ln in lines[start + 1 :] if ln.strip()]
    eta, ks, ms = [], [], []
    i = 0
    while i < len(rows):
        if len(rows[i]) != 1:
            raise ValueError(f"expected a station abscissa, got {rows[i][:3]}")
        eta.append(float(rows[i][0]))
        block = rows[i + 1 : i + 13]
        if len(block) != 12 or any(len(r) != 6 for r in block):
            raise ValueError(f"station {len(eta) - 1}: a 6x6 stiffness block and a 6x6 mass block are expected")
        ks.append(np.array(block[:6], float))
        ms.append(np.array(block[6:], float))
        i += 13
    return np.array(eta), np.array(ks), np.array(ms)


def moment_from_loads(z, z_loads, f_loads) -> np.ndarray:
    """Bending moment of point loads ``f_loads`` at ``z_loads`` about each station of the cantilever ``z``: ``M(z) = sum over loads above z of f (z_load - z)``."""
    z, zl, f = np.asarray(z, float), np.asarray(z_loads, float), np.asarray(f_loads, float)
    above = zl[None, :] > z[:, None]
    return np.sum(np.where(above, f[None, :] * (zl[None, :] - z[:, None]), 0.0), axis=1)


def eb_tip_response(z, ei, moment, length: float | None = None) -> float:
    """Tip deflection of a cantilever (Euler-Bernoulli, small slope): ``int (L - z) M / EI dz``, ``L = z[-1]`` unless ``length`` is given."""
    z, ei, m = (np.asarray(v, float) for v in (z, ei, moment))
    big_l = z[-1] if length is None else float(length)
    return float(np.trapezoid((big_l - z) * m / ei, z))


def eb_ratio(z, ei_a, ei_b, moment) -> float:
    """``w_a / w_b - 1`` (fraction) of two beams under the same moment distribution."""
    return eb_tip_response(z, ei_a, moment) / eb_tip_response(z, ei_b, moment) - 1.0


# ------------------------------------------------------------------------------------------------------------
# where along the span
# ------------------------------------------------------------------------------------------------------------
def _at(z, v, zq: float) -> float:
    return float(np.interp(zq, z, v))


def _tip_value(z, w, tip: float) -> float:
    z, w = np.asarray(z, float), np.asarray(w, float)
    slope = float(np.gradient(w, z, edge_order=2)[-1])
    return float(w[-1] + (tip - z[-1]) * slope) if tip > z[-1] else _at(z, w, tip)


def segment_contributions(z, w_a, w_b, edges, tip: float) -> dict:
    """Contribution of each span segment ``[e_k, e_k+1]`` to ``w_a(tip) - w_b(tip)`` of two flap profiles on the grid ``z``:
    ``int (tip - z) (kappa_a - kappa_b) dz = [(tip - z) dtheta]_edges + d w|_edges`` by parts, ``theta = dw/dz`` (second-order central differences).  The segments start at ``edges[0]``: what the two profiles
    already differ by there (displacement ``dw`` and slope ``dtheta`` at ``edges[0]``, carried to the tip by the lever ``tip - edges[0]``) is the ROOT TERM ``root_term = dw(e_0) + (tip - e_0) dtheta(e_0)`` (zero for two
    clamped beams; the shell's clamp region is not a beam's).  ``closure_rel`` = |segments + root term - (w_a - w_b)(tip)| / |(w_a - w_b)(tip)|, the gate G-S as AMENDED (README 3.1); ``closure_rel_segments_only`` is the
    original definition (the segments alone)."""
    z, w_a, w_b = (np.asarray(v, float) for v in (z, w_a, w_b))
    th_a, th_b = np.gradient(w_a, z, edge_order=2), np.gradient(w_b, z, edge_order=2)
    dw, dth = w_a - w_b, th_a - th_b
    edges = [float(e) for e in edges]
    contribs = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        contribs.append((tip - hi) * _at(z, dth, hi) - (tip - lo) * _at(z, dth, lo) + _at(z, dw, hi) - _at(z, dw, lo))
    root = _at(z, dw, edges[0]) + (tip - edges[0]) * _at(z, dth, edges[0])
    target = _tip_value(z, w_a, tip) - _tip_value(z, w_b, tip)
    rel = lambda total: abs(total - target) / abs(target) if target != 0.0 else float("inf")  # noqa: E731
    seg_only, with_root = float(rel(sum(contribs))), float(rel(sum(contribs) + root))
    return {"contributions": contribs, "root_term": float(root), "edges": edges, "tip_difference": target, "closure_rel": with_root, "closure_pass": bool(with_root <= GATE_SEGMENT_CLOSURE_REL),
            "closure_rel_segments_only": seg_only, "closure_pass_segments_only": bool(seg_only <= GATE_SEGMENT_CLOSURE_REL)}


def segment_stiffness_ratio(z, w_a, w_b, edges) -> list:
    """Per span segment, ``EI_a / EI_b`` of two beams under the SAME moment, from their measured flap profiles: ``(theta_b(hi) - theta_b(lo)) / (theta_a(hi) - theta_a(lo))`` with ``theta = dw/dz``
    (the slope change of a segment is the integral of ``M / EI``, so for one ``M`` the ratio of the slope changes is the inverse ratio of the segment stiffnesses)."""
    z, w_a, w_b = (np.asarray(v, float) for v in (z, w_a, w_b))
    th_a, th_b = np.gradient(w_a, z, edge_order=2), np.gradient(w_b, z, edge_order=2)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        out.append((_at(z, th_b, hi) - _at(z, th_b, lo)) / (_at(z, th_a, hi) - _at(z, th_a, lo)))
    return out


def zone_shares(contribs, edges_rr, zones: dict) -> dict:
    """Share of the total of ``contribs`` carried by each zone ``{name: (lo, hi)}`` of r/R; a segment belongs to the zone that holds its midpoint."""
    c = np.asarray(contribs, float)
    e = np.asarray(edges_rr, float)
    mid = 0.5 * (e[:-1] + e[1:])
    total = float(c.sum())
    return {"total": total, "shares": {name: float(c[(mid >= lo) & (mid < hi)].sum() / total) for name, (lo, hi) in zones.items()}}


def zone_class(shares: dict) -> tuple:
    """``(zone, class)``: CARRIES iff one zone has a share >= 0.8, MOSTLY iff >= 0.5, else ``(None, "DISTRIBUTED")``."""
    name = max(shares, key=lambda k: shares[k])
    if shares[name] >= SHARE_CARRIES:
        return name, "CARRIES"
    if shares[name] >= SHARE_MOSTLY:
        return name, "MOSTLY"
    return None, "DISTRIBUTED"


# ------------------------------------------------------------------------------------------------------------
# the split of the rotating ratio (R-2)
# ------------------------------------------------------------------------------------------------------------
def split_terms(r_bare: float, r_eb: float, r_parked: float, r_rot: float) -> dict:
    """README R-2 in percentage points, closing exactly: bare = r_bare, weighting = r_eb - r_bare, response = r_parked - r_eb, centrifugal = r_rot - r_parked (inputs are fractions)."""
    t = {"bare": 100.0 * r_bare, "weighting": 100.0 * (r_eb - r_bare), "response": 100.0 * (r_parked - r_eb), "centrifugal": 100.0 * (r_rot - r_parked)}
    t["total"] = 100.0 * r_rot
    return t


# ------------------------------------------------------------------------------------------------------------
# sensitivity (R-4) and statement (R-5)
# ------------------------------------------------------------------------------------------------------------
def scaled_sensitivity(delta_pp: float, gap_ref: float, gap_new: float) -> float:
    """The L178 (f) sensitivity ``delta_pp`` of a flap field whose tip gap was ``gap_ref`` scaled to a gap ``gap_new`` (same shape, linear in the amplitude)."""
    if gap_ref == 0.0:
        raise ValueError("the reference gap is zero: no scale")
    return float(delta_pp) * float(gap_new) / float(gap_ref)


def scaling_verdict(scaled: float, replay: float) -> dict:
    """The scaled sensitivity holds iff it lies within 25 % of the replayed one (relative to the replay); a zero replay gives no relative scale and is not claimed."""
    if replay == 0.0:
        return {"holds": False, "relative_difference": None}
    rel = abs(scaled - replay) / abs(replay)
    return {"holds": bool(rel <= SCALING_TOLERANCE_REL), "relative_difference": float(rel)}


def statement(r_uniform_vs_deck_pct: float, lc4_pct: float, deck_vs_sonata_pct: float) -> dict:
    """README R-5: INHERITED iff the parked uniform-load ratio against the deck on the L5 mesh is within 1.0 pp of L3's S-2 LC4; the deck -> SONATA part is then the reference change."""
    diff = float(r_uniform_vs_deck_pct) - float(lc4_pct)
    if abs(diff) <= STATEMENT_TOLERANCE_PP + 1e-12:
        text = (f"inherited from L3 rows 38 (S-1 EI_flap) / 39 (S-2 LC4), same finding against the deck: {r_uniform_vs_deck_pct:+.2f} % on the L5 mesh against L3's {lc4_pct:+.2f} % ({diff:+.2f} pp); "
                f"the SONATA reference adds {deck_vs_sonata_pct:+.2f} % (deck vs SONATA, an input difference L3 carries as open)")
        return {"verdict": "INHERITED", "difference_pp": diff, "text": text}
    text = (f"NEW against L3: the parked uniform-load ratio against the deck on the L5 mesh is {r_uniform_vs_deck_pct:+.2f} %, {diff:+.2f} pp from L3's LC4 ({lc4_pct:+.2f} %); "
            f"deck vs SONATA {deck_vs_sonata_pct:+.2f} %")
    return {"verdict": "NEW", "difference_pp": diff, "text": text}


# ------------------------------------------------------------------------------------------------------------
# synthetic strip loads
# ------------------------------------------------------------------------------------------------------------
def synthetic_np(kind: str, lengths, force_n: float = 1.0e6, strip: int | None = None, line_n_per_m: float = 5000.0) -> np.ndarray:
    """Per-unit-length normal load ``Np`` (N/m) of a synthetic case: ``"tip"`` = ``force_n`` on ``strip`` only (``Np_j = F / L_j`` so that ``sum Np L = F``), ``"uniform"`` = ``line_n_per_m`` on every strip."""
    lengths = np.asarray(lengths, float)
    if kind == "tip":
        if strip is None:
            raise ValueError("a tip force needs the strip index")
        out = np.zeros_like(lengths)
        out[strip] = force_n / lengths[strip]
        return out
    if kind == "uniform":
        return np.full_like(lengths, float(line_n_per_m))
    raise ValueError(f"unknown synthetic load {kind!r}")


def outermost_web_strip(regions) -> int:
    """Index of the last strip whose region is not ``None`` (``l5tw_t36_te_mode.strip_regions`` gives ``None`` where the section has no two webs)."""
    idx = [i for i, r in enumerate(regions) if r is not None]
    if not idx:
        raise ValueError("no strip has two webs")
    return idx[-1]


def flap_fraction(resultant_bd) -> float:
    """Flap share of a blade-frame resultant ``(flap, edge, axial)`` (BeamDyn x, y, z): ``|flap| / norm``."""
    v = np.asarray(resultant_bd, float)
    return float(abs(v[0]) / np.linalg.norm(v))


# ------------------------------------------------------------------------------------------------------------
# gates
# ------------------------------------------------------------------------------------------------------------
def repro_gate(new: float, stored: float, tol: float = GATE_REPRO_REL) -> dict:
    """G-R: ``new`` equals the stored value of L180 to a relative ``tol``."""
    rel = abs(float(new) - float(stored)) / abs(float(stored))
    return {"new": float(new), "stored": float(stored), "rel": float(rel), "limit": tol, "pass": bool(rel <= tol)}


def eb_gate(eb_pp: float, reference_pp: float) -> dict:
    """G-E: the helper's prediction (pp) reproduces L23's within 1.0 pp."""
    d = float(eb_pp) - float(reference_pp)
    return {"eb_pp": float(eb_pp), "reference_pp": float(reference_pp), "difference_pp": d, "limit_pp": GATE_EB_PP, "pass": bool(abs(d) <= GATE_EB_PP)}
