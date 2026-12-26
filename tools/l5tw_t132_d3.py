"""L5 T132 (odd/tasks/l5-two-way.md T132, S24, L302; pre-set ``logs/l5_twoway/t132/README.md``): the attribution of row D3 on the T126 fields, N20 and N30.

    predict               (login)  the written predictions from STORED products only -> predictions.json (before the pre-set is hashed)
    shell   --tag n20|n30 (job)    M4: chord-line rotation per strip on the mean field (snapshot participant: skin cut at the strip centres)
    bd      --tag n20|n30 (job)    M3: BeamDyn standalone linear with K(6,6) scaled by the L3 shell / beam ratio, each mesh's own mean nodal loads
    decks   --tag .. --set m1|m34 (login)  fixed-geometry twins: the five missing twist profiles of M1; the M3 / M4 profiles
    of      --tag .. CASE (job)    one OpenFAST twin
    analyze --tag ..      (login)  gates and D rows of the twins
    table                 (login)  M1 orders, M3 fraction, M4 comparison, budget, RULE 5 in both readings -> result.json, tables.md

Every number: corrected mesher f7f18809, runs cut_n20-11800099 / cut_n30-11800097, production read ``flat_cut``, snapshot 137b3dff, reference OpenFAST BeamDyn style 0R; twin D rows in AeroDyn's channels.
Imports the T130 / T93 / T80 / T84 tools and edits none.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
SCRATCH = Path(os.environ.get("SCRATCH", ""))
L5 = REPO / "logs/l5_twoway"
OUT = L5 / "t132"
RUNDIR = SCRATCH / "l5_twoway/t132"
T130 = L5 / "t130"
TAGS = ("n20", "n30")
EPS_D = 0.2  # pp, L185 (1), RULE 2: the resolution of the D rows; no tolerance of this task
R_ROTOR = 120.97
STATIONS = (0.6, 0.8, 0.95)

#: the three increments of the twist chain: N = BDlin - BDnl (the nonlinearity removed), L = box_skin - BDlin (linear section difference), R = flat_cut - box_skin (read)
TERMS = ("N", "L", "R")
ORDERS = list(itertools.permutations(TERMS))


# ---- order combinatorics (pure) -----------------------------------------------------------------------------------------
def key(s) -> str:
    return "+".join(t for t in TERMS if t in s) or "0"


def subsets() -> list:
    return [frozenset(c) for n in range(4) for c in itertools.combinations(TERMS, n)]


def profiles(bdnl, bdlin, box, cut) -> dict:
    """The eight twist profiles: the base (BeamDyn nonlinear) plus every subset of the three increments."""
    bdnl, bdlin, box, cut = (np.asarray(x, float) for x in (bdnl, bdlin, box, cut))
    inc = {"N": bdlin - bdnl, "L": box - bdlin, "R": cut - box}
    return {s: bdnl + sum((inc[t] for t in s), np.zeros_like(bdnl)) for s in subsets()}


def term_values(d: dict, term: str) -> dict:
    """The value of ``term`` = D(S + term) - D(S) for the four subsets S of the other two terms; spread = max - min; mean over the six orders (weights 2 : 1 : 1 : 2)."""
    others = [t for t in TERMS if t != term]
    vals = {}
    for n in range(3):
        for c in itertools.combinations(others, n):
            s = frozenset(c)
            vals[key(s)] = d[s | {term}] - d[s]
    v = list(vals.values())  # order: 0, A, B, A+B
    return {
        "values": vals,
        "spread": max(v) - min(v),
        "mean_over_orders": (2 * v[0] + v[1] + v[2] + 2 * v[3]) / 6.0,
    }


def interactions(d: dict) -> dict:
    """Moebius terms of D over the subset lattice: singles are the values at the base, pairs and the triple are the pure interactions."""
    out = {}
    for s in subsets()[1:]:
        out[key(s)] = sum(
            (-1) ** (len(s) - n) * d[frozenset(c)]
            for n in range(len(s) + 1)
            for c in itertools.combinations(sorted(s), n)
        )
    return out


def order_table(d: dict) -> list:
    out = []
    for o in ORDERS:
        s, vals = frozenset(), {}
        for t in o:
            vals[t] = d[s | {t}] - d[s]
            s = s | {t}
        out.append({"order": "".join(o), "values": vals})
    return out


def judge_range(value: float, lo: float, hi: float) -> dict:
    """Against a written RANGE: HIT iff inside; a MISS carries its signed distance to the nearest end.  No tolerance."""
    lo, hi = min(lo, hi), max(lo, hi)
    miss = 0.0 if lo <= value <= hi else (value - hi if value > hi else value - lo)
    return {
        "value": value,
        "predicted_range": [lo, hi],
        "verdict": "HIT" if miss == 0.0 else "MISS",
        "miss_by": miss,
    }


# ---- the flat cut and the chord line (pure; M4) -------------------------------------------------------------------------
def _cut(coords, corners, span_dir, height: float):
    """The cut of ``section_contour.flat_cut_rotation_operator`` (same crossing rule, same half-segment weights), written again here: edge end nodes ``a, b``, edge parameter ``t``, crossing points, weights."""
    X = np.asarray(coords, float)
    corners = np.asarray(corners, dtype=np.intp).reshape(-1, 4)
    s = np.asarray(span_dir, float) / np.linalg.norm(span_dir)
    cyc = np.where(corners < 0, corners[:, :1], corners)
    dist = (X @ s)[cyc] - float(height)
    below = dist < 0.0
    crossed = below != np.roll(below, -1, axis=1)
    cut = np.flatnonzero(crossed.sum(axis=1) == 2)
    if cut.size < 2:
        return None
    edge = np.array([np.flatnonzero(r) for r in crossed[cut]])
    row = cut[:, None]
    a, b = cyc[row, edge], cyc[row, (edge + 1) % 4]
    da, db = dist[row, edge], dist[row, (edge + 1) % 4]
    t = da / (da - db)
    p = X[a] + t[..., None] * (X[b] - X[a])
    w = np.repeat(0.5 * np.linalg.norm(p[:, 1] - p[:, 0], axis=1), 2)
    return a.ravel(), b.ravel(), t.ravel(), p.reshape(-1, 3), w, s


def _plane_axes(s):
    e = np.eye(3)[int(np.argmin(np.abs(s)))]
    u = np.cross(s, e)
    u /= np.linalg.norm(u)
    return u, np.cross(s, u)  # u x v = s


def affine_cut_rotation(coords, corners, span_dir, height: float, U) -> float | None:
    """The flat-cut functional evaluated directly: (a21 - a12) / 2 of the wall-length weighted affine fit of the in-plane displacement of the cut points [rad]."""
    c = _cut(coords, corners, span_dir, height)
    if c is None:
        return None
    a, b, t, p, w, s = c
    U = np.asarray(U, float)
    up = (1.0 - t)[:, None] * U[a] + t[:, None] * U[b]
    u, v = _plane_axes(s)
    x, y = p @ u, p @ v
    A = (
        np.column_stack([x - (w @ x) / w.sum(), y - (w @ y) / w.sum(), np.ones(len(x))])
        * np.sqrt(w)[:, None]
    )
    cu = np.linalg.lstsq(A, (up @ u) * np.sqrt(w), rcond=None)[0]
    cv = np.linalg.lstsq(A, (up @ v) * np.sqrt(w), rcond=None)[0]
    return float(0.5 * (cv[0] - cu[1]))


def chord_line_operator(
    coords, corners, span_dir, height: float, mode: str = "principal"
) -> dict | None:
    """Rotation about the span of the line through the two END POINTS of the skin cut ``X . span = height``, as a linear functional of the nodal displacement.

    End points, fixed on the REFERENCE cut: ``principal`` = the two cut points (edge crossings) with the smallest and the largest coordinate along the principal axis of the wall-length weighted covariance
    of the cut points (leading-edge and trailing-edge ends of the section); ``farthest`` = the pair of cut points farthest apart.  With c = B - A (in the cut plane) and du = u_B - u_A (linear interpolation
    of the element edge, as the flat cut): rotation = span . (c x du) / |c|^2, the sense of the shell's rotation about +span, the sense of ``flat_cut``.  The cut is perpendicular to the span, so any rigid
    motion reads theta . span exactly and no bending table is removed (as for ``flat_cut``)."""
    c = _cut(coords, corners, span_dir, height)
    if c is None:
        return None
    a, b, t, p, w, s = c
    u, v = _plane_axes(s)
    xy = np.column_stack([p @ u, p @ v])
    if mode == "principal":
        m = xy - (w @ xy) / w.sum()
        axis = np.linalg.eigh(m.T @ (w[:, None] * m))[1][:, -1]
        q = m @ axis
        i, j = int(np.argmin(q)), int(np.argmax(q))
    elif mode == "farthest":
        d2 = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1)
        i, j = (int(k) for k in np.unravel_index(int(np.argmax(d2)), d2.shape))
    else:
        raise ValueError(mode)
    cvec = (xy[j, 0] - xy[i, 0]) * u + (xy[j, 1] - xy[i, 1]) * v
    c2 = float(cvec @ cvec)
    if not c2 > 0.0:
        return None
    g = np.cross(s, cvec) / c2  # rotation = g . (u_B - u_A)
    idx = np.array([a[j], b[j], a[i], b[i]])
    wts = np.array([1.0 - t[j], t[j], -(1.0 - t[i]), -t[i]])
    nodes, inv = np.unique(idx, return_inverse=True)
    gains = np.zeros((len(nodes), 3))
    np.add.at(gains, inv, wts[:, None] * g)
    return {
        "nodes": nodes,
        "gains": gains,
        "end_a": p[i].tolist(),
        "end_b": p[j].tolist(),
        "chord_m": float(np.sqrt(c2)),
        "n_cut_points": int(len(p)),
        "mode": mode,
    }


# ---- BeamDyn blade table, torsion-only prediction (pure; M3) ------------------------------------------------------------
_NUM = re.compile(r"(\S+)(\s*)$")


def _blocks(lines: list) -> list:
    """Line index of the station line (eta) of every station of a BeamDyn blade file: eta, 6 K rows, blank, 6 M rows, blank."""
    start = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    n = int(next(ln for ln in lines if "station_total" in ln).split()[0])
    return [start + 15 * k for k in range(n)]


def read_blade_tables(text: str):
    lines = text.splitlines()
    eta, k, m = [], [], []
    for i in _blocks(lines):
        eta.append(float(lines[i].split()[0]))
        k.append([[float(x) for x in lines[i + 1 + r].split()] for r in range(6)])
        m.append([[float(x) for x in lines[i + 8 + r].split()] for r in range(6)])
    return np.array(eta), np.array(k), np.array(m)


def scale_k66(text: str, ratio_fn) -> str:
    """The blade file with the torsion diagonal K(6,6) (BeamDyn order Fx Fy Fz Mx My Mz) of every station multiplied by ``ratio_fn(eta)``; every other byte unchanged (a ratio of exactly 1 leaves the line untouched)."""
    lines = text.split("\n")
    for i in _blocks(text.splitlines()):
        r = float(ratio_fn(float(lines[i].split()[0])))
        if r != 1.0:
            lines[i + 6] = _NUM.sub(
                lambda mm, r=r: f"{float(mm.group(1)) * r:.16e}{mm.group(2)}", lines[i + 6]
            )
    return "\n".join(lines)


def ratio_profile(etas, ratios, band=None):
    """eta -> ratio: linear interpolation of the station ratios, held at the end stations; with ``band = (lo, hi)`` the ratio is 1 outside the band."""
    etas, ratios = np.asarray(etas, float), np.asarray(ratios, float)

    def f(eta: float) -> float:
        if band is not None and not (band[0] - 1e-12 <= eta <= band[1] + 1e-12):
            return 1.0
        return float(np.interp(eta, etas, ratios))

    return f


def torsion_only_twist_change(z, theta, ratio_fn, z_tip: float) -> np.ndarray:
    """Change of a twist profile if ONLY the torsion stiffness changed and the twist were pure torsion: d theta(z) = int_0^z theta'(s) (1 / ratio(s) - 1) ds (segment midpoints; exact for a uniform ratio)."""
    z, theta = np.asarray(z, float), np.asarray(theta, float)
    mid = 0.5 * (z[1:] + z[:-1]) / z_tip
    inc = np.diff(theta) * np.array([1.0 / ratio_fn(float(e)) - 1.0 for e in mid])
    return np.concatenate([[0.0], np.cumsum(inc)])


# ---- response models of the twins in the twist profile (pure; predictions and the kernel effects) -----------------------
def trapz_weights(z) -> np.ndarray:
    z = np.asarray(z, float)
    w = np.zeros_like(z)
    w[1:] += 0.5 * np.diff(z)
    w[:-1] += 0.5 * np.diff(z)
    return w


def fit_linear_kernel(z, dprofiles, effects) -> np.ndarray:
    """[a0, a1] of effect = int (a0 + a1 x) dtheta dz, x = z / z_tip (the linear kernel of T130 addendum 1); least squares."""
    z = np.asarray(z, float)
    x, w = z / z[-1], trapz_weights(z)
    A = np.array(
        [[float(np.sum(w * x**j * np.asarray(p, float))) for j in range(2)] for p in dprofiles]
    )
    return np.linalg.lstsq(A, np.asarray(effects, float), rcond=None)[0]


def apply_linear_kernel(z, coef, dprofile) -> float:
    z = np.asarray(z, float)
    return float(
        np.sum(trapz_weights(z) * (coef[0] + coef[1] * z / z[-1]) * np.asarray(dprofile, float))
    )


def _quad_features(z, base, prof) -> list:
    z, base, prof = (np.asarray(v, float) for v in (z, base, prof))
    x, w = z / z[-1], trapz_weights(z)
    return [
        float(np.sum(w * (prof - base))),
        float(np.sum(w * x * (prof - base))),
        float(np.sum(w * (prof**2 - base**2))),
    ]


def fit_quadratic_response(z, base, profs, effects) -> np.ndarray:
    """[a0, a1, b0] of D(theta) - D(base) = int [(a0 + a1 x)(theta - base) + b0 (theta^2 - base^2)] dz: the smallest model in which the response is not linear in the twist profile; least squares."""
    return np.linalg.lstsq(
        np.array([_quad_features(z, base, p) for p in profs]),
        np.asarray(effects, float),
        rcond=None,
    )[0]


def apply_quadratic_response(z, coef, base, prof) -> float:
    return float(np.dot(coef, _quad_features(z, base, prof)))


def quadratic_pair_interaction(z, coef, dx, dy) -> float:
    """The pure pair interaction of two increments under the quadratic model: 2 b0 int dx dy dz (independent of the base)."""
    return float(
        2.0 * coef[2] * np.sum(trapz_weights(z) * np.asarray(dx, float) * np.asarray(dy, float))
    )


# ---- stored products ----------------------------------------------------------------------------------------------------
HUB = 3.97
Z_TIP = 117.0
BLADE_0R = L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
D18 = (
    REPO / "logs/sonata_style0/t5/d18.json"
)  # L3: shell S-1 GJ / SONATA style 0 GJ per station (shell N20, 38485 nodes, pre-fix mesher; SONATA mesh 400)
S7_SHELL_OVER_DECK = (
    1.176426  # L133 of l3-v2-closure.md: S-7 twist ratio shell / deck, N20, band 0.2-0.85
)
S7_BD_STYLE0_OVER_DECK = (
    0.9949  # L135 (d): BeamDyn(SONATA style 0, own adhesive) / deck integral, same S-7 load
)
M3_VARIANTS = (
    "A",
    "Ab",
    "B",
)  # A: S-1 station ratios, all stations (primary); Ab: the same inside 0.20-0.85, 1 outside; B: uniform, the S-7 global number


def _j(p):
    return json.loads(Path(p).read_text())


def _w(p: Path, doc) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def m3_ratio(variant: str):
    """GJ_shell / GJ_beam along eta for the three written variants of M3 (README section 4)."""
    st = _j(D18)["pairs"]["shell/s0"]["stations"]
    etas = sorted(float(k) for k in st)
    r = [st[f"{e:.3f}"]["GJ"] for e in etas]
    if variant == "A":
        return ratio_profile(etas, r)
    if variant == "Ab":
        return ratio_profile(etas, r, band=(0.2, 0.85))
    if variant == "B":
        u = (
            S7_BD_STYLE0_OVER_DECK / S7_SHELL_OVER_DECK
        )  # twist ratio shell / BeamDyn(style 0) = 1.1825; stiffness ratio = its inverse
        return lambda eta: u
    raise ValueError(variant)


def stored(tag: str) -> dict:
    """Everything M1 / M3 / M4 read from the stored T130 products of one mesh: twist profiles on the 50 AeroDyn nodes (BEM sense, deg), strip profiles (mesh sense), BeamDyn profiles, twin D rows."""
    import l5tw_t4_shape as S

    fj, fs, bd, tw = (
        _j(T130 / tag / f) for f in ("field.json", "fields.json", "bd_R.json", "twins.json")
    )
    fvc, tvc = (
        _j(T130 / "addendum2" / tag / "fields_vc.json"),
        _j(T130 / "addendum2" / tag / "twins_vc.json"),
    )
    sense = float(fj["config"]["sense_mesh_to_bem"])
    z = np.asarray(fs["none"]["z"], float)
    zb = np.asarray(bd["z"], float)
    lin, nl = (
        np.asarray(bd["cases"][c]["profile"]["rdzr"], float) for c in ("t64_all_lin", "t64_all_nl")
    )
    bdnl = sense * np.asarray(S.shape_at(zb, nl, z), float)
    bdnl[np.isclose(z, 0.0)] = 0.0
    tw_ad = {k: np.asarray(v["tw_ad"], float) for k, v in fs.items()}
    tw_ad["Vc"] = np.asarray(fvc["Vc"]["tw_ad"], float)
    D = {r: {k: v["D"][r] for k, v in tw["runs"].items()} for r in ("D1", "D3")}
    for r in D:
        D[r]["Vc"] = tvc["runs"]["Vc"]["D"][r]
    return {
        "sense": sense,
        "z": z,
        "zb": zb,
        "bd_lin": lin,
        "bd_nl": nl,
        "tw": tw_ad,
        "bdnl_ad": bdnl,
        "D": D,
        "base": {
            k: np.asarray(fs["none"][k], float) for k in ("z", "flap", "edge", "axial", "tw_ad")
        },
        "ref_r": np.asarray(fj["ref_r"], float),
        "strip": {k: np.asarray(v, float) for k, v in fj["profiles_mesh_sense_deg"].items()},
        "strips": {k: np.asarray(v, float) for k, v in fj["strips"].items()},
    }


def m1_profiles(st: dict) -> dict:
    """The eight profiles on the AeroDyn nodes (BEM sense): BDnl = PCHIP of BeamDyn nonlinear's total RDzr, BDlin = the stored V-c twist, box = the stored V-a twist, cut = the stored `none` twist."""
    return profiles(st["bdnl_ad"], st["tw"]["Vc"], st["tw"]["Va"], st["tw"]["none"])


STORED_MEMBER = {
    key(frozenset("N")): "Vc",
    key(frozenset("NL")): "Va",
    key(frozenset("NLR")): "none",
}  # the stored twins that ARE one of the eight profiles
NEW_CASES = {
    "p0": frozenset(),
    "pL": frozenset("L"),
    "pR": frozenset("R"),
    "pNR": frozenset("NR"),
    "pLR": frozenset("LR"),
}


def station(zs, prof, rr: float) -> float:
    return float(np.interp(rr * R_ROTOR - HUB, np.asarray(zs, float), np.asarray(prof, float)))


# ---- predict (login; stored products only) ------------------------------------------------------------------------------
def predict_tag(tag: str) -> dict:
    st = stored(tag)
    z, base = st["z"], st["tw"]["none"]
    P = m1_profiles(st)
    out = {"M1": {}, "M3": {}}
    for row in ("D3", "D1"):
        D = st["D"][row]
        lin = fit_linear_kernel(
            z, [st["tw"][k] - base for k in ("Va", "Vc")], [D[k] - D["none"] for k in ("Va", "Vc")]
        )
        fitset = ("Va", "Vc", "twist", "Vb", "Vab")
        quad = fit_quadratic_response(
            z, base, [st["tw"][k] for k in fitset], [D[k] - D["none"] for k in fitset]
        )
        dq = {s: D["none"] + apply_quadratic_response(z, quad, base, P[s]) for s in subsets()}
        dl = {s: D["none"] + apply_linear_kernel(z, lin, P[s] - base) for s in subsets()}
        out["M1"][row] = {
            "linear_kernel": lin.tolist(),
            "linear_kernel_miss_on_twist_twin": apply_linear_kernel(
                z, lin, st["tw"]["twist"] - base
            )
            - (D["twist"] - D["none"]),
            "quadratic_coef": quad.tolist(),
            "quadratic_fit_residuals": {
                k: apply_quadratic_response(z, quad, base, st["tw"][k]) - (D[k] - D["none"])
                for k in fitset
            },
            "stored_Vab_minus_Va_minus_Vb_plus_none": D["Vab"] - D["Va"] - D["Vb"] + D["none"],
            "terms_linear": {t: term_values(dl, t) for t in TERMS},
            "terms_quadratic": {t: term_values(dq, t) for t in TERMS},
            "interactions_quadratic": interactions(dq),
            "D_pred_quadratic": {key(s): v for s, v in dq.items()},
            "D_pred_linear": {key(s): v for s, v in dl.items()},
        }
        if row == "D3":
            klin = lin
    box_minus_lin = {
        str(rr): station(st["ref_r"] - HUB, st["strip"]["box_skin"], rr)
        - station(st["zb"], st["bd_lin"], rr)
        for rr in STATIONS
    }
    for var in M3_VARIANTS:
        d = torsion_only_twist_change(
            st["zb"], st["bd_lin"], m3_ratio(var), Z_TIP
        )  # mesh sense, deg, BeamDyn nodes
        import l5tw_t4_shape as S

        d_ad = st["sense"] * np.asarray(S.shape_at(st["zb"], d, z), float)
        out["M3"][var] = {
            "dtwist_deg": {str(rr): station(st["zb"], d, rr) for rr in STATIONS},
            "fraction_of_linear_term": {
                str(rr): station(st["zb"], d, rr) / box_minus_lin[str(rr)] for rr in STATIONS
            },
            "dD3_linear_kernel": apply_linear_kernel(z, klin, d_ad),
            "fraction_of_D3_linear_term": apply_linear_kernel(z, klin, d_ad)
            / (st["D"]["D3"]["Va"] - st["D"]["D3"]["Vc"]),
        }
    out["M3"]["linear_term_deg"] = box_minus_lin
    out["M3"]["linear_term_D3"] = st["D"]["D3"]["Va"] - st["D"]["D3"]["Vc"]
    return out


def cmd_predict(a) -> int:
    doc = {t: predict_tag(t) for t in TAGS}
    _w(OUT / "predictions.json", doc)
    for t in TAGS:
        m1, m3 = doc[t]["M1"], doc[t]["M3"]
        print(
            t,
            "D3 lin-kernel miss on `twist`",
            round(m1["D3"]["linear_kernel_miss_on_twist_twin"], 3),
            "quad residuals",
            {k: round(v, 3) for k, v in m1["D3"]["quadratic_fit_residuals"].items()},
        )
        for row in ("D3", "D1"):
            print(
                " ",
                row,
                "stored NxR",
                round(m1[row]["stored_Vab_minus_Va_minus_Vb_plus_none"], 3),
                {
                    x: [round(v, 3) for v in m1[row]["terms_quadratic"][x]["values"].values()]
                    + ["spread", round(m1[row]["terms_quadratic"][x]["spread"], 3)]
                    for x in TERMS
                },
            )
            print(
                "    interactions",
                {k: round(v, 3) for k, v in m1[row]["interactions_quadratic"].items()},
            )
        print(
            "  M3 linear term",
            {k: round(v, 3) for k, v in m3["linear_term_deg"].items()},
            round(m3["linear_term_D3"], 3),
        )
        for var in M3_VARIANTS:
            print(
                "   ",
                var,
                {k: round(v, 3) for k, v in m3[var]["dtwist_deg"].items()},
                "dD3",
                round(m3[var]["dD3_linear_kernel"], 3),
                "frac D3",
                round(m3[var]["fraction_of_D3_linear_term"], 3),
            )
    return 0


# ---- twins: decks (login), runs (job), analysis (login) ------------------------------------------------------------------
def _p(tag: str) -> dict:
    o = OUT / tag
    return {
        "out": o,
        "fields": o / "fields.json",
        "decks": o / "decks.json",
        "twins": o / "twins.json",
        "chord": o / "chord.json",
        "bd": lambda v: o / f"bd_{v}.json",
        "rundir": RUNDIR / tag,
    }


def cmd_decks(a) -> int:
    import l5tw_t4_shape as S
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    p, st = _p(a.tag), stored(a.tag)
    z, sense = st["z"], st["sense"]
    tw = {}
    if a.set == "m1":
        P = m1_profiles(st)
        chk = {
            k: float(np.abs(P[frozenset(s)] - st["tw"][v]).max())
            for k, (s, v) in {
                "N=Vc": ("N", "Vc"),
                "N+L=Va": ("NL", "Va"),
                "N+L+R=none": ("NLR", "none"),
            }.items()
        }
        if max(chk.values()) > 1e-12:
            raise SystemExit(f"the stored twins are not members of the set: {chk}")
        tw = {name: P[s] for name, s in NEW_CASES.items()}
        vb = {
            "pLR_minus_Vb": float(np.abs(P[frozenset("LR")] - st["tw"]["Vb"]).max()),
            "pL_minus_Vab": float(np.abs(P[frozenset("L")] - st["tw"]["Vab"]).max()),
        }
        extra = {
            "stored_members_max_abs_deg": chk,
            "twist_of_new_minus_stored_nl_twins_max_abs_deg": vb,
        }
    else:
        bd = _j(p["bd"]("A"))
        tw["pA"] = sense * np.asarray(
            S.shape_at(
                np.asarray(bd["z"], float),
                np.asarray(bd["cases"]["t64_all_lin"]["profile"]["rdzr"], float),
                z,
            ),
            float,
        )
        ch = _j(p["chord"])
        strips = dict(st["strips"])
        strips["tw_ad"] = st["strips"]["tw_ad"] + sense * (
            np.asarray(ch["chord_principal_deg"], float) - st["strip"]["flat_cut"]
        )
        tw["pC"] = np.asarray(K80.strips_to_ad_field(z, strips)["tw_ad"], float)
        extra = {}
    old_f = _j(p["fields"]) if p["fields"].exists() else {}
    old_d = _j(p["decks"]) if p["decks"].exists() else {}
    for name, prof in tw.items():
        f = SW._copy(st["base"])
        f["tw_ad"] = np.array(prof, float)
        f["tw_ad"][np.isclose(z, 0.0)] = 0.0
        info = SW.build_deck(p["rundir"] / name, f)
        same = {
            fn: bool(
                (p["rundir"] / name / fn).read_bytes()
                == (SCRATCH / "l5_twoway/t130" / a.tag / "none" / fn).read_bytes()
            )
            for fn in (
                "BeamDyn.dat",
                "ElastoDyn.dat",
                "AeroDyn15.dat",
                "run.fst",
                "IEA-15-240-RWT_BeamDyn_blade.dat",
            )
        }
        old_d[name] = {
            "tip": info,
            "blade_sha256": SW._sha(p["rundir"] / name / "IEA-15-240-RWT_AeroDyn15_blade.dat"),
            "other_files_byte_equal_to_stored_none": same,
            **extra,
        }
        old_f[name] = {
            c: np.asarray(f[c]).tolist() for c in ("z", "flap", "edge", "axial", "tw_ad")
        }
        print(
            a.tag,
            name,
            "tip twist",
            round(float(f["tw_ad"][-1]), 4),
            "other files equal to `none`:",
            all(same.values()),
            extra if name == list(tw)[0] else "",
        )
    _w(p["fields"], old_f)
    _w(p["decks"], old_d)
    return 0


def cmd_of(a) -> int:
    import l5tw_t80_reverse_swap as K80

    d = _p(a.tag)["rundir"] / a.case
    if not (d / "run.fst").exists():
        print(a.tag, a.case, "no deck")
        return 2
    subprocess.run(
        ["bash", "-c", f"ulimit -t 3600; nice {K80._t31().OPENFAST} run.fst > run.log 2>&1"],
        cwd=d,
        check=False,
    )  # as l5tw_t130_terms.cmd_of
    tail = (
        (d / "run.log").read_text().strip().splitlines()[-3:]
        if (d / "run.log").exists()
        else ["no log"]
    )
    print(a.tag, a.case, " | ".join(t.strip() for t in tail), flush=True)
    for junk in list(d.glob("*.chkp")) + list(d.glob("*.outb")):
        junk.unlink()
    return 0 if any("terminated normally" in t for t in tail) else 3


def _twin(name: str, rundir: Path, rigid, tw_field) -> dict:
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    flex = K80.case_data(name, rundir)
    rb = K80.build_rebuild(flex, rigid)
    imp = K80.field_imposed_check(
        flex["orientation_deg"]["Theta"],
        rigid["orientation_deg"]["Theta"],
        np.asarray(tw_field, float),
    )
    lag = SW.lag_gate(flex)
    gates = {
        "G-B4'": rb["gate_rebuild"]["pass"],
        "G-field": bool(imp["max_abs_deg"] <= 0.005),
        "lag_net": lag["pass"],
        "window": bool(flex["n_window"] >= 700),
    }  # the four gates of l5tw_t130_terms.cmd_analyze, unchanged
    return {
        "D": rb["D_channel"],
        "D_rebuilt_force_only": rb["D_rebuilt_force_only_nodal"],
        "imposed_max_abs_deg": imp["max_abs_deg"],
        "lag_net": lag["lambda_net"],
        "gates": gates,
        "gates_pass": bool(all(gates.values())),
        "n_window": flex["n_window"],
    }


def cmd_analyze(a) -> int:
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    p = _p(a.tag)
    rigid = K80.case_data("rigid", SW.T80_RIGID.parent)
    fields = _j(p["fields"])
    doc = {"tag": a.tag, "runs": {}, "rigid_source": str(SW.T80_RIGID)}
    for name in fields:
        doc["runs"][name] = (
            _twin(name, p["rundir"], rigid, fields[name]["tw_ad"])
            if (p["rundir"] / name / "run.out").exists()
            else {"missing": True}
        )
    ctl = _twin(
        "Va",
        SCRATCH / "l5_twoway/t130" / a.tag,
        rigid,
        _j(T130 / a.tag / "fields.json")["Va"]["tw_ad"],
    )
    sv = _j(T130 / a.tag / "twins.json")["runs"]["Va"]["D"]
    doc["control_stored_Va_reread"] = {r: ctl["D"][r] - sv[r] for r in ("D1", "D3")}
    _w(p["twins"], doc)
    print(
        a.tag,
        {
            n: ({k: round(v, 4) for k, v in r["D"].items() if k != "D2"}, r["gates_pass"])
            if "D" in r
            else "missing"
            for n, r in doc["runs"].items()
        },
        "control",
        doc["control_stored_Va_reread"],
    )
    return 0


# ---- M4: the chord-line read on the mean field (job, snapshot participant) -----------------------------------------------
RUN = {
    "n20": SCRATCH / "l5_twoway/t126/cut_n20-11800099",
    "n30": SCRATCH / "l5_twoway/t126/cut_n30-11800097",
}
MEANS = {t: L5 / f"t128/cut_{t}/long/means.npz" for t in TAGS}


def cmd_shell(a) -> int:
    import l5tw_t68_span as SP

    proof = {
        m: SP.import_proof(m, a.snap_src)
        for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.fsi_participant")
    }  # FIRST
    import yaml
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config, skin_corner_rows

    import l5tw_t58_axial as T58

    p, run = _p(a.tag), RUN[a.tag]
    cfg_path = run / "case" / "fluid.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    for k in ("config_file", "blade_file"):  # as l5tw_t130_terms.cmd_shell
        if k in cfg and not Path(cfg[k]).is_absolute():
            cfg[k] = str((cfg_path.parent / cfg[k]).resolve())
    if cfg["bem"].get("twist_estimator") != "flat_cut":
        raise SystemExit(f"the case of {run} does not read flat_cut")
    print("mesh params the code builds:", cfg["mesh"]["generator"]["params"], flush=True)
    mesh, viz, ep = cli._build_mesh(cfg, cfg_path)
    part = build_from_config(
        mesh, cfg, viz_mesh=viz, element_properties=cli._effective_element_properties(cfg, ep)
    )
    X = np.asarray(part._ref_coords, float)
    mz = np.load(MEANS[a.tag])
    U = np.asarray(mz["U"][T58.match_nodes(X, mz["X"])], float)
    corners, span = skin_corner_rows(part._mesh), np.asarray(part._span_dir, float)
    fj = _j(T130 / a.tag / "field.json")
    cut_stored, box_stored = (
        np.asarray(fj["profiles_mesh_sense_deg"][e], float) for e in ("flat_cut", "box_skin")
    )
    centres = np.asarray(part._strip_centres, float)
    if (
        len(centres) != len(cut_stored)
        or float(np.abs(np.asarray(part._ref_r, float) - np.asarray(fj["ref_r"], float)).max())
        > 1e-9
    ):
        raise SystemExit(
            "the strips of this participant are not the strips of the stored field.json"
        )
    rows, fallback = {"principal": [], "farthest": [], "affine": [], "chord_m": [], "ends": []}, []
    for k, h in enumerate(centres):
        ops = {
            m: chord_line_operator(X, corners, span, float(h), mode=m) if np.isfinite(h) else None
            for m in ("principal", "farthest")
        }
        aff = affine_cut_rotation(X, corners, span, float(h), U) if np.isfinite(h) else None
        if ops["principal"] is None or k in getattr(part, "flat_cut_fallback_strips", ()):
            fallback.append(k)
            for m in ("principal", "farthest"):
                rows[m].append(float(cut_stored[k]))
            rows["affine"].append(None)
            rows["chord_m"].append(None)
            rows["ends"].append(None)
            continue
        for m in ("principal", "farthest"):
            rows[m].append(float(np.degrees(np.sum(ops[m]["gains"] * U[ops[m]["nodes"]]))))
        rows["affine"].append(float(np.degrees(aff)))
        rows["chord_m"].append([ops["principal"]["chord_m"], ops["farthest"]["chord_m"]])
        rows["ends"].append([ops["principal"]["end_a"], ops["principal"]["end_b"]])
    ctl = [abs(v - float(cut_stored[k])) for k, v in enumerate(rows["affine"]) if v is not None]
    doc = {
        "config": {
            "run": str(run),
            "means": str(MEANS[a.tag]),
            "src": proof,
            "nodes_mesh": int(len(mesh.nodes)),
            "n_skin_elements": int(len(corners)),
            "estimator_of_the_participant": "flat_cut",
            "participant_flat_cut_fallback_strips": list(
                getattr(part, "flat_cut_fallback_strips", ())
            ),
            "mesh_params": cfg["mesh"]["generator"]["params"],
        },
        "ref_r": np.asarray(part._ref_r, float).tolist(),
        "strip_centres": centres.tolist(),
        "fallback_strips_take_stored_flat_cut": fallback,
        "chord_principal_deg": rows["principal"],
        "chord_farthest_deg": rows["farthest"],
        "affine_cut_deg": rows["affine"],
        "chord_m_principal_farthest": rows["chord_m"],
        "ends_principal": rows["ends"],
        "stored_flat_cut_deg": cut_stored.tolist(),
        "stored_box_skin_deg": box_stored.tolist(),
        "control_affine_minus_stored_flat_cut_max_abs_deg": max(ctl),
        "control_worst_strip": int(np.argmax(ctl)),
    }
    _w(p["chord"], doc)
    print(
        a.tag,
        "nodes",
        len(mesh.nodes),
        "fallback",
        fallback,
        "control affine - stored flat_cut max",
        f"{max(ctl):.3e}",
        "stations chord/cut/box",
        {
            rr: [
                round(station(np.asarray(doc["ref_r"]) - HUB, np.asarray(v, float), rr), 4)
                for v in (rows["principal"], cut_stored, box_stored)
            ]
            for rr in STATIONS
        },
        flush=True,
    )
    return 0


# ---- M3: BeamDyn standalone with K(6,6) scaled (job) --------------------------------------------------------------------
def cmd_bd(a) -> int:
    import l5tw_t53_bd as B53
    import l5tw_t68_bd as T68
    import l5tw_t84_bd as T84

    p = _p(a.tag)
    src = BLADE_0R.read_text()
    T68.FIELD_T64 = MEANS[
        a.tag
    ]  # the label "t64" of the unchanged tools = the T126 field of this mesh (as l5tw_t130_terms.cmd_bd)
    ref = np.asarray(
        _j(T130 / a.tag / "bd_R.json")["cases"]["t64_all_lin"]["profile"]["rdzr"], float
    )
    rc = 0
    for var in ("ctl",) + M3_VARIANTS:
        blade = p["out"] / f"blade_{var}.dat"
        blade.parent.mkdir(parents=True, exist_ok=True)
        blade.write_text(scale_k66(src, (lambda eta: 1.0) if var == "ctl" else m3_ratio(var)))
        keep = B53.angles
        try:
            r = T84.cmd_run(
                argparse.Namespace(blade=blade, work=p["rundir"] / f"bd_{var}", out=p["bd"](var))
            )
        finally:
            B53.angles = keep
        doc = _j(p["bd"](var))
        lin = np.asarray(doc["cases"]["t64_all_lin"]["profile"]["rdzr"], float)
        eta, k1, _ = read_blade_tables(blade.read_text())
        _, k0, _ = read_blade_tables(src)
        doc["t132"] = {
            "variant": var,
            "blade": str(blade),
            "blade_sha256": hashlib.sha256(blade.read_bytes()).hexdigest(),
            "byte_equal_to_0R": bool(blade.read_text() == src),
            "k66_ratio_by_station": (k1[:, 5, 5] / k0[:, 5, 5]).tolist(),
            "other_entries_equal": bool(
                np.array_equal(
                    np.delete(k1.reshape(len(eta), 36), 35, axis=1),
                    np.delete(k0.reshape(len(eta), 36), 35, axis=1),
                )
            ),
            "field_labelled_t64": str(MEANS[a.tag]),
            "dtheta_lin_minus_stored_deg": {
                str(rr): station(np.asarray(doc["z"], float), lin - ref, rr) for rr in STATIONS
            },
            "max_abs_lin_minus_stored_deg": float(np.abs(lin - ref).max()),
            "gate_A3": doc["gate_A3_load_identity"]["t64"]["pass"],
        }
        _w(p["bd"](var), doc)
        print(
            a.tag,
            var,
            "rc",
            r,
            {
                k: (round(v, 5) if isinstance(v, float) else v)
                for k, v in doc["t132"].items()
                if k
                in (
                    "byte_equal_to_0R",
                    "other_entries_equal",
                    "max_abs_lin_minus_stored_deg",
                    "gate_A3",
                )
            },
            {k: round(v, 4) for k, v in doc["t132"]["dtheta_lin_minus_stored_deg"].items()},
            flush=True,
        )
        rc = rc or r or (0 if doc["t132"]["gate_A3"] else 6)
    return rc


# ---- table (login) ------------------------------------------------------------------------------------------------------
PRED_SPREAD = {"D3": (0.0, 0.10), "D1": (0.2, 0.5)}  # README section 2, written ranges
PRED_MEAN_D3 = {
    "n20": {"N": 1.87, "L": 2.02, "R": -1.88},
    "n30": {"N": 1.83, "L": 1.92, "R": -1.60},
}  # README section 2, written points
PRED_CLOSURE = {"n20": 0.10, "n30": 0.00}
PRED_M3_A = {
    "0.6": (-0.05, 0.05),
    "0.8": (-0.32, -0.11),
    "D3_fraction": (-0.65, -0.20),
}  # README section 4
SUBSET_CASE = {
    "0": "p0",
    "N": "Vc",
    "L": "pL",
    "R": "pR",
    "N+L": "Va",
    "N+R": "pNR",
    "L+R": "pLR",
    "N+L+R": "none",
}


def _point(value: float, predicted: float) -> dict:
    return {
        "value": value,
        "predicted": predicted,
        "difference": value - predicted,
        "verdict": "HIT" if abs(value - predicted) <= EPS_D else "MISS",
    }


def build_m1(tag: str, st: dict, tw: dict, q0: dict) -> dict:
    out = {}
    for row in ("D3", "D1"):
        Dall = dict(st["D"][row], **{k: v["D"][row] for k, v in tw["runs"].items() if "D" in v})
        d = {s: Dall[SUBSET_CASE[key(s)]] for s in subsets()}
        terms = {t: term_values(d, t) for t in TERMS}
        for t in TERMS:
            terms[t]["spread_vs_prediction"] = judge_range(terms[t]["spread"], *PRED_SPREAD[row])
            terms[t]["order_independent_at_0.2pp"] = bool(terms[t]["spread"] <= EPS_D)
            if row == "D3":
                terms[t]["mean_vs_prediction"] = _point(
                    terms[t]["mean_over_orders"], PRED_MEAN_D3[tag][t]
                )
        out[row] = {
            "D": {key(s): v for s, v in d.items()},
            "case_of_subset": SUBSET_CASE,
            "terms": terms,
            "interactions": interactions(d),
            "orders": order_table(d),
            "total_three_terms": d[frozenset(TERMS)] - d[frozenset()],
            "closure_D(p0)_minus_q0": d[frozenset()] - q0[row],
            "flap_edge_increment_worth": {
                "D(Vb) - D(pLR)": Dall["Vb"] - Dall["pLR"],
                "D(Vab) - D(pL)": Dall["Vab"] - Dall["pL"],
            },
        }
    out["D3"]["closure_vs_prediction"] = _point(
        out["D3"]["closure_D(p0)_minus_q0"], PRED_CLOSURE[tag]
    )
    return out


def build_m3(tag: str, st: dict, tw: dict | None) -> dict:
    import l5tw_t4_shape as S

    p = _p(tag)
    z = st["z"]
    klin = fit_linear_kernel(
        z,
        [st["tw"][k] - st["tw"]["none"] for k in ("Va", "Vc")],
        [st["D"]["D3"][k] - st["D"]["D3"]["none"] for k in ("Va", "Vc")],
    )
    lin_deg = {
        str(rr): station(st["ref_r"] - HUB, st["strip"]["box_skin"], rr)
        - station(st["zb"], st["bd_lin"], rr)
        for rr in STATIONS
    }
    lin_d3 = st["D"]["D3"]["Va"] - st["D"]["D3"]["Vc"]
    out = {"linear_term_deg": lin_deg, "linear_term_D3": lin_d3, "variants": {}}
    for var in ("ctl",) + M3_VARIANTS:
        if not p["bd"](var).exists():
            continue
        doc = _j(p["bd"](var))
        d = np.asarray(doc["cases"]["t64_all_lin"]["profile"]["rdzr"], float) - st["bd_lin"]
        dk = apply_linear_kernel(
            z, klin, st["sense"] * np.asarray(S.shape_at(st["zb"], d, z), float)
        )
        rec = {
            "t132": {k: v for k, v in doc["t132"].items() if k != "k66_ratio_by_station"},
            "dtheta_deg": {str(rr): station(st["zb"], d, rr) for rr in STATIONS},
            "dD3_linear_kernel": dk,
            "fraction_D3_kernel": dk / lin_d3,
        }
        rec["fraction_of_linear_term_deg"] = {
            k: v / lin_deg[k] for k, v in rec["dtheta_deg"].items()
        }
        if var == "A":
            rec["judge"] = {
                k: judge_range(rec["dtheta_deg"][k], *PRED_M3_A[k]) for k in ("0.6", "0.8")
            }
            if tw and "D" in tw["runs"].get("pA", {}):
                rec["twin"] = {
                    "D3(pA)": tw["runs"]["pA"]["D"]["D3"],
                    "dD3": tw["runs"]["pA"]["D"]["D3"] - st["D"]["D3"]["Vc"],
                    "dD1": tw["runs"]["pA"]["D"]["D1"] - st["D"]["D1"]["Vc"],
                    "gates_pass": tw["runs"]["pA"]["gates_pass"],
                }
                rec["twin"]["fraction_D3"] = rec["twin"]["dD3"] / lin_d3
                rec["judge"]["D3_fraction"] = judge_range(
                    rec["twin"]["fraction_D3"], *PRED_M3_A["D3_fraction"]
                )
        out["variants"][var] = rec
    return out


def build_m4(sts: dict, tws: dict) -> dict:
    import l5tw_t4_shape as S

    ch = {t: _j(_p(t)["chord"]) for t in TAGS if _p(t)["chord"].exists()}
    out = {}
    for t, c in ch.items():
        st = sts[t]
        zs = st["ref_r"] - HUB
        prof = {
            "chord": np.asarray(c["chord_principal_deg"], float),
            "chord_farthest": np.asarray(c["chord_farthest_deg"], float),
            "flat_cut": st["strip"]["flat_cut"],
            "box_skin": st["strip"]["box_skin"],
        }
        klin = fit_linear_kernel(
            st["z"],
            [st["tw"][k] - st["tw"]["none"] for k in ("Va", "Vc")],
            [st["D"]["D3"][k] - st["D"]["D3"]["none"] for k in ("Va", "Vc")],
        )
        dk = apply_linear_kernel(
            st["z"],
            klin,
            st["sense"]
            * np.asarray(S.shape_at(zs, prof["chord"] - prof["flat_cut"], st["z"]), float),
        )
        rec = {
            "stations": {
                str(rr): {k: station(zs, v, rr) for k, v in prof.items()} for rr in STATIONS
            },
            "fallback": c["fallback_strips_take_stored_flat_cut"],
            "control_affine_minus_stored_flat_cut_max_abs_deg": c[
                "control_affine_minus_stored_flat_cut_max_abs_deg"
            ],
            "span": {
                "r_over_R": (st["ref_r"] / R_ROTOR).tolist(),
                "chord_minus_flat_cut": (prof["chord"] - prof["flat_cut"]).tolist(),
                "chord_minus_box": (prof["chord"] - prof["box_skin"]).tolist(),
                "flat_cut_minus_box": (prof["flat_cut"] - prof["box_skin"]).tolist(),
            },
            "dD3_chord_instead_of_flat_cut_linear_kernel": dk,
        }
        for s in rec["stations"].values():
            s["chord_minus_box"], s["cut_minus_box"], s["chord_minus_cut"] = (
                s["chord"] - s["box_skin"],
                s["flat_cut"] - s["box_skin"],
                s["chord"] - s["flat_cut"],
            )
            s["ratio"] = s["chord_minus_box"] / s["cut_minus_box"]
            s["P4a"] = bool(s["ratio"] > 1.0)
            s["nearer_to"] = (
                "flat_cut" if abs(s["chord_minus_cut"]) < abs(s["chord_minus_box"]) else "box_skin"
            )
        if tws.get(t) and "D" in tws[t]["runs"].get("pC", {}):
            rec["twin"] = {
                "dD3": tws[t]["runs"]["pC"]["D"]["D3"] - st["D"]["D3"]["none"],
                "dD1": tws[t]["runs"]["pC"]["D"]["D1"] - st["D"]["D1"]["none"],
                "gates_pass": tws[t]["runs"]["pC"]["gates_pass"],
            }
        out[t] = rec
    if len(out) == 2:
        out["mesh_difference"] = {}
        for rr in map(str, STATIONS):
            a, b = out["n20"]["stations"][rr], out["n30"]["stations"][rr]
            md = max(abs(a["chord"] - b["chord"]), abs(a["flat_cut"] - b["flat_cut"]))
            out["mesh_difference"][rr] = {
                "mesh_difference_deg": md,
                "chord_N20_minus_N30": a["chord"] - b["chord"],
                "flat_cut_N20_minus_N30": a["flat_cut"] - b["flat_cut"],
                "production_read_is_chord_line_within_it": {
                    "n20": bool(abs(a["chord_minus_cut"]) <= md),
                    "n30": bool(abs(b["chord_minus_cut"]) <= md),
                },
            }
    return out


def build_budget(tag: str, m1: dict, m3: dict, st: dict) -> dict:
    """The D3 budget of one mesh and RULE 5 in both readings (``l5tw_t130_addendum.clauses``, unedited).  N, L, R enter with their order means."""
    import l5tw_t130_addendum as A

    d3 = _j(T130 / "result.json")[tag]["D"]["D3"]
    g = d3["g"]
    base = {A.short(t["name"]): t["value"] for t in d3["by_reading"]["as_recorded"]["terms"]}
    T = {t: m1["D3"]["terms"][t]["mean_over_orders"] for t in TERMS}
    clo = m1["D3"]["closure_D(p0)_minus_q0"]
    u_inst = (
        st["D"]["D3"]["all"] - d3["q0"]
    )  # stored T130 term; carries the style-2 residual of the `all` twin (labelled)
    tors = (m3["variants"].get("A", {}).get("twin") or {}).get("dD3")
    terms = [
        {
            "name": "I-hand: coupled run - replay of its own mean field",
            "kind": "I",
            "tier": "M",
            "value": base["I-hand"],
        },
        {
            "name": "I-dir: ours dead - ours follower (same field)",
            "kind": "I",
            "tier": "M",
            "value": base["I-dir"],
        },
        {
            "name": "F-aero: ours follower - AeroDyn (thrust)",
            "kind": "F",
            "tier": "M",
            "value": base["F-aero"],
        },
        {
            "name": "F-nl: BeamDyn nonlinear - linear twist (N, order mean)",
            "kind": "F",
            "tier": "M",
            "value": T["N"],
        },
        {
            "name": "I-read: flat_cut - box_skin (R, order mean)",
            "kind": "I",
            "tier": "M",
            "value": T["R"],
        },
    ]
    if tors is None:
        terms.append(
            {
                "name": "U-lin: box_skin - BeamDyn linear (L, order mean)",
                "kind": "U",
                "tier": "M",
                "value": T["L"],
            }
        )
    else:
        terms += [
            {
                "name": "U-lin-GJ: the L3 torsion-stiffness ratio in BeamDyn linear (M3 variant A twin; order-of-magnitude check)",
                "kind": "U",
                "tier": "M",
                "value": tors,
            },
            {
                "name": "U-lin-rest: linear, not torsion stiffness (L - U-lin-GJ)",
                "kind": "U",
                "tier": "M",
                "value": T["L"] - tors,
            },
        ]
    terms.append(
        {
            "name": "U-clo: D(p0) - q0 (BeamDyn nonlinear twist under our loads on our field, against the coupled reference)",
            "kind": "U",
            "tier": "M",
            "value": clo,
        }
    )
    resid = sum(t["value"] for t in terms) - g
    split = bool(abs(clo) <= EPS_D)
    rd = {k: A.clauses(g, EPS_D, terms, split, (), strict=(k == "S")) for k in ("D", "S")}
    a = tors if tors is not None else float("nan")
    parts = {
        "a_linear_torsion_stiffness_L3": a,
        "b_geometric_nonlinearity_BeamDyn": T["N"],
        "c_section_deformability_read": T["R"],
        "d_load_direction": base["I-dir"],
        "d_instrument_U-inst_stored": u_inst,
        "d_engine_F-aero_plus_I-hand": base["F-aero"] + base["I-hand"],
        "e_unattributed_linear_not_torsion": T["L"] - a,
        "e_unattributed_closure_minus_U-inst": clo - u_inst,
    }
    return {
        "g": g,
        "q0": d3["q0"],
        "terms": terms,
        "sum_residual": resid,
        "every_piece_measured_and_within_eps_(closure)": split,
        "readings": {
            k: {
                "class": v["class"],
                "clause": v["clause"],
                "c": v["c"],
                "abs_g_minus_c": v["abs_g_minus_c"],
                "pairs": v["pairs"],
                "hidden": v["hidden"],
                "not_counted": v["not_counted"],
                "failed": {c: A.failed(v, c) for c in ("1", "2", "3", "4a", "4b")},
            }
            for k, v in rd.items()
        },
        "parts_pp": parts,
        "fractions_of_gap": {k: v / g for k, v in parts.items()},
        "parts_sum_minus_g": sum(v for v in parts.values()) - g,
    }


def _f(x, nd=3) -> str:
    return "n/a" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:+.{nd}f}"


def render(doc: dict) -> str:
    L = [
        "# L5 T132 tables (generated by `tools/l5tw_t132_d3.py table`; every number: corrected mesher f7f18809, `flat_cut` runs, 0R; twin D rows = AeroDyn's channels, pp of rigid; N20 / N30 each from its own products)",
        "",
    ]
    for row in ("D3", "D1"):
        L += [
            f"## M1 {row}: value of each term at every subset of the other two (pp)",
            "",
            "| term | mesh | at 0 | at first other | at second other | at both | spread | order mean | spread vs written range | <= 0.2 pp |",
            "|---|---|---|---|---|---|---|---|---|---|",
        ]
        for t in TERMS:
            for tag in TAGS:
                r = doc[tag]["M1"][row]["terms"][t]
                ks = list(r["values"])
                L.append(
                    f"| {t} | {tag} | "
                    + " | ".join(f"{_f(r['values'][k])} ({k})" for k in ks)
                    + f" | {r['spread']:.3f} | {_f(r['mean_over_orders'])} | {r['spread_vs_prediction']['verdict']} {r['spread_vs_prediction']['predicted_range']} | {r['order_independent_at_0.2pp']} |"
                )
        L += [
            "",
            "| mesh | " + " | ".join(SUBSET_CASE) + " | closure D(p0) - q0 |",
            "|---|" + "---|" * 9,
        ]
        for tag in TAGS:
            m = doc[tag]["M1"][row]
            L.append(
                f"| {tag} D | "
                + " | ".join(f"{m['D'][k]:.4f}" for k in SUBSET_CASE)
                + f" | {_f(m['closure_D(p0)_minus_q0'])} |"
            )
            L.append(
                f"| {tag} interactions | - | "
                + " | ".join(_f(m["interactions"][k]) for k in list(SUBSET_CASE)[1:])
                + " | |"
            )
        L += [
            "",
            "Six orders (value of N, L, R in each): "
            + "; ".join(
                f"{tag}: "
                + ", ".join(
                    f"{o['order']} " + "/".join(_f(o["values"][t], 2) for t in TERMS)
                    for o in doc[tag]["M1"][row]["orders"]
                )
                for tag in TAGS
            ),
            "",
        ]
    if "M3" in doc["n20"]:
        L += [
            "## M3: BeamDyn linear with K(6,6) x (GJ shell / GJ beam of L3), change against the stored linear profile (deg, mesh sense)",
            "",
            "| variant | mesh | 0.6 R | 0.8 R | 0.95 R | fraction of the linear term 0.6 / 0.8 | dD3 kernel | dD3 twin | fraction of the D3 linear term |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for var in ("ctl",) + M3_VARIANTS:
            for tag in TAGS:
                r = doc[tag]["M3"]["variants"].get(var)
                if r:
                    tw = r.get("twin", {})
                    L.append(
                        f"| {var} | {tag} | "
                        + " | ".join(_f(r["dtheta_deg"][k], 4) for k in ("0.6", "0.8", "0.95"))
                        + f" | {_f(r['fraction_of_linear_term_deg']['0.6'], 2)} / {_f(r['fraction_of_linear_term_deg']['0.8'], 2)} | {_f(r['dD3_linear_kernel'])} | {_f(tw.get('dD3'))} | kernel {_f(r['fraction_D3_kernel'], 2)}, twin {_f(tw.get('fraction_D3'), 2)} |"
                    )
        L.append("")
    if "n20" in doc.get("M4", {}):
        L += [
            "## M4: chord-line rotation against `flat_cut` and `box_skin` on the same mean field (deg, mesh sense)",
            "",
            "| r/R | mesh | chord (principal) | chord (farthest) | flat_cut | box_skin | chord - box | cut - box | ratio | nearer to | chord - cut |",
            "|---|---|---|---|---|---|---|---|---|---|---|",
        ]
        for rr in map(str, STATIONS):
            for tag in TAGS:
                s = doc["M4"][tag]["stations"][rr]
                L.append(
                    f"| {rr} | {tag} | "
                    + " | ".join(
                        _f(s[k], 4)
                        for k in (
                            "chord",
                            "chord_farthest",
                            "flat_cut",
                            "box_skin",
                            "chord_minus_box",
                            "cut_minus_box",
                        )
                    )
                    + f" | {s['ratio']:.2f} | {s['nearer_to']} | {_f(s['chord_minus_cut'], 4)} |"
                )
        L += [
            "",
            "Mesh difference per station: "
            + "; ".join(
                f"{rr} R: {v['mesh_difference_deg']:.4f} deg, production read is the chord line within it: {v['production_read_is_chord_line_within_it']}"
                for rr, v in doc["M4"].get("mesh_difference", {}).items()
            ),
            "D3 effect of the chord-line twist instead of `flat_cut`: "
            + "; ".join(
                f"{tag}: kernel {_f(doc['M4'][tag]['dD3_chord_instead_of_flat_cut_linear_kernel'])}, twin {_f(doc['M4'][tag].get('twin', {}).get('dD3'))} pp"
                for tag in TAGS
            ),
            "",
        ]
    L += [
        "## D3 budget and RULE 5 (pp; N, L, R = order means)",
        "",
        "| term | kind | N20 | N30 |",
        "|---|---|---|---|",
    ]
    for i, t in enumerate(doc["n20"]["budget"]["terms"]):
        L.append(
            f"| {t['name']} | {t['kind']} | {_f(t['value'], 4)} | {_f(doc['n30']['budget']['terms'][i]['value'], 4)} |"
        )
    L.append(
        f"| gap g (nodal); sum - g | | {_f(doc['n20']['budget']['g'], 4)}; {doc['n20']['budget']['sum_residual']:+.1e} | {_f(doc['n30']['budget']['g'], 4)}; {doc['n30']['budget']['sum_residual']:+.1e} |"
    )
    for k in ("D", "S"):
        L.append(
            f"| Reading {k} | | "
            + " | ".join(
                f"**{doc[tag]['budget']['readings'][k]['class']}** (c {_f(doc[tag]['budget']['readings'][k]['c'])}, abs(g - c) {doc[tag]['budget']['readings'][k]['abs_g_minus_c']:.3f}; pairs {len(doc[tag]['budget']['readings'][k]['pairs'])})"
                for tag in TAGS
            )
            + " |"
        )
    L += ["", "| part of the gap | N20 pp (fraction) | N30 pp (fraction) |", "|---|---|---|"]
    for k in doc["n20"]["budget"]["parts_pp"]:
        L.append(
            f"| {k} | "
            + " | ".join(
                f"{_f(doc[tag]['budget']['parts_pp'][k])} ({_f(doc[tag]['budget']['fractions_of_gap'][k], 2)})"
                for tag in TAGS
            )
            + " |"
        )
    return "\n".join(L) + "\n"


def cmd_table(a) -> int:
    import l5tw_t130_terms as T1

    doc = {
        "rule_sha256": T1.require_rule(),
        "preset": (OUT / "preset_sha256.txt").read_text().splitlines(),
    }
    sts = {t: stored(t) for t in TAGS}
    tws = {t: _j(_p(t)["twins"]) for t in TAGS}
    rows = _j(L5 / "t128/result.json")["rows"]
    for t in TAGS:
        q0 = {r: T1.t128_row(rows, r, t)["q0"] for r in ("D1", "D3")}
        m1, m3 = build_m1(t, sts[t], tws[t], q0), build_m3(t, sts[t], tws[t])
        doc[t] = {
            "M1": m1,
            "M3": m3,
            "budget": build_budget(t, m1, m3, sts[t]),
            "gates": {n: r.get("gates") for n, r in tws[t]["runs"].items()},
            "control_stored_Va_reread": tws[t]["control_stored_Va_reread"],
        }
    doc["M4"] = build_m4(sts, tws)
    _w(OUT / "result.json", doc)
    (OUT / "tables.md").write_text(render(doc))
    print((OUT / "tables.md").read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in CMDS.items():
        s = sub.add_parser(name)
        s.set_defaults(fn=fn)
        if name not in ("predict", "table"):
            s.add_argument("--tag", choices=TAGS, required=True)
        if name in ("shell", "m2"):
            s.add_argument("--snap-src", required=True)
        if name == "decks":
            s.add_argument("--set", choices=("m1", "m34"), required=True)
        if name == "of":
            s.add_argument("case")
    a = ap.parse_args(argv)
    return a.fn(a)


CMDS = {
    "predict": cmd_predict,
    "decks": cmd_decks,
    "of": cmd_of,
    "analyze": cmd_analyze,
    "shell": cmd_shell,
    "bd": cmd_bd,
    "table": cmd_table,
}

if __name__ == "__main__":
    sys.exit(main())
