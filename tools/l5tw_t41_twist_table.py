"""L5 two-way T41 (odd/tasks/l5-two-way.md T41; S18 S5 S16): one same-load twist table at 0.6 / 0.8 / 0.95 R on the N20 field of run 11780239.

Post-processing of EXISTING products only (no coupled run, no BEM run, no source edit).  The criterion is fixed in ``logs/l5_twoway/t41/README.md`` Part A, written before any number
of this tool was computed; the pure functions below implement exactly its rules (tests: ``tools/tests/test_l5tw_t41_twist_table.py``) and ``table`` applies them to the stored products.

Sign and frame: every column is in the MESH sense of the T28 / T33 tables (nose-down negative; ``MESH_SENSE`` = -1 maps the BEM sense, in which AeroDyn ``Theta - BlTwist`` is positive
nose-down, to it).  BeamDyn ``RDzr`` is the Wiener-Milenkovic parameter converted as ``4 atan(c / 4)``.

Run (login node, ~1 min; the OpenFAST ``run.out`` is 118 MB)::

    scripts/aeroenv.sh python -u tools/l5tw_t41_twist_table.py table --out logs/l5_twoway/t41
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
SCRATCH = Path(os.environ.get("SCRATCH", ""))

MESH_SENSE = -1.0  # ``structure_n20.json`` ``sense``: BEM twist change = sense x mesh value, so BEM (nose-down positive) -> mesh (nose-down negative)
FLOOR_DEG = 0.0023  # snapshot-phase spread of the 0.95 R twist (L97 / T33): floor of the stored precision of a shell read
R_ROTOR, R_HUB = 120.97, 3.97  # l5tw_t5_core.R_ROTOR / R_HUB
STATIONS = (0.6, 0.8, 0.95)
ADMISSIBLE = (
    "skin_arc",
    "skin_web",
    "box",
)  # the reads that can feed the BEM (S16); chord line, webs and caps are two-point sub-reads, slab / equal / slab_wall diagnostics
TWO_POINT = ("chord", "web_a", "web_b", "cap_plus", "cap_minus")
DIAGNOSTIC = ("equal", "slab", "slab_wall")


# ---------------------------------------------------------------------------------------------------------------
# pure functions (criterion A.1 / A.2 of the README)
# ---------------------------------------------------------------------------------------------------------------
def half_step(x: float) -> float:
    """Half of the last printed digit of an OpenFAST ``ES10.3E2`` value (4 significant digits): ``0.5 x 10^(floor(log10 |x|) - 3)``; 0 for an exact zero."""
    x = float(x)
    if not math.isfinite(x):
        raise ValueError(f"half_step of a non-finite value {x!r}")
    if x == 0.0:
        return 0.0
    return 0.5 * 10.0 ** (math.floor(math.log10(abs(x))) - 3)


def wm_angle_deg(c):
    """Wiener-Milenkovic parameter to angle [deg]: ``4 atan(c / 4)`` (same as ``l5tw_t5_core.wm_angle_deg``)."""
    return np.degrees(4.0 * np.arctan(np.asarray(c, float) / 4.0))


def wm_angle_deg_slope(c):
    """d angle [deg] / d c of :func:`wm_angle_deg`."""
    return np.degrees(1.0 / (1.0 + (np.asarray(c, float) / 4.0) ** 2))


def bem_to_mesh_deg(x):
    """BEM sense (nose-down positive) to the mesh sense of the T28 / T33 tables (nose-down negative): the one sign flip of the tool."""
    return MESH_SENSE * np.asarray(x, float)


def flap_slope_deg(z, flap):
    """Local slope angle [deg] ``atan(d flap / d z)`` of a flap profile along the span (central differences)."""
    z, flap = np.asarray(z, float), np.asarray(flap, float)
    if z.shape != flap.shape or z.size < 2:
        raise ValueError("flap_slope_deg needs matching profiles of at least two points")
    return np.degrees(np.arctan(np.gradient(flap, z)))


def flap_slope_from_curve(curve_deg, blcrvang_deg):
    """AeroDyn node slope change: flexible-run ``Curve`` minus the deck's ``BlCrvAng`` [deg] (measure S1 of the README)."""
    return np.asarray(curve_deg, float) - np.asarray(blcrvang_deg, float)


def projection_prediction(rdzr_deg, slope_deg):
    """Offset predicted by the 1 / cos(flap slope) projection: ``RDzr (1 / cos(phi) - 1)`` [deg]; no free coefficient."""
    cphi = np.cos(np.radians(np.asarray(slope_deg, float)))
    if np.any(np.abs(cphi) < 1e-9):
        raise ValueError("a slope of 90 deg has no projection")
    return np.asarray(rdzr_deg, float) * (1.0 / cphi - 1.0)


def offset_budget(theta_deg, c_rdzr, curve_deg, slope_deg, slope_extra_deg, interp_spread_deg):
    """Worst-case precision of (offset - prediction) at a station: hs(Theta) + |d angle / d c| hs(c) + |d prediction / d phi| (hs(Curve) + slope_extra) + interpolation spread [deg].

    ``slope_extra_deg`` is 0 for the AeroDyn slope (S1: the only printed term is ``Curve``) and the slope error of the quantised flap profile for S2.
    """
    rd = float(wm_angle_deg(c_rdzr))
    phi = math.radians(float(slope_deg))
    dpred = abs(rd) * math.sin(phi) / math.cos(phi) ** 2
    return (
        half_step(theta_deg)
        + float(wm_angle_deg_slope(c_rdzr)) * half_step(c_rdzr)
        + dpred * math.radians(half_step(curve_deg) + float(slope_extra_deg))
        + float(interp_spread_deg)
    )


def h1a_status(offset, predicted, budget) -> str:
    """``pass`` iff |offset - predicted| <= budget at EVERY station, ``partly`` at some, ``fail`` at none (A.2 (i))."""
    offset, predicted, budget = (np.asarray(v, float) for v in (offset, predicted, budget))
    if offset.size == 0 or not (offset.shape == predicted.shape == budget.shape):
        raise ValueError("h1a_status needs matching, non-empty station arrays")
    ok = np.abs(offset - predicted) <= budget
    return "pass" if ok.all() else ("partly" if ok.any() else "fail")


def h1a_combined(s1: str, s2: str | None) -> str:
    """The hypothesis passes only if it passes with every slope measure given; ``fail`` only if it fails with all; ``None`` (a measure not available) is ignored."""
    given = [s for s in (s1, s2) if s is not None]
    if all(s == "pass" for s in given):
        return "pass"
    return "fail" if all(s == "fail" for s in given) else "partly"


def mesh_band(a: float, b: float, floor: float = FLOOR_DEG) -> float:
    """Mesh band of a read: ``max(|a - b|, floor)`` [deg]."""
    return max(abs(float(a) - float(b)), float(floor))


def verdict(read: float, ref: float, band: float, extra: float = 0.0) -> dict:
    """INSIDE iff ``|read - ref| <= band + extra``; also D, D in % of |ref| and in multiples of the band."""
    if band < 0.0 or extra < 0.0:
        raise ValueError("band and extra must be non-negative")
    d = float(read) - float(ref)
    tol = band + extra
    return {
        "D": d,
        "pct_of_ref": 100.0 * d / abs(ref) if ref else float("nan"),
        "multiple_of_band": abs(d) / band if band > 0.0 else float("inf") if d else 0.0,
        "tolerance": tol,
        "inside": bool(abs(d) <= tol),
    }


def mesh_robust(d: float, next_band: float | None):
    """An INSIDE verdict is mesh-robust iff |D| is also within the N30 - N40 difference of the same read; ``None`` when that difference is not stored."""
    return None if next_band is None else bool(abs(d) <= next_band)


def pick_read(candidates: dict) -> str | None:
    """Among ``{name: (D, band)}`` the INSIDE read with the smallest |D| / band (the band is positive by construction); ``None`` when none is inside."""
    inside = {k: abs(d) / b for k, (d, b) in candidates.items() if abs(d) <= b}
    return min(inside, key=inside.get) if inside else None


def chain(production: float, read_r, f2: float, f3: float, f3_ad: float, of: float) -> dict:
    """Exact residual chain of A.2 (iii) [deg]: gap = production - OF = read + structure_linear + nonlinearity + load + closure.

    ``read_r`` is the matched admissible read (INSIDE F2); ``None`` carries (production - F2) whole as ``read_plus_structure_linear``.
    """
    terms = {}
    if read_r is None:
        terms["read_plus_structure_linear"] = production - f2
    else:
        terms["read"] = production - read_r
        terms["structure_linear"] = read_r - f2
    terms["nonlinearity"] = f2 - f3
    terms["load"] = f3 - f3_ad
    terms["closure"] = f3_ad - of
    gap = production - of
    return {
        "gap": gap,
        "pct_gap_of_ref": 100.0 * gap / abs(of),
        "terms": terms,
        "pct_of_ref": {k: 100.0 * v / abs(of) for k, v in terms.items()},
        "sum_check": sum(terms.values()) - gap,
    }


def h1b_outcome(
    prod_outside_f2: bool,
    prod_outside_f3: bool,
    admissible_inside_f2: bool,
    read_term: float,
    band_production: float,
    f2: float,
    f3: float,
    c: float,
    s: float,
) -> dict:
    """H1b rule of A.2: (a) production OUTSIDE F2 and F3, (b) an admissible read INSIDE F2, (c) |production - R| > band of production, (d) F2 and F3 lie between the cap-only and the loaded production."""
    lo, hi = min(c, s), max(c, s)
    cond = {
        "a": bool(prod_outside_f2 and prod_outside_f3),
        "b": bool(admissible_inside_f2),
        "c": bool(abs(read_term) > band_production),
        "d": bool(lo <= f2 <= hi and lo <= f3 <= hi),
    }
    return {"conditions": cond, "isolated": all(cond.values())}


def h1c_outcome(admissible_inside_f2: bool, smallest_abs_d: float) -> dict:
    """H1c rule of A.2: a structural difference at fixed load is SHOWN iff no admissible read is INSIDE F2; the residual is then the smallest |D|."""
    shown = not admissible_inside_f2
    return {"shown": shown, "residual_deg": float(smallest_abs_d) if shown else None}


def definition_spread(reads: dict, gap: float, h1a: str) -> dict:
    """'Definition spread >= gap' (a declaration, not an isolation): max - min of the admissible reads on the same field >= |gap| and (i) not passing."""
    v = [x for x in reads.values() if np.isfinite(x)]
    spread = max(v) - min(v)
    return {
        "spread_deg": spread,
        "gap_deg": gap,
        "declared": bool(spread >= abs(gap) and h1a != "pass"),
    }


def project_read(value_deg, slope_deg):
    """A global-z read divided by cos(flap slope of its own field): the angle about the deformed axis if the read is the span component of the rotation."""
    cphi = np.cos(np.radians(np.asarray(slope_deg, float)))
    if np.any(np.abs(cphi) < 1e-9):
        raise ValueError("a slope of 90 deg has no projection")
    return np.asarray(value_deg, float) / cphi


def station_summary(rr, offset, predicted, budget, x: float) -> dict:
    """The (i) test at a station between AeroDyn nodes: linear read of offset and prediction, the LARGER budget of the two bracketing nodes (conservative)."""
    rr = np.asarray(rr, float)
    if not rr[0] <= x <= rr[-1]:
        raise ValueError(f"station {x} lies outside the nodes {rr[0]:.3f}..{rr[-1]:.3f}")
    off, pred = float(np.interp(x, rr, offset)), float(np.interp(x, rr, predicted))
    j = int(np.clip(np.searchsorted(rr, x), 1, len(rr) - 1))
    bud = float(max(np.asarray(budget, float)[j - 1], np.asarray(budget, float)[j]))
    return {
        "offset_deg": off,
        "predicted_deg": pred,
        "residual_deg": off - pred,
        "budget_deg": bud,
        "within_budget": bool(abs(off - pred) <= bud),
    }


def station_z(x: float) -> float:
    """Blade z [m] of the station r/R = ``x`` (hub datum)."""
    return x * R_ROTOR - R_HUB


def nearest_index(z, z0: float) -> int:
    """Index of the sample of ``z`` nearest to ``z0`` (first on a tie)."""
    return int(np.argmin(np.abs(np.asarray(z, float) - z0)))


def strip_station(ref_r, deg, x: float, r_rotor: float = R_ROTOR) -> float:
    """Own-ring station value: linear read of a strip profile at ``r = x R`` (as ``l5tw_t33_twist_diag.profile_compare``)."""
    return float(np.interp(x * r_rotor, np.asarray(ref_r, float), np.asarray(deg, float)))


def interp_spread(z, y, z0: float) -> float:
    """|linear - pchip| interpolation of ``y(z)`` at ``z0``: the part of the budget that comes from sampling a profile between its nodes."""
    from scipy.interpolate import PchipInterpolator

    z, y = np.asarray(z, float), np.asarray(y, float)
    return abs(float(np.interp(z0, z, y)) - float(PchipInterpolator(z, y)(z0)))


# ---------------------------------------------------------------------------------------------------------------
# products (existing, read-only)
# ---------------------------------------------------------------------------------------------------------------
L = REPO / "logs/l5_twoway"
OF_FLEX = SCRATCH / "l5_twoway/t5d/of_flex/run.out"
AD_BLADE = SCRATCH / "l5_twoway/t3/common/IEA-15-240-RWT_AeroDyn15_blade.dat"
CROSS = L / "t24/tight60_false_cross.json"
# field tag -> (directory of the pair holding its profiles / field json, mesh key in the pair, 'rot20_deg' or 'rot30_deg' of that pair's field.json)
SOURCES = {
    "n20": (L / "t33", "n20", "rot20_deg"),
    "n30": (L / "t33", "n30", "rot30_deg"),
    "n20s": (L / "t35/pair_n20s_n30s", "n20s", "rot20_deg"),
    "n30s": (L / "t35/pair_n20s_n30s", "n30s", "rot30_deg"),
    "n40s": (L / "t35/pair_n30s_n40s", "n40s", "rot30_deg"),
    "n20c": (L / "t36/pair_n20c_n20s", "n20c", "rot20_deg"),
    "n30c": (L / "t36/pair_n30c_n30s", "n30c", "rot20_deg"),
    "n40c": (L / "t36/pair_n40c_n40s", "n40c", "rot20_deg"),
}


def load_reads(tag: str) -> dict:
    """Every read of one field at the three stations (mesh sense, deg): ring estimators by own-ring strip value, slab by the 0.5 m slab profile, two-point segments at the nearest ring height."""
    d, mesh, rot = SOURCES[tag]
    prof = json.loads((d / "profiles.json").read_text())["meshes"][mesh]
    fld = json.loads((d / "field.json").read_text())["material_points"]
    ref_r = np.array(prof["strips"]["ref_r"])
    out: dict = {}
    for est, arr in prof["strips"]["deg"].items():
        if est in ("slab", "slab_wall"):
            zs, w = (
                np.array(prof["slab"]["z"]),
                np.array(prof["slab"]["w_deg" if est == "slab" else "w_wall_deg"])[:, 2],
            )
            out[est] = {str(x): float(np.interp(station_z(x), zs, w)) for x in STATIONS}
        else:
            out[est] = {str(x): strip_station(ref_r, np.array(arr, float), x) for x in STATIONS}
    z = np.array(fld["z"])
    if "rot_deg" in fld:  # T35 / T36 pair format: keyed by the mesh tag
        rot_d, u_d = fld["rot_deg"][mesh], fld["U_bd_m"][mesh]
    else:  # T33 format: ``rot20_deg`` / ``rot30_deg`` of the pair (n20, n30); ``U20_bd_m`` is the N20 field
        rot_d, u_d = fld[rot], fld["U20_bd_m"]
    for seg in TWO_POINT:
        a = np.array(rot_d[seg], float)
        out[seg] = {str(x): float(a[nearest_index(z, station_z(x))]) for x in STATIONS}
    if (
        tag == "n30"
    ):  # the T33 file holds the N30 displacement only as a difference to N20: no slope read for it
        out["_flap_slope_deg"] = None
    else:
        flap = np.mean([np.array(u_d[k], float)[0] for k in u_d], axis=0)
        sl = flap_slope_deg(z, flap)
        out["_flap_slope_deg"] = {
            str(x): float(sl[nearest_index(z, station_z(x))]) for x in STATIONS
        }
    return out


def load_openfast() -> dict:
    """OpenFAST flexible run (T5d ``of_flex``): AeroDyn node channels and BeamDyn node RDzr / TDxr, last-revolution means (``l5tw_t5d_defs.of_means``), plus the deck BlCrvAng."""
    import l5tw_t5d_defs as D

    of = D.of_means(OF_FLEX)
    bl = np.array(
        [[float(v) for v in ln.split()[:6]] for ln in AD_BLADE.read_text().splitlines()[6:56]]
    )
    ad = of["ad"]
    return {
        "z_qp": np.array(of["z_qp"]),
        "rdzr_deg": np.array(of["bd"]["rdzr_deg"]),
        "flap": np.array(of["bd"]["flap"]),
        "z_ad": np.array(ad["BlSpn"]),
        "theta": np.array(ad["Theta"]),
        "curve": np.array(ad["Curve"]),
        "bltwist": np.array(ad["BlTwist"]),
        "blcrvang": bl[:, 3],
        "tip": of["tip"],
    }


def h1a_nodes(of: dict, slope: str) -> dict:
    """The (i) test at every AeroDyn node with r/R >= 0.5, mesh sense; ``slope`` = ``S1`` (AeroDyn Curve - BlCrvAng) or ``S2`` (BeamDyn flap profile)."""
    z, zq = of["z_ad"], of["z_qp"]
    rd_lin = np.interp(z, zq, of["rdzr_deg"])  # mesh sense (negative nose-down)
    c_qp = 4.0 * np.tan(np.radians(of["rdzr_deg"]) / 4.0)
    theta_eff = of["theta"] - of["bltwist"]  # BEM sense
    offset = bem_to_mesh_deg(theta_eff) - rd_lin
    s1 = flap_slope_from_curve(of["curve"], of["blcrvang"])
    s2_qp = flap_slope_deg(zq, of["flap"])
    hs_flap = np.array(
        [half_step(v) for v in of["flap"]]
    )  # worst-case slope error of the quantised flap profile (central difference), rad -> deg
    err = np.empty_like(hs_flap)
    err[1:-1] = (hs_flap[2:] + hs_flap[:-2]) / (zq[2:] - zq[:-2])
    err[0], err[-1] = (
        (hs_flap[1] + hs_flap[0]) / (zq[1] - zq[0]),
        (hs_flap[-1] + hs_flap[-2]) / (zq[-1] - zq[-2]),
    )
    s2_err_qp = np.degrees(err)
    s2 = np.interp(z, zq, s2_qp)
    s2_err = np.interp(z, zq, s2_err_qp)
    phi = s1 if slope == "S1" else s2
    rr = (z + R_HUB) / R_ROTOR
    rows = []
    for j in np.flatnonzero(rr >= 0.5):
        c_j = float(np.interp(z[j], zq, c_qp))
        bud = offset_budget(
            of["theta"][j],
            c_j,
            of["curve"][j],
            phi[j],
            0.0 if slope == "S1" else s2_err[j],
            interp_spread(zq, of["rdzr_deg"], z[j]),
        )
        pred = float(projection_prediction(rd_lin[j], phi[j]))
        rows.append(
            {
                "r_over_R": float(rr[j]),
                "z": float(z[j]),
                "rdzr_mesh_deg": float(rd_lin[j]),
                "theta_eff_mesh_deg": float(bem_to_mesh_deg(theta_eff[j])),
                "offset_deg": float(offset[j]),
                "ratio_theta_over_rdzr": float(bem_to_mesh_deg(theta_eff[j]) / rd_lin[j])
                if rd_lin[j]
                else float("nan"),
                "slope_S1_deg": float(s1[j]),
                "slope_S2_deg": float(s2[j]),
                "one_over_cos_S1": float(1.0 / math.cos(math.radians(s1[j]))),
                "one_over_cos_S2": float(1.0 / math.cos(math.radians(s2[j]))),
                "predicted_deg": pred,
                "residual_deg": float(offset[j] - pred),
                "budget_deg": float(bud),
                "within_budget": bool(abs(offset[j] - pred) <= bud),
            }
        )
    status = h1a_status(
        [r["offset_deg"] for r in rows],
        [r["predicted_deg"] for r in rows],
        [r["budget_deg"] for r in rows],
    )
    return {"slope": slope, "rows": rows, "status": status}


def cmd_table(a) -> int:
    of = load_openfast()
    h1a = {s: h1a_nodes(of, s) for s in ("S1", "S2")}
    combined = h1a_combined(h1a["S1"]["status"], h1a["S2"]["status"])
    cross = json.loads(CROSS.read_text())
    bd = cross["bd"]
    zst = {str(x): station_z(x) for x in STATIONS}
    ref = {
        "F2": {str(x): bd["up4_ours_lin"][f"twist_{x}"] for x in STATIONS},
        "F3": {str(x): bd["up4_ours_nl"][f"twist_{x}"] for x in STATIONS},
        "F2_ad": {str(x): bd["up4_ad_lin"][f"twist_{x}"] for x in STATIONS},
        "F3_ad": {str(x): bd["up4_ad_nl"][f"twist_{x}"] for x in STATIONS},
        "OF_RDzr": {str(x): cross["openfast_common"][f"twist_{x}"] for x in STATIONS},
    }
    zq = np.array(of["z_qp"])
    ref["OF_RDzr_reread"] = {k: float(np.interp(zst[k], zq, of["rdzr_deg"])) for k in zst}
    ref["AeroDyn_effective"] = {
        k: float(np.interp(zst[k], of["z_ad"], bem_to_mesh_deg(of["theta"] - of["bltwist"])))
        for k in zst
    }
    prof = {n: np.array(bd[n]["profile"]["twist_deg"]) for n in ("up4_ours_lin", "up4_ours_nl")}
    zb = {n: np.array(bd[n]["profile"]["z"]) for n in prof}
    bd_slope = {
        n: {
            k: float(
                flap_slope_deg(zb[n], np.array(bd[n]["profile"]["flap"]))[
                    nearest_index(zb[n], zst[k])
                ]
            )
            for k in zst
        }
        for n in prof
    }
    s1_st = {
        k: float(np.interp(zst[k], of["z_ad"], flap_slope_from_curve(of["curve"], of["blcrvang"])))
        for k in zst
    }
    reads = {t: load_reads(t) for t in SOURCES}
    out: dict = {
        "stations": list(map(str, STATIONS)),
        "reference": ref,
        "bd_flap_slope_deg": bd_slope,
        "ad_slope_S1_deg": s1_st,
        "h1a": {
            "combined": combined,
            **{
                s: {
                    "status": h1a[s]["status"],
                    "n_nodes": len(h1a[s]["rows"]),
                    "n_inside": sum(r["within_budget"] for r in h1a[s]["rows"]),
                }
                for s in h1a
            },
        },
        "h1a_nodes": h1a,
        "reads": reads,
    }
    # (ii) verdict rows
    ver: dict = {}
    names = list(ADMISSIBLE) + list(TWO_POINT) + list(DIAGNOSTIC)
    for st in map(str, STATIONS):
        for name in names:
            row = {}
            vals = {t: reads[t][name][st] for t in SOURCES if name in reads[t]}
            band_s = mesh_band(vals["n20s"], vals["n30s"])
            nxt_s = abs(vals["n30s"] - vals["n40s"])
            for f in ("F2", "F3"):
                v = verdict(vals["n20"], ref[f][st], band_s)
                v["robust"] = mesh_robust(v["D"], nxt_s) if v["inside"] else None
                row[f] = v
            row["band_s_20_30"], row["band_coupled_20_30"], row["band_s_30_40"] = (
                band_s,
                abs(vals["n20"] - vals["n30"]),
                nxt_s,
            )
            row["value"] = {t: vals[t] for t in ("n20", "n30", "n20s", "n30s", "n40s")}
            ver.setdefault(st, {})[name] = row
            # the cap-only field: same read on n20c, tolerance + the load mismatch of the production read (n20s vs n20)
            if name != "box" or not np.isnan(reads["n20c"][name][st]):
                vc = {t: reads[t][name][st] for t in ("n20c", "n30c", "n40c")}
                extra = abs(reads["n20s"]["skin_arc"][st] - reads["n20"]["skin_arc"][st])
                bc = mesh_band(vc["n20c"], vc["n30c"])
                rc = {f: verdict(vc["n20c"], ref[f][st], bc, extra) for f in ("F2", "F3")}
                for f in rc:
                    rc[f]["robust"] = (
                        mesh_robust(rc[f]["D"], abs(vc["n30c"] - vc["n40c"]))
                        if rc[f]["inside"]
                        else None
                    )
                ver[st].setdefault("cap_only", {})[name] = {
                    **rc,
                    "value": vc,
                    "band_20_30": bc,
                    "load_tolerance": extra,
                }
    out["verdicts"] = ver
    # (iii) chain, H1b, H1c and the definition spread at every station (the verdict is 0.95 R)
    out["stations_h1a"] = {
        str(x): station_summary(
            [r["r_over_R"] for r in h1a["S1"]["rows"]],
            [r["offset_deg"] for r in h1a["S1"]["rows"]],
            [r["predicted_deg"] for r in h1a["S1"]["rows"]],
            [r["budget_deg"] for r in h1a["S1"]["rows"]],
            x,
        )
        for x in STATIONS
    }
    out["chain"], out["h1b"], out["h1c"], out["definition_spread"] = {}, {}, {}, {}
    for st in map(str, STATIONS):
        cand = {n: (ver[st][n]["F2"]["D"], ver[st][n]["band_s_20_30"]) for n in ADMISSIBLE}
        picked = pick_read(cand)
        prod = reads["n20"]["skin_arc"][st]
        r_val = None if picked is None else reads["n20"][picked][st]
        ch = chain(prod, r_val, ref["F2"][st], ref["F3"][st], ref["F3_ad"][st], ref["OF_RDzr"][st])
        gap_eff = prod - ref["AeroDyn_effective"][st]
        out["chain"][st] = {
            "picked_read": picked,
            **ch,
            "reference_definition_term_deg": ref["AeroDyn_effective"][st] - ref["OF_RDzr"][st],
            "gap_vs_AeroDyn_effective_deg": gap_eff,
            "pct_gap_vs_AeroDyn_effective": 100.0 * gap_eff / abs(ref["AeroDyn_effective"][st]),
        }
        if picked:
            out["h1b"][st] = h1b_outcome(
                not ver[st]["skin_arc"]["F2"]["inside"],
                not ver[st]["skin_arc"]["F3"]["inside"],
                True,
                ch["terms"]["read"],
                ver[st]["skin_arc"]["band_s_20_30"],
                ref["F2"][st],
                ref["F3"][st],
                reads["n20c"]["skin_arc"][st],
                prod,
            )
        else:
            out["h1b"][st] = {"conditions": {"b": False}, "isolated": False}
        out["h1c"][st] = {
            **h1c_outcome(picked is not None, min(abs(c[0]) for c in cand.values())),
            "smallest_abs_d_read": min(cand, key=lambda n: abs(cand[n][0])),
        }
        out["definition_spread"][st] = definition_spread(
            {n: reads["n20"][n][st] for n in ADMISSIBLE}, ch["gap"], combined
        )
    # with and without the 1 / cos(flap slope) projection, each read with the slope of its OWN field
    shell_slope = reads["n20"]["_flap_slope_deg"]
    cols = {
        "production (N20)": ({st: reads["n20"]["skin_arc"][st] for st in zst}, shell_slope),
        "skin_web (N20)": ({st: reads["n20"]["skin_web"][st] for st in zst}, shell_slope),
        "box (N20)": ({st: reads["n20"]["box"][st] for st in zst}, shell_slope),
        "BeamDyn F2": (ref["F2"], bd_slope["up4_ours_lin"]),
        "BeamDyn F3": (ref["F3"], bd_slope["up4_ours_nl"]),
        "OpenFAST RDzr": (ref["OF_RDzr"], s1_st),
    }
    out["projection"] = {
        name: {
            st: {
                "as_read": v[st],
                "slope_deg": sl[st],
                "divided_by_cos": float(project_read(v[st], sl[st])),
            }
            for st in zst
        }
        for name, (v, sl) in cols.items()
    }
    out["projection"][
        "AeroDyn effective (Theta - BlTwist; already about the deformed axis, not projected)"
    ] = {
        st: {
            "as_read": ref["AeroDyn_effective"][st],
            "slope_deg": s1_st[st],
            "divided_by_cos": ref["AeroDyn_effective"][st],
        }
        for st in zst
    }
    # closures of the inputs against the stored products (nothing is recomputed from them)
    strips = json.loads((L / "t31/strips.json").read_text())
    tw = strips["twist_change_BEM_sense_deg"]
    rr_nodes = np.array(strips["rr_nodes"])
    rd_nodes = np.interp(of["z_ad"], zq, of["rdzr_deg"])
    sel = rr_nodes >= 0.5
    out["checks"] = {
        "theta_minus_bltwist_vs_t31_strips_max_abs_deg": float(
            np.abs(
                (of["theta"] - of["bltwist"]) - np.array(tw["AeroDyn_Theta_minus_BlTwist"])
            ).max()
        ),
        "t31_F4_fed_plus_rdzr_mesh_max_abs_deg_r_ge_0.5": float(
            np.abs(np.array(tw["F4_fed_to_ours"])[sel] + rd_nodes[sel]).max()
        ),
        "bd_station_vs_profile_interp_max_abs_deg": float(
            max(
                abs(ref[f][st] - float(np.interp(zst[st], zb[n], prof[n])))
                for f, n in (("F2", "up4_ours_lin"), ("F3", "up4_ours_nl"))
                for st in zst
            )
        ),
        "production_n20_0.95_interp_vs_t28_csv_deg": float(
            reads["n20"]["skin_arc"]["0.95"] - (-4.2702)
        ),
        "AeroDyn_effective_vs_t28_report_deg": {
            st: float(ref["AeroDyn_effective"][st] - v)
            for st, v in (("0.6", -0.976), ("0.8", -2.541), ("0.95", -3.847))
        },
    }
    # loads: T33 static read swaps on the N20 field (existing)
    b = json.loads((L / "t33/bem.json").read_text())["variants"]
    base = b["n20 field, n20 production twist"]
    out["loads_pp"] = {
        k: {
            "thrust_pp": b[f"n20 field, n20 {k} twist"]["delta_pct"]["thrust"]
            - base["delta_pct"]["thrust"],
            "power_pp": b[f"n20 field, n20 {k} twist"]["delta_pct"]["power"]
            - base["delta_pct"]["power"],
            "thrust_MN": (b[f"n20 field, n20 {k} twist"]["abs"]["thrust"] - base["abs"]["thrust"])
            * 1e-6,
            "power_MW": (b[f"n20 field, n20 {k} twist"]["abs"]["power"] - base["abs"]["power"])
            * 1e-6,
        }
        for k in ("skin_web", "box", "equal", "slab")
    }
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "table.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    (a.out / "table.md").write_text(render(out) + "\n")
    print(
        json.dumps(
            {
                "h1a": out["h1a"],
                "stations_h1a": out["stations_h1a"],
                "chain": out["chain"],
                "h1b": out["h1b"],
                "h1c": out["h1c"],
                "definition_spread": out["definition_spread"],
                "loads_pp": out["loads_pp"],
            },
            indent=1,
            default=float,
        )
    )
    return 0


def render(o: dict) -> str:
    """Markdown tables of ``table.json``."""
    ln = [
        "# L5 T41: same-load twist table (N20, run 11780239; mesh sense, deg, nose-down negative)",
        "",
    ]
    ln += [
        "## (i) 1 / cos(flap slope) against the RDzr -> Theta offset, every AeroDyn node r/R >= 0.5 (BEM-sense Theta - BlTwist, sign-flipped to mesh)",
        "",
        f"status: S1 {o['h1a']['S1']['status']} ({o['h1a']['S1']['n_inside']}/{o['h1a']['S1']['n_nodes']} nodes), S2 {o['h1a']['S2']['status']} ({o['h1a']['S2']['n_inside']}/{o['h1a']['S2']['n_nodes']}), combined **{o['h1a']['combined']}**",
        "",
        "| r/R | RDzr | Theta - BlTwist | ratio | slope S1 | 1/cos S1 | slope S2 | offset | predicted (S1) | residual | budget | in |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in o["h1a_nodes"]["S1"]["rows"]:
        ln.append(
            f"| {r['r_over_R']:.3f} | {r['rdzr_mesh_deg']:+.4f} | {r['theta_eff_mesh_deg']:+.4f} | {r['ratio_theta_over_rdzr']:.4f} | {r['slope_S1_deg']:.2f} | {r['one_over_cos_S1']:.4f} | {r['slope_S2_deg']:.2f} | {r['offset_deg']:+.4f} | {r['predicted_deg']:+.4f} | {r['residual_deg']:+.4f} | {r['budget_deg']:.4f} | {r['within_budget']} |"
        )
    ln += [
        "",
        "## References at the stations",
        "",
        "| column | " + " | ".join(o["stations"]) + " |",
        "|---|---|---|---|",
    ]
    for k, v in o["reference"].items():
        ln.append(f"| {k} | " + " | ".join(f"{v[s]:+.4f}" for s in o["stations"]) + " |")
    ln += [
        "",
        "## (ii) verdicts against BeamDyn F2 (linear) / F3 (nonlinear) under our loads (D = N20 read - F; band = max(|n20s - n30s|, 0.0023))",
        "",
    ]
    for st in o["stations"]:
        ln += [
            f"### {st} R",
            "",
            "| read | N20 | N30 | band s 20-30 (coupled) | band s 30-40 | D F2 (xband) | F2 | D F3 (xband) | F3 |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for name, row in o["verdicts"][st].items():
            if name == "cap_only":
                continue
            ln.append(
                f"| {name} | {row['value']['n20']:+.4f} | {row['value']['n30']:+.4f} | {row['band_s_20_30']:.4f} ({row['band_coupled_20_30']:.4f}) | {row['band_s_30_40']:.4f} | "
                f"{row['F2']['D']:+.4f} ({row['F2']['multiple_of_band']:.1f}) | {'INSIDE' + ('' if row['F2']['robust'] is None else ' robust' if row['F2']['robust'] else ' not-robust') if row['F2']['inside'] else 'OUT'} | "
                f"{row['F3']['D']:+.4f} ({row['F3']['multiple_of_band']:.1f}) | {'INSIDE' + ('' if row['F3']['robust'] is None else ' robust' if row['F3']['robust'] else ' not-robust') if row['F3']['inside'] else 'OUT'} |"
            )
        ln += [
            "",
            "cap-only field (n20c; tolerance = band n20c-n30c + |production n20s - n20|):",
            "",
            "| read | n20c | n30c | band | load tol | D F2 | F2 | D F3 | F3 |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for name, row in o["verdicts"][st].get("cap_only", {}).items():
            ln.append(
                f"| {name} | {row['value']['n20c']:+.4f} | {row['value']['n30c']:+.4f} | {row['band_20_30']:.4f} | {row['load_tolerance']:.4f} | {row['F2']['D']:+.4f} | {'INSIDE' if row['F2']['inside'] else 'OUT'} | {row['F3']['D']:+.4f} | {'INSIDE' if row['F3']['inside'] else 'OUT'} |"
            )
        ln.append("")
    ln += [
        "## (i) at the three stations (S1 slope; interpolated between AeroDyn nodes, larger neighbour budget)",
        "",
        "| r/R | offset | predicted 1/cos | residual | budget | in budget | share of the offset explained |",
        "|---|---|---|---|---|---|---|",
    ]
    for st, v in o["stations_h1a"].items():
        ln.append(
            f"| {st} | {v['offset_deg']:+.4f} | {v['predicted_deg']:+.4f} | {v['residual_deg']:+.4f} | {v['budget_deg']:.4f} | {v['within_budget']} | {100.0 * v['predicted_deg'] / v['offset_deg']:.0f} % |"
        )
    ln += [
        "",
        "## With and without the 1 / cos(flap slope) projection (each read with the slope of its own field; AeroDyn Theta is already about the deformed axis)",
        "",
        "| column | " + " | ".join(f"{s} as read / slope / ÷cos" for s in o["stations"]) + " |",
        "|---|---|---|---|",
    ]
    for name, v in o["projection"].items():
        ln.append(
            f"| {name} | "
            + " | ".join(
                f"{v[s]['as_read']:+.4f} / {v[s]['slope_deg']:.2f} / {v[s]['divided_by_cos']:+.4f}"
                for s in o["stations"]
            )
            + " |"
        )
    for st in o["stations"]:
        c = o["chain"][st]
        ln += [
            "",
            f"## (iii) residual chain at {st} R (deg; % of |OpenFAST RDzr|)",
            "",
            f"matched read: {c['picked_read']}; gap production - OF_RDzr = {c['gap']:+.4f} deg ({c['pct_gap_of_ref']:+.2f} %)",
            "",
            "| term | deg | % |",
            "|---|---|---|",
        ]
        for k, v in c["terms"].items():
            ln.append(f"| {k} | {v:+.4f} | {c['pct_of_ref'][k]:+.2f} |")
        ln += [
            "",
            f"sum check {c['sum_check']:.1e}; reference-definition term (AeroDyn effective - RDzr) {c['reference_definition_term_deg']:+.4f}; gap vs AeroDyn effective {c['gap_vs_AeroDyn_effective_deg']:+.4f} ({c['pct_gap_vs_AeroDyn_effective']:+.2f} %)",
            "",
            f"H1b: {json.dumps(o['h1b'][st])}",
            f"H1c: {json.dumps(o['h1c'][st])}",
            f"definition spread: {json.dumps(o['definition_spread'][st])}",
        ]
    ln += [
        "",
        f"sum check {c['sum_check']:.1e}; reference-definition term (AeroDyn effective - RDzr) {c['reference_definition_term_deg']:+.4f}; gap vs AeroDyn effective {c['gap_vs_AeroDyn_effective_deg']:+.4f} ({c['pct_gap_vs_AeroDyn_effective']:+.2f} %)",
        "",
        f"H1b: {json.dumps(o['h1b'])}",
        f"H1c: {json.dumps(o['h1c'])}",
        f"definition spread: {json.dumps(o['definition_spread'])}",
        "",
        "## BEM effect of the read (T33 static swaps on the N20 field; power = torque)",
        "",
        "| read | thrust pp | power pp | thrust MN | power MW |",
        "|---|---|---|---|---|",
    ]
    for k, v in o["loads_pp"].items():
        ln.append(
            f"| {k} | {v['thrust_pp']:+.3f} | {v['power_pp']:+.3f} | {v['thrust_MN']:+.4f} | {v['power_MW']:+.4f} |"
        )
    return "\n".join(ln)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table", help="apply the README criterion to the stored products")
    t.add_argument("--out", type=Path, default=L / "t41")
    t.set_defaults(fn=cmd_table)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
