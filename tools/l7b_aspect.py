"""L3 v2 phase 7b, S36(b): element aspect on the current N20 cache mesh and the share of the section EI carried by the
elements of high aspect.  Read-only, nothing asserted, nothing built (a cold cache is an error).

Mesh: gmsh chord-scaled N=20, AR 1, element_size 0.25 (``V2_BLADE_CHORD_DIVISIONS=20``), the arrays
``tests.support.v2_blade.load_raw(0.25, chord_divisions=20, generate=False)`` returns; the FE plane is the inset (``_inset``,
``skin_reference="mid"``) and the metric is the gate's own (``gmsh_skin.element_metrics``: longest / shortest edge of the
quad or triangle).  The OML-plane aspect is printed beside it.

Share definition (thin-wall, the same weights as ``tools/l3v2_t48b_layup.steiner_from_cache``): element k carries
``w_k = E1 t_k * (area_k / dz_k) * overlap``, its width per unit span times the E1-weighted thickness, for the elements the
plane eta cuts inside a window of +-``D_WINDOW`` in eta.  About the E1-centroid, ``I = sum w (c - cbar)(c - cbar)^T`` over
the element centroids on the mid plane; its eigenvectors are the principal flap (small) / edge (large) axes.  The share of
elements in a set S is ``sum_S w (u . (c - cbar))^2 / sum w (u . (c - cbar))^2`` (parallel-axis terms only: each element's
own thickness term is neglected, as in T48b).  It is the part of the E1-section EI the set carries, not the FE EI.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7b_aspect.py [--out logs/l3v2/p7b/aspect_n20.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BLADE_LENGTH = 117.0
D_WINDOW = 0.0025  # half width in eta of the window the elements are averaged over (as T48b d)
ETAS = tuple(round(0.20 + 0.05 * i, 2) for i in range(14))  # 0.20 ... 0.85
THRESHOLDS = (3.0, 5.0, 10.0)


def principal_share(xy: np.ndarray, w: np.ndarray, masks: dict[str, np.ndarray]) -> dict:
    """E1-weighted principal EI about the weighted centroid and the share of each ``masks`` set.

    ``xy`` (n, 2) element centroids, ``w`` (n,) weights (>= 0), ``masks`` name -> boolean (n,). Returns the principal values
    (``lo`` = flap, ``hi`` = edge), the axes, and per set the fraction of the weight and of each principal EI it carries.
    """
    xy = np.asarray(xy, float)
    w = np.asarray(w, float)
    cbar = (w[:, None] * xy).sum(0) / w.sum()
    d = xy - cbar
    inertia = (w[:, None, None] * (d[:, :, None] * d[:, None, :])).sum(0)
    lam, vec = np.linalg.eigh(inertia)
    out = {"lo": float(lam[0]), "hi": float(lam[1]), "axis_lo": vec[:, 0].tolist(), "axis_hi": vec[:, 1].tolist(), "sets": {}}
    for name, m in masks.items():
        m = np.asarray(m, bool)
        rec = {"weight_frac": float(w[m].sum() / w.sum()), "n": int(m.sum())}
        for key, j in (("flap", 0), ("edge", 1)):
            proj = d @ vec[:, j]
            rec[f"ei_{key}_frac"] = float((w[m] * proj[m] ** 2).sum() / lam[j])
        out["sets"][name] = rec
    return out


def element_arrays(raw: dict):
    """Per element: weights' ingredients, FE-plane centroids and the geometry the classification needs."""
    from tests.support import v2_blade

    tables = json.loads(bytes(raw["tables_json"]).decode())
    mats = tables["materials"]
    e1t_l = []
    for layers in tables["layups"]:
        e1t_l.append(sum(float(np.atleast_1d(np.asarray(mats[name]["E"], float))[0]) * t for name, t, _a in layers))
    e1t = np.asarray(e1t_l)[raw["layup_id"]]
    el = np.asarray(raw["elements"])
    valid = el >= 0
    safe = np.where(valid, el, 0)
    cnt = valid.sum(1)[:, None]
    mid = v2_blade._inset(raw)
    c_mid = (mid[safe] * valid[..., None]).sum(1) / cnt
    eta_e = np.where(valid, np.asarray(raw["params"])[:, :, 0], np.nan)
    nd_e = np.where(valid, np.asarray(raw["params"])[:, :, 1], np.nan)
    return {"e1t": e1t, "c_mid": c_mid, "lo": np.nanmin(eta_e, axis=1), "hi": np.nanmax(eta_e, axis=1),
            "nd_lo": np.nanmin(nd_e, axis=1), "nd_hi": np.nanmax(nd_e, axis=1), "mid": mid, "oml": np.asarray(raw["nodes"], float),
            "elements": el}


def long_edge_spanwise(xyz: np.ndarray, elements: np.ndarray) -> np.ndarray:
    """True where the longest edge of the element is closer to the span (z) than to the section plane (|dz| > |d_xy|)."""
    el = np.asarray(elements)
    out = np.zeros(len(el), bool)
    for sel in (el[:, 3] < 0, el[:, 3] >= 0):
        if not sel.any():
            continue
        k = 3 if el[sel][0, 3] < 0 else 4
        p = xyz[el[sel][:, :k]]
        e = np.roll(p, -1, axis=1) - p
        ln = np.linalg.norm(e, axis=-1)
        j = ln.argmax(1)
        ed = e[np.arange(len(e)), j]
        out[sel] = np.abs(ed[:, 2]) > np.linalg.norm(ed[:, :2], axis=1)
    return out


def distribution(ar: np.ndarray, label: str) -> dict:
    q = np.percentile(ar, [50, 90, 99, 99.9])
    rec = {"n": int(len(ar)), "p50": float(q[0]), "p90": float(q[1]), "p99": float(q[2]), "p99.9": float(q[3]), "max": float(ar.max())}
    for thr in THRESHOLDS:
        rec[f"n_gt_{thr:g}"] = int((ar > thr).sum())
    print(f"  {label:<34} n {rec['n']:>6}  p50 {rec['p50']:.2f}  p90 {rec['p90']:.2f}  p99 {rec['p99']:.2f}  max {rec['max']:.2f}  "
          + "  ".join(f">{t:g}: {rec[f'n_gt_{t:g}']}" for t in THRESHOLDS))
    return rec


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(ROOT / "logs/l3v2/p7b/aspect_n20.json"))
    args = ap.parse_args()
    sys.path.insert(0, str(ROOT))
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import element_metrics
    from tests.support import v2_blade

    try:
        raw = v2_blade.load_raw(0.25, chord_divisions=20, generate=False)
    except FileNotFoundError as exc:
        print(f"cold N20 cache, nothing built: {exc}", file=sys.stderr)
        return 2
    print(f"mesh: gmsh chord-scaled N=20, AR 1, element_size 0.25, cache key {str(raw['key'])[:16]}, "
          f"{len(raw['elements'])} elements, {len(raw['nodes'])} nodes; FE plane = inset (skin_reference mid)")
    a = element_arrays(raw)
    el = a["elements"]
    mt = element_metrics(a["mid"], el)
    mo = element_metrics(a["oml"], el)
    ar, ar_oml, tri = mt["aspect"], mo["aspect"], mt["triangle"]
    eta_c = 0.5 * (a["lo"] + a["hi"])
    nd_c = 0.5 * (a["nd_lo"] + a["nd_hi"])
    surf = np.asarray(raw["surfaces"]).astype(str)
    span = long_edge_spanwise(a["mid"], el)
    result: dict = {"mesh": f"gmsh chord-scaled N=20 AR1 es0.25 key {str(raw['key'])[:16]}", "distribution": {}, "nd_hist": {}}

    print("\n(1) aspect = longest / shortest edge (gate metric), FE (mid) plane")
    band = (eta_c >= 0.2) & (eta_c <= 0.85)
    result["distribution"]["all_mid"] = distribution(ar, "all elements")
    result["distribution"]["all_oml"] = distribution(ar_oml, "all elements, OML plane")
    result["distribution"]["band_0.2_0.85"] = distribution(ar[band], "eta 0.20-0.85")
    result["distribution"]["quads"] = distribution(ar[~tri], "quads")
    if tri.any():
        result["distribution"]["triangles"] = distribution(ar[tri], "triangles")
    for s in sorted(set(surf)):
        result["distribution"][f"surface_{s}"] = distribution(ar[surf == s], f"surface {s}")
    for lo_e in (0.0, 0.2, 0.4, 0.6, 0.8):
        m = (eta_c >= lo_e) & (eta_c < lo_e + 0.2 + (1e-9 if lo_e == 0.8 else 0))
        result["distribution"][f"eta_{lo_e:.1f}"] = distribution(ar[m], f"eta {lo_e:.1f}-{lo_e + 0.2:.1f}")

    print("\n(2) where the elements of aspect > 3 are: arc fraction nd (0 and 1 = the TE seam), by 0.05 bins, eta 0.2-0.85")
    bins = np.linspace(0.0, 1.0, 21)
    for thr in (3.0, 5.0):
        sel = band & (ar > thr)
        h, _ = np.histogram(nd_c[sel], bins=bins)
        result["nd_hist"][f"gt_{thr:g}"] = h.tolist()
        print(f"  AR>{thr:g}: n {int(sel.sum())}  by nd bin: " + " ".join(f"{x}" for x in h))
        print(f"      long edge spanwise {int((sel & span).sum())}, chordwise/other {int((sel & ~span).sum())}")
        result["distribution"][f"gt_{thr:g}_spanwise"] = int((sel & span).sum())
    te_mask = (nd_c < 0.05) | (nd_c > 0.95)
    result["distribution"]["TE_nd_lt_0.05_or_gt_0.95"] = distribution(ar[te_mask], "TE strips (nd<0.05 | nd>0.95)")
    result["distribution"]["band_TE"] = distribution(ar[te_mask & band], "TE strips, eta 0.2-0.85")
    result["distribution"]["band_nonTE"] = distribution(ar[~te_mask & band], "non-TE, eta 0.2-0.85")

    print("\n(3) share of the E1 t section integral carried by elements of aspect > thr (thin-wall, FE plane, window +-"
          f"{D_WINDOW} in eta)")
    area = np.asarray(raw["areas"], float)
    dz = (a["hi"] - a["lo"]) * BLADE_LENGTH
    header = "  eta  n_el |  EI_edge share (AR>3 / >5 / >10)  |  EI_flap share (AR>3 / >5 / >10)  | weight share (AR>5) | TE-strip share edge/flap"
    print(header)
    rows = []
    for eta in ETAS:
        ov = np.clip(np.minimum(a["hi"], eta + D_WINDOW) - np.maximum(a["lo"], eta - D_WINDOW), 0.0, None)
        sel = (ov > 0) & (dz > 0)
        w = area[sel] / dz[sel] * ov[sel] / (2 * D_WINDOW) * a["e1t"][sel]
        masks = {f"gt_{t:g}": ar[sel] > t for t in THRESHOLDS}
        masks["te"] = te_mask[sel]
        ps = principal_share(a["c_mid"][sel, :2], w, masks)
        s = ps["sets"]
        rows.append({"eta": eta, "n_elements": int(sel.sum()), "ei_flap": ps["lo"], "ei_edge": ps["hi"], "sets": s})
        print(f"  {eta:.2f} {int(sel.sum()):>5} | " + " / ".join(f"{100 * s[f'gt_{t:g}']['ei_edge_frac']:6.3f}%" for t in THRESHOLDS)
              + "   | " + " / ".join(f"{100 * s[f'gt_{t:g}']['ei_flap_frac']:6.3f}%" for t in THRESHOLDS)
              + f"   | {100 * s['gt_5']['weight_frac']:6.3f}%"
              + f"   | {100 * s['te']['ei_edge_frac']:6.2f}% / {100 * s['te']['ei_flap_frac']:6.2f}%")
    result["share"] = rows
    summary = {}
    for t in THRESHOLDS:
        for key in ("edge", "flap"):
            v = [r["sets"][f"gt_{t:g}"][f"ei_{key}_frac"] for r in rows]
            summary[f"ei_{key}_gt_{t:g}"] = {"mean": float(np.mean(v)), "max": float(np.max(v))}
    for key in ("edge", "flap"):
        v = [r["sets"]["te"][f"ei_{key}_frac"] for r in rows]
        summary[f"ei_{key}_te"] = {"mean": float(np.mean(v)), "max": float(np.max(v))}
    result["share_summary_0.2_0.85"] = summary
    print("\n  mean / max over eta 0.20-0.85:")
    for k, v in summary.items():
        print(f"    {k:<18} mean {100 * v['mean']:7.3f} %   max {100 * v['max']:7.3f} %")
    s3 = summary["ei_edge_gt_3"]["mean"]
    print(f"  L82 measured, on composite tubes, EI_flap +2.7 % at element aspect 2 and +13 % at aspect 4 (over-stiff, the wrong sign for "
          f"the -1.8 pp): AR>3 carry {100 * s3:.2f} % of EI_edge, so at most {100 * s3 * 0.13:.2f} pp (if all at the +13 % of aspect 4) "
          f"and with the opposite sign to the residual")
    s5 = summary["ei_edge_gt_5"]["mean"]
    if s5 > 0:
        print(f"\n  the -1.8 pp EI_edge the shell adds over its layup (L80) would need those AR>5 elements to be wrong by "
              f"{1.8 / (100 * s5):.0f} x their own stiffness (share {100 * s5:.3f} %): a bound, not a measurement")
    else:
        print("\n  no element of aspect > 5 inside the band: the -1.8 pp cannot sit in them")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(result, indent=1))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
