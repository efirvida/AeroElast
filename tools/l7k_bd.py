"""T66 / S43: BeamDyn (L5 deck, rated, hub 3.97) with the deck 6x6 replaced by the shell-extracted sectional stiffness.

BeamDyn is *linearised* the way L106 does it: the production load rows scaled by 0.01 about the centrifugal state, the aero part
``100 * (x0.01 - noload)``; total = ``noload + aero``.  ``omega = 0`` (no rotation, no centrifugal state) is added to isolate the
rotation effect.  Reuses ``tools/l7c_cone_beamdyn`` (cone mapping, driver) and ``tools/l7h_bd_variants.run_one`` conventions
unmodified; only the blade file is rewritten (hook on ``twist_p1.tune_deck``).

Property variants (``logs/l3v2/sections/shell_s1_raw.json``: shell and deck load-case EI / GJ / EA / mass at 49 stations):
  deck      the deck as is
  full      every ratio shell/deck interpolated linearly in z over all 49 stations, held outside z 1.12-115.80
  mid       the ratios of the stations inside eta 0.2-0.85 only (the band S-1 asserts), held at the band ends
  uni       one constant ratio per property: the mean over eta 0.2-0.85 (the L10 numbers GJ -8.16 %, EI_edge -7.58 %, ...)
Scaling keeps every coupling coefficient: ``K' = S K S`` with ``S = diag(1, 1, sqrt(rEA), sqrt(rEIedge), sqrt(rEIflap), sqrt(rGJ))``
so the load-case stiffness ``1/(K'^-1)_ii`` is the deck's times the ratio exactly, shear terms unchanged; the mass matrix is scaled
by the mass ratio (translational, offset and rotary terms together).  The shell table has no coupling or shear information.
Single-property variants (``<prop>_full``) scale only one of EI_flap / EI_edge / GJ / EA.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7k_bd.py --loads <npz> --work <dir> --out <json>
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7c_cone_beamdyn as C  # noqa: E402
import twist_p1 as tp  # noqa: E402

TABLE = REPO / "logs/l3v2/sections/shell_s1_raw.json"
L_BLADE = 117.0
IDX = {"ea": 2, "edge": 3, "flap": 4, "gj": 5}  # 0-based rows of the 6x6: Fz, Mx (edge), My (flap), Mz
KEY = {"ea": "ea", "edge": "ei_edge", "flap": "ei_flap", "gj": "gj"}
STATE = {"variant": "deck", "ratios": None, "primary": {}}
_ORIG_TUNE = tp.tune_deck


def band_mask(z, lo=0.2, hi=0.85):
    return (z > lo * L_BLADE) & (z < hi * L_BLADE)


def property_ratios(kind):
    """``{prop: (z, ratio)}`` for prop in ea/edge/flap/gj/mass: the shell/deck ratio table for the variant ``kind``."""
    t = json.loads(TABLE.read_text())
    out = {}
    for prop in ("ea", "edge", "flap", "gj", "mass"):
        z = np.asarray(t["z_mass"] if prop == "mass" else t["z"], float)
        r = np.asarray(t["mass" if prop == "mass" else KEY[prop]], float) / np.asarray(t["mass_bd" if prop == "mass" else KEY[prop] + "_bd"], float)
        m = band_mask(z)
        if kind == "full":
            out[prop] = (z, r)
        elif kind == "mid":
            out[prop] = (z[m], r[m])
        elif kind == "uni":
            out[prop] = (z[m][:1], np.array([r[m].mean()]))
        else:
            raise ValueError(kind)
    return out


def ratio_at(table, z):
    zz, rr = table
    return np.interp(z, zz, rr)  # linear, held outside (a single station: constant)


def rewrite_blade(path, eta, z_of_eta, props, with_mass):
    """Rewrite the blade file: K' = S K S per station (and M' = r_m M when ``with_mass``); ``props`` the property ratios to use."""
    st, K, M = tp.parse_blade(path)
    z = z_of_eta(st)
    K2, M2 = K.copy(), M.copy()
    for i in range(len(st)):
        s = np.ones(6)
        for prop, idx in IDX.items():
            if prop in props:
                s[idx] = np.sqrt(ratio_at(props[prop], z[i]))
        K2[i] = K[i] * np.outer(s, s)
        if with_mass and "mass" in props:
            M2[i] = M[i] * ratio_at(props["mass"], z[i])
    lines = Path(path).read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    fmt = lambda A: ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]  # noqa: E731
    out = lines[:k0]
    for e, k, m in zip(st, K2, M2):
        out += [f"\t {e:.6f}", *fmt(k), "", *fmt(m), ""]
    Path(path).write_text("\n".join(out) + "\n")
    return st, K, K2, M, M2


def _tune(work):
    _ORIG_TUNE(work)
    if STATE["primary"]:  # BeamDyn discretisation overrides on the primary file: {"refine": 8, "quadrature": 1, "order_elem": 12}
        import re

        f = Path(work) / "bd_primary.dat"
        text = f.read_text()
        for key, val in STATE["primary"].items():
            text, n = re.subn(rf"^(\s*)\S+(\s+{key}\b)", rf"\g<1>{val}\g<2>", text, count=1, flags=re.M)
            if n != 1:
                raise RuntimeError(f"{key} not found in {f}")
        f.write_text(text)
    v = STATE["variant"]
    if v == "deck":
        return
    kind, props_sel, with_mass = v["kind"], v["props"], v["mass"]
    allr = property_ratios(kind)
    props = {p: allr[p] for p in props_sel}
    kp = STATE["kp"]
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    z_of_eta = lambda e: np.interp(np.asarray(e) * arc[-1], arc, kp[:, 2])  # noqa: E731
    rewrite_blade(Path(work) / "IEA-15-240-RWT_BeamDyn_blade.dat", None, z_of_eta, props, with_mass)


def run_one(work, name, up, rows_global, omega, variant):
    import diagnose_radii_beamdyn as dmr
    import l5_oneway_bd_parity as p

    C.CFG["up"] = up
    STATE["variant"] = variant
    tp.write_driver = C._coned_write_driver
    tp.tune_deck = _tune
    try:
        ctx = {"work": Path(work), "deck_dir": p.DECK_DIR, "beamdyn": p.BEAMDYN, "dmr": dmr, "hashes": {}}
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=omega, rows=rows_global)
    finally:
        tp.write_driver = C._ORIG_WRITE_DRIVER
        tp.tune_deck = _ORIG_TUNE
        STATE["variant"] = "deck"
    row = tp.pick_row(data, True)
    n_out = sum(1 for h in names if h.startswith("N") and h.endswith("_TDxr"))  # quadrature points written (51 at refine 2)
    td, rd = tp.node_fields(names, row, n_out)
    col = {h: i for i, h in enumerate(names)}
    twist = np.rad2deg(tp.wm_z_angle(rd[:, 2]))
    return {"tip_flap_m": float(td[-1, 0]), "tip_edge_m": float(-td[-1, 1]), "tip_axial_m": float(td[-1, 2]),
            "tip_twist_deg": float(twist[-1]), "root": {k: float(row[col[k]]) for k in names if k.startswith("Root")},
            "n_out": n_out, "z_qp": np.asarray(deck.qp)[:, 2].tolist() if n_out == len(deck.eta) else None, "td": td.tolist(), "twist_deg": twist.tolist()}


VARIANTS = {
    "deck": "deck",
    "full": {"kind": "full", "props": ("ea", "edge", "flap", "gj"), "mass": False},
    "full_m": {"kind": "full", "props": ("ea", "edge", "flap", "gj", "mass"), "mass": True},
    "mid": {"kind": "mid", "props": ("ea", "edge", "flap", "gj"), "mass": False},
    "uni": {"kind": "uni", "props": ("ea", "edge", "flap", "gj"), "mass": False},
    "uni_m": {"kind": "uni", "props": ("ea", "edge", "flap", "gj", "mass"), "mass": True},
    "gj_full": {"kind": "full", "props": ("gj",), "mass": False},
    "edge_full": {"kind": "full", "props": ("edge",), "mass": False},
    "flap_full": {"kind": "full", "props": ("flap",), "mass": False},
    "ea_full": {"kind": "full", "props": ("ea",), "mass": False},
    "mass_only": {"kind": "full", "props": ("mass",), "mass": True},
}
# which (omega, load) runs each variant gets: noload (rated), x0.01 rated, x0.01 at omega 0
PLAN = {"deck": ("noload", "rot", "stat"), "full": ("noload", "rot", "stat"), "full_m": ("noload", "rot", "stat"),
        "mid": ("noload", "rot"), "uni": ("noload", "rot"), "uni_m": ("noload", "rot"),
        "gj_full": ("noload", "rot"), "edge_full": ("noload", "rot"), "flap_full": ("noload", "rot"), "ea_full": ("noload", "rot"),
        "mass_only": ("noload", "rot")}


DISCS = {"asrun": {}, "conv": {"order_elem": 16, "refine": 16}}  # the deck as run (order 10, trapezoid refine 2) / refined (see --converge)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--loads", type=Path, required=True, help="npz with X (n,3) and f_prod (n,3): the straight-shell production load")
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ups", type=float, nargs="+", default=[0.0, 4.0])
    ap.add_argument("--variants", nargs="*", default=list(VARIANTS))
    ap.add_argument("--discs", nargs="*", default=list(DISCS))
    ap.add_argument("--probes", action="store_true", help="tip end-load probes (omega 0, up 0) for deck and full, both discretisations")
    ap.add_argument("--converge", action="store_true", help="deck x0.01 production run at omega rated and 0 over order {10,12,14,16} x refine {2,8,32}")
    args = ap.parse_args()

    import l5_oneway_bd_parity as p

    z = np.load(args.loads)
    kp_bd = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    STATE["kp"] = kp_bd
    rows, *_ = p.bin_rows(z["X"], z["f_prod"], kp_bd)
    out = {"loads": str(args.loads), "n_rows": len(rows), "omega_rad_s": C.OMEGA, "hub_radius": C.HUB, "discs": {k: DISCS[k] for k in args.discs}, "cases": {}}
    t0 = time.time()
    scaled = lambda up: C.rows_to_global(np.column_stack([rows[:, :1], rows[:, 1:] * 0.01]), up)  # noqa: E731
    for dn in args.discs:
        STATE["primary"] = DISCS[dn]
        out["cases"][dn] = {}
        for up in args.ups:
            tag = f"up{up:+g}"
            out["cases"][dn][tag] = {}
            for vn in args.variants:
                var = VARIANTS[vn]
                res = {}
                for kind in PLAN[vn]:
                    omega = 0.0 if kind == "stat" else C.OMEGA
                    r = run_one(args.work, f"{dn}_{tag}_{vn}_{kind}", up, None if kind == "noload" else scaled(up), omega, var)
                    res[kind] = r
                    print(f"[{time.time() - t0:6.0f}s] {dn} {tag} {vn:10s} {kind:7s} flap {r['tip_flap_m']:9.5f} edge {r['tip_edge_m']:9.5f} "
                          f"twist {r['tip_twist_deg']:9.5f}", flush=True)
                out["cases"][dn][tag][vn] = res
    if args.probes:
        out["probes"] = {}
        for dn in args.discs:
            STATE["primary"] = DISCS[dn]
            for vn in ("deck", "full"):
                key = f"{dn}/{vn}"
                out["probes"][key] = {}
                # linear tip loads in the BD frame (eta 1.0): flap = +x 1e2 N, edge = -y 1e2 N (mesh +x edge), torque about z 1e3 N m; omega 0, up 0
                for name, row in (("F_flap", [1.0, 1e2, 0, 0, 0, 0, 0]), ("F_edge", [1.0, 0, -1e2, 0, 0, 0, 0]), ("M_z", [1.0, 0, 0, 0, 0, 0, 1e3])):
                    r = run_one(args.work, f"probe_{dn}_{vn}_{name}", 0.0, np.array([row]), 0.0, VARIANTS[vn])
                    out["probes"][key][name] = r
                    print(f"[{time.time() - t0:6.0f}s] probe {key:11s} {name:7s} flap {r['tip_flap_m']:10.6f} edge {r['tip_edge_m']:10.6f} twist {r['tip_twist_deg']:10.6f}", flush=True)
    if args.converge:
        out["converge"] = {}
        for up in args.ups:
            for o in (10, 12, 14, 16):
                for rf in (2, 8, 32):
                    STATE["primary"] = {"order_elem": o, "refine": rf}
                    key = f"up{up:+g}/o{o}/r{rf}"
                    res = {"noload": run_one(args.work, f"cv_{key.replace('/', '_')}_n", up, None, C.OMEGA, "deck"),
                           "rot": run_one(args.work, f"cv_{key.replace('/', '_')}_r", up, scaled(up), C.OMEGA, "deck"),
                           "stat": run_one(args.work, f"cv_{key.replace('/', '_')}_s", up, scaled(up), 0.0, "deck")}
                    out["converge"][key] = res
                    lin = {m: res["noload"][m] + 100 * (res["rot"][m] - res["noload"][m]) for m in ("tip_flap_m", "tip_edge_m", "tip_twist_deg")}
                    print(f"[{time.time() - t0:6.0f}s] converge {key:16s} linear total (rot) flap {lin['tip_flap_m']:8.4f} edge {lin['tip_edge_m']:7.4f} twist {lin['tip_twist_deg']:8.4f}"
                          f" | omega0 aero flap {100 * res['stat']['tip_flap_m']:8.4f} edge {100 * res['stat']['tip_edge_m']:7.4f} twist {100 * res['stat']['tip_twist_deg']:8.4f}", flush=True)
        STATE["primary"] = {}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out) + "\n")
    print("written", args.out)


if __name__ == "__main__":
    main()
