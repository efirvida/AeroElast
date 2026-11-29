"""T67 / S47 BeamDyn side: discretisation convergence, the partition set at the converged discretisation, and unit-load compliances.

Same BeamDyn conventions as ``tools/l7k_bd.py`` (L5 deck, hub 3.97, rated 7.56 rpm, the production load rows of
``l5_oneway_bd_parity.bin_rows`` binned from ``loads_p0.npz``, linearised about the centrifugal state by loads x0.01: total =
noload + 100 (x0.01 - noload)), but every run is a self-contained case directory (no module-level patching), so the runs are
independent and execute in a thread pool (one ``beamdyn_driver`` subprocess per ``--ntasks`` slot).

Discretisation knobs (BeamDyn 5.0 driver, ``member_total`` must stay 1: a second member makes the primary-file reader abort with
"Invalid numerical input ... Member number; Number of key points in this member", tried with every layout of the shared key
point, ``kp_total`` 50/51 and per-member headers, see ``logs/l3v2/p7l67/summary.txt``): ``order_elem`` (one element of polynomial order p),
``quadrature`` (1 Gauss, 2 trapezoid), ``refine`` (trapezoid points per station interval).

Modes
  converge  deck rows x0.01 / x1 at up 0 and 4 over (quadrature, order_elem, refine): tip flap / edge / twist linear and nonlinear,
            twist profile z >= 90 at the trapezoid points, omega 0 aero twist (for the closed-form comparison);
  main      the property variants (deck, full, full_m of ``l7k_bd``) at one discretisation: noload / rot / stat (+ x1 nonlinear for deck);
  collect   rebuild the converge JSON from the case directories of an interrupted run;
  comp      unit tip/station loads (flap force, edge force, torsional moment, +-) at stations ``--stations`` at omega 0 and rated
            (response = (load - noload) / load, central difference in the load sign), read at every quadrature point.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7l_bd.py <mode> --work <dir> --out <json> [--ntasks N] ...
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7c_cone_beamdyn as C  # noqa: E402
import l7k_bd as B  # noqa: E402
import l5_oneway_bd_parity as p  # noqa: E402
import twist_p1 as tp  # noqa: E402

LOADS_T66 = REPO / "logs/l3v2/p7k66/loads_p0.npz"
STATIONS = (10.0, 25.0, 40.0, 55.0, 70.0, 85.0, 100.0, 110.0, 117.0)
UNIT = {"flap": 1.0e3, "edge": 1.0e3, "tors": 1.0e4}  # N, N, N m (small: BeamDyn stays linear; +- difference removes the quadratic part)
_KP = None


def keypoints():
    global _KP
    if _KP is None:
        _KP = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    return _KP


def arc_frac(kp):
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    return arc, arc / arc[-1]


def eta_of_z(z):
    kp = keypoints()
    return float(np.interp(z, kp[:, 2], arc_frac(kp)[1]))


def z_of_eta(eta):
    kp = keypoints()
    return np.interp(np.asarray(eta) * arc_frac(kp)[0][-1], arc_frac(kp)[0], kp[:, 2])


def trapezoid_eta(refine, stations):
    """Quadrature-point eta of the trapezoid rule: every blade-station interval split in ``refine`` (the 51 points of refine 2)."""
    return np.unique(np.concatenate([np.linspace(a, b, refine + 1) for a, b in zip(stations[:-1], stations[1:], strict=True)]))


def disc_label(d):
    return f"q{d['quadrature']}o{d['order_elem']}r{d['refine']}"


def write_case(work, name, up, rows_global, omega, disc, variant):
    """Write one self-contained BeamDyn case (primary, blade, driver); returns its directory."""
    import diagnose_radii_beamdyn as dmr

    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    kp = dmr.write_deck(p.DECK_DIR, case)
    tp.tune_deck(case)
    f = case / "bd_primary.dat"
    text = f.read_text()
    for key, val in disc.items():
        text, n = re.subn(rf"^(\s*)\S+(\s+{key}\b)", rf"\g<1>{val}\g<2>", text, count=1, flags=re.M)
        if n != 1:
            raise RuntimeError(f"{key} not found in {f}")
    f.write_text(text)
    if variant != "deck":
        v = B.VARIANTS[variant]
        allr = B.property_ratios(v["kind"])
        props = {pr: allr[pr] for pr in v["props"]}
        arc, _ = arc_frac(keypoints())
        zfun = lambda e: np.interp(np.asarray(e) * arc[-1], arc, keypoints()[:, 2])  # noqa: E731
        B.rewrite_blade(case / "IEA-15-240-RWT_BeamDyn_blade.dat", None, zfun, props, v["mass"])
    # driver: twist_p1 writer (rows are already in the GLOBAL frame) with the root orientation of ``up`` (l7c_cone_beamdyn._coned_write_driver)
    C._ORIG_WRITE_DRIVER(case, kp, True, omega, rows_global, 0.01, 0.01)
    drv = case / "bd_driver.inp"
    lines = drv.read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if "GlbRotBladeT0" in ln)
    D = C.blade_dcm(up)
    lines[i - 3:i] = ["  ".join(f"{v:.17g}" for v in D[r]) for r in range(3)]
    lines[i] = "False   GlbRotBladeT0"
    drv.write_text("\n".join(lines) + "\n")
    return case


def parse_case(case, disc):
    names, data = tp.read_out(case / "bd_driver.out")
    row = data[0]  # quasi-static initialisation row of the dynamic run (l7k_bd convention)
    col = {h: i for i, h in enumerate(names)}
    n_out = sum(1 for h in names if h.startswith("N") and h.endswith("_TDxr"))
    td, rd = tp.node_fields(names, row, n_out)
    tw = np.rad2deg(tp.wm_z_angle(rd[:, 2]))
    tip = {"flap": float(row[col["TipTDxr"]]), "edge": float(-row[col["TipTDyr"]]), "twist": float(np.rad2deg(tp.wm_z_angle(np.array([row[col["TipRDzr"]]]))[0]))}
    out = {"tip_flap_m": tip["flap"], "tip_edge_m": tip["edge"], "tip_twist_deg": tip["twist"], "n_out": n_out,
           "root": {k: float(row[col[k]]) for k in names if k.startswith("Root")}}
    if disc["quadrature"] == 2:
        st = tp.parse_blade(case / "IEA-15-240-RWT_BeamDyn_blade.dat")[0]
        eta = trapezoid_eta(disc["refine"], st)
        if len(eta) == n_out:
            out.update({"z_qp": z_of_eta(eta).tolist(), "flap_qp": td[:, 0].tolist(), "edge_qp": (-td[:, 1]).tolist(), "twist_qp_deg": tw.tolist()})
        else:
            out["z_qp_error"] = f"{len(eta)} expected vs {n_out} written"
    return out


def run_batch(work, specs, ntasks):
    """Run ``specs`` = [(name, up, rows_global, omega, disc, variant)] with at most ``ntasks`` concurrent ``beamdyn_driver`` processes.

    Plain ``Popen`` from the main thread (no thread pool: forking from threads after ``import aeroelast`` initialised MPI segfaults).
    Returns, per spec, the parsed result or ``{"error": ...}``."""
    cases = [write_case(work, *sp) for sp in specs]
    results = [None] * len(specs)
    running, nxt = {}, 0
    while nxt < len(specs) or running:
        while nxt < len(specs) and len(running) < ntasks:
            c = cases[nxt]
            running[nxt] = subprocess.Popen([p.BEAMDYN, "bd_driver.inp"], cwd=c, stdout=open(c / "stdout.txt", "w"), stderr=subprocess.STDOUT)
            nxt += 1
        for i in [i for i, pr in running.items() if pr.poll() is not None]:
            running.pop(i)
            try:
                results[i] = parse_case(cases[i], specs[i][4])
            except Exception as e:  # noqa: BLE001
                tail = (cases[i] / "stdout.txt").read_text()[-300:] if (cases[i] / "stdout.txt").exists() else ""
                results[i] = {"error": f"{type(e).__name__}: {str(e)[:100]} | {tail}"}
            r = results[i]
            print(f"  {specs[i][0]}: " + (f"flap {r['tip_flap_m']:10.6f} edge {r['tip_edge_m']:10.6f} twist {r['tip_twist_deg']:10.6f}" if "error" not in r else r["error"][:160]), flush=True)
        time.sleep(0.05)
    return results


def production_rows(loads=LOADS_T66, key="f_prod"):
    z = np.load(loads)
    rows, *_ = p.bin_rows(z["X"], z[key], keypoints())
    return rows


def scaled_rows(rows, s, up, frame="global"):
    """Rows x s for the driver.  ``frame="global"``: rotated by D^T for a coned root as ``l7c_cone_beamdyn`` (T55-T66) does; ``"raw"``: the blade-frame rows as they are.

    The driver treats the rows as BLADE-frame components whatever the root orientation (``logs/l3v2/p7l67/summary.txt``: at omega 0 every single load gives the same response
    at up 4 with raw rows as at up 0 to all printed digits, 0.06174 / 28.76798 / -2.52738; with rows rotated by D^T an axial 1e4 N tip force leaves a spurious 698 N
    flap component (flap 0.0053 vs 0.0617 m)), so the rotation of ``l7c_cone_beamdyn.rows_to_global`` turns the cone angle into a load-direction error."""
    r = np.column_stack([rows[:, :1], rows[:, 1:] * s])
    return C.rows_to_global(r, up) if frame == "global" else r


# ------------------------------------------------------------------------------------------------------------------------------
def mode_converge(a):
    rows = production_rows()
    out = {"loads": str(LOADS_T66), "discs": {}}
    discs = []
    for q, orders, refs in ((2, a.orders, a.refines), (1, a.gauss_orders, (2,))):
        for o in [x for x in orders if x > 0]:  # 0 = none

            for rf in refs:
                discs.append({"quadrature": q, "order_elem": o, "refine": rf})
    specs, keys = [], []
    for d in discs:
        for up in a.ups:
            for kind in a.kinds:
                omega = 0.0 if kind == "stat" else C.OMEGA
                rg = None if kind == "noload" else scaled_rows(rows, 1.0 if kind == "x1" else 0.01, up)
                specs.append((f"cv_{disc_label(d)}_up{up:g}_{kind}", up, rg, omega, d, "deck"))
                keys.append((d, up, kind))
    for (d, up, kind), r in zip(keys, run_batch(a.work, specs, a.ntasks), strict=True):
        out["discs"].setdefault(disc_label(d), {"disc": d, "cases": {}})["cases"].setdefault(f"up{up:g}", {})[kind] = r
    write(out, a.out)


def mode_collect(a):
    """Rebuild the ``converge`` JSON from the case directories of a (possibly interrupted) run: ``--work`` is the directory holding ``cv_q*o*r*_up*_*``."""
    out = {"loads": str(LOADS_T66), "discs": {}, "collected_from": str(a.work)}
    for case in sorted(Path(a.work).glob("cv_q*o*r*_up*_*")):
        m = re.fullmatch(r"cv_q(\d)o(\d+)r(\d+)_up([0-9.+-]+)_(noload|rot|stat|x1)", case.name)
        if not m or not (case / "bd_driver.out").exists():
            continue
        q, o, rf, up, kind = int(m[1]), int(m[2]), int(m[3]), m[4], m[5]
        d = {"quadrature": q, "order_elem": o, "refine": rf}
        try:
            r = parse_case(case, d)
        except Exception as e:  # noqa: BLE001
            r = {"error": str(e)[:200]}
        out["discs"].setdefault(disc_label(d), {"disc": d, "cases": {}})["cases"].setdefault(f"up{up}", {})[kind] = r
    write(out, a.out)


def mode_main(a):
    rows = production_rows()
    d = {"quadrature": a.quadrature, "order_elem": a.order, "refine": a.refine}
    out = {"loads": str(LOADS_T66), "disc": d, "cases": {}, "frames": "up+N: blade-frame rows (raw, the physical coned blade); up+Ng: rows rotated by D^T as l7c_cone_beamdyn (T55-T66 harness)"}
    cases = [(0.0, "raw", "up+0")] + [(up, fr, f"up{up:+g}" + ("" if fr == "raw" else "g")) for up in a.ups if up != 0.0 for fr in ("raw", "global")]
    specs, keys = [], []
    for up, fr, ck in cases:
        for vn in a.variants:
            if fr == "global" and vn != "deck":
                continue
            for kind in ("noload", "rot", "stat") + (("x1",) if vn == "deck" else ()):
                omega = 0.0 if kind == "stat" else C.OMEGA
                rg = None if kind == "noload" else scaled_rows(rows, 1.0 if kind == "x1" else 0.01, up, fr)
                specs.append((f"main_{disc_label(d)}_{ck}_{vn}_{kind}", up, rg, omega, d, vn))
                keys.append((ck, vn, kind))
    for (ck, vn, kind), r in zip(keys, run_batch(a.work, specs, a.ntasks), strict=True):
        out["cases"].setdefault(ck, {}).setdefault(vn, {})[kind] = r
    write(out, a.out)


def unit_rows(station_z, load):
    """BeamDyn row (BD frame, up 0 -> global) of the unit load ``load`` in {flap, edge, tors} at span ``station_z``: flap = BD +x, edge = mesh +x = BD -y."""
    e = eta_of_z(station_z)
    f = np.zeros(6)
    if load == "flap":
        f[0] = 1.0
    elif load == "edge":
        f[1] = -1.0
    else:
        f[5] = 1.0
    return f, e


def mode_comp(a):
    d = {"quadrature": a.quadrature, "order_elem": a.order, "refine": a.refine}
    out = {"disc": d, "stations_z": list(a.stations), "unit": UNIT, "states": {}}
    specs, keys = [], []
    for vn in a.variants:
        for state in ("rot", "stat"):
            omega = 0.0 if state == "stat" else C.OMEGA
            specs.append((f"comp_{vn}_{state}_noload", 0.0, None, omega, d, vn))
            keys.append((vn, state, None, None, 0.0))
            for zs in a.stations:
                for load in ("flap", "edge", "tors"):
                    for sgn in (1.0, -1.0):
                        f, e = unit_rows(zs, load)
                        specs.append((f"comp_{vn}_{state}_z{zs:g}_{load}_{'p' if sgn > 0 else 'm'}", 0.0, np.array([[e, *(sgn * UNIT[load] * f)]]), omega, d, vn))
                        keys.append((vn, state, zs, load, sgn))
    res = dict(zip(keys, run_batch(a.work, specs, a.ntasks), strict=True))
    for vn in a.variants:
        for state in ("rot", "stat"):
            n0 = res[(vn, state, None, None, 0.0)]
            rec = {"noload_tip": [n0["tip_flap_m"], n0["tip_edge_m"], n0["tip_twist_deg"]], "z_qp": n0["z_qp"], "cols": {}}
            for zs in a.stations:
                for load in ("flap", "edge", "tors"):
                    rp, rm = res[(vn, state, zs, load, 1.0)], res[(vn, state, zs, load, -1.0)]
                    # central difference per unit load; flap [m/N], edge [m/N], twist [rad/(N or N m)]
                    sc = 1.0 / (2.0 * UNIT[load])
                    prof = {k: ((np.array(rp[k + "_qp"]) - np.array(rm[k + "_qp"])) * sc).tolist() for k in ("flap", "edge")}
                    prof["twist"] = (np.deg2rad(np.array(rp["twist_qp_deg"]) - np.array(rm["twist_qp_deg"])) * sc).tolist()
                    rec["cols"][f"{zs:g}/{load}"] = {"profile": prof, "tip": [(rp["tip_flap_m"] - rm["tip_flap_m"]) * sc, (rp["tip_edge_m"] - rm["tip_edge_m"]) * sc,
                                                                                np.deg2rad(rp["tip_twist_deg"] - rm["tip_twist_deg"]) * sc],
                                                     "nonlinearity_tip_flap": float((rp["tip_flap_m"] + rm["tip_flap_m"] - 2 * n0["tip_flap_m"]) / (rp["tip_flap_m"] - rm["tip_flap_m"]))}
            out["states"].setdefault(vn, {})[state] = rec
    write(out, a.out)


def write(out, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out) + "\n")
    print("written", path, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("converge", "main", "comp", "collect"))
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ntasks", type=int, default=4)
    ap.add_argument("--ups", type=float, nargs="+", default=[0.0, 4.0])  # main: up 0 once, each other up in both frames
    ap.add_argument("--orders", type=int, nargs="+", default=[10, 16, 20, 24, 28, 32, 40, 48])
    ap.add_argument("--gauss-orders", type=int, nargs="+", default=[10, 16, 24, 32, 40, 48])
    ap.add_argument("--refines", type=int, nargs="+", default=[8, 32])
    ap.add_argument("--kinds", nargs="+", default=["noload", "rot", "stat", "x1"], choices=["noload", "rot", "stat", "x1"])
    ap.add_argument("--quadrature", type=int, default=2)
    ap.add_argument("--order", type=int, default=10)
    ap.add_argument("--refine", type=int, default=2)
    ap.add_argument("--variants", nargs="+", default=["deck", "full", "full_m"])
    ap.add_argument("--stations", type=float, nargs="+", default=list(STATIONS))
    a = ap.parse_args()
    import aeroelast

    print("aeroelast.__file__ =", aeroelast.__file__, flush=True)
    {"converge": mode_converge, "main": mode_main, "comp": mode_comp, "collect": mode_collect}[a.mode](a)


if __name__ == "__main__":
    main()
