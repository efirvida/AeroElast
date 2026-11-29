"""T67 / S47 (2): BeamDyn discretisation convergence table from ``l7l_bd.py converge`` (json), against the closed-form deck solution at omega 0.

Per discretisation (quadrature q: 1 Gauss, 2 trapezoid; order_elem o; refine r): tip flap / edge / twist of the linear total (noload + 100 (x0.01 - noload),
about the centrifugal state, as ``l7k_bd``) and the nonlinear total (loads x1, rated), the omega-0 aero tip response (100 x stat), and for the trapezoid rule the
twist profile (linear total) at z >= 90 m.  Convergence: relative change of the tip twist between consecutive refinements (criterion 1 %, S47) and rms change of the
z >= 90 profile.  Reference: ``l7l_closed.respond`` (deck 6x6, full compliance, key-point tangent, BD twist sign) for the same production rows at omega 0: the exact linear
solution BeamDyn must approach when it is converged (it does not carry the rotation, so only the ``stat`` column is compared with it).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7l_cvreport.py <bd_converge.json[,more.json]> <out.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7l_bd as BD  # noqa: E402
import l7l_closed as CL  # noqa: E402
import twist_p1 as tp  # noqa: E402

KEYS = ("tip_flap_m", "tip_edge_m", "tip_twist_deg")


def lin(c, key):
    n0 = c["noload"][key]
    return n0 + 100.0 * (c["rot"][key] - n0)


def profile_lin(c):
    if "z_qp" not in c["rot"] or "z_qp" not in c["noload"]:
        return None
    z = np.array(c["rot"]["z_qp"])
    n0, r = np.array(c["noload"]["twist_qp_deg"]), np.array(c["rot"]["twist_qp_deg"])
    return z, n0 + 100.0 * (r - n0)


def closed_form():
    kp = tp.read_keypoints((BD.p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    rows = BD.production_rows()
    out = {}
    for v in ("full", "diag"):
        arr = CL.deck_arrays(kp, v)
        prof = CL.respond(kp, arr, rows)
        out[v] = {"flap": float(prof[-1, 0]), "edge": float(prof[-1, 1]), "twist_deg": float(np.rad2deg(prof[-1, 2])), "z": arr[2].tolist(), "twist_prof_deg": np.rad2deg(prof[:, 2]).tolist()}
    return out


def main():
    d = {"discs": {}}
    for part in sys.argv[1].split(","):  # several jsons (interrupted / split runs) merge per (disc, up, kind); later files win
        for name, dd in json.loads(Path(part).read_text())["discs"].items():
            tgt = d["discs"].setdefault(name, {"disc": dd["disc"], "cases": {}})
            for up, kinds in dd["cases"].items():
                tgt["cases"].setdefault(up, {}).update({k: v for k, v in kinds.items() if "error" not in v})
    cf = closed_form()
    res = {"closed_form_omega0": {k: {m: v[m] for m in ("flap", "edge", "twist_deg")} for k, v in cf.items()}, "discs": {}}
    print("closed form (deck full 6x6, omega 0, production rows): " + " | ".join(f"{k} flap {v['flap']:.4f} edge {v['edge']:.4f} twist {v['twist_deg']:.4f}" for k, v in cf.items()))
    rows = []
    for name, dd in d["discs"].items():
        for up, c in dd["cases"].items():
            if any(k not in c for k in ("noload", "rot", "stat")):
                rows.append((name, up, None))
                continue
            rec = {"lin": [lin(c, k) for k in KEYS], "nonlin": [c["x1"][k] if "x1" in c else float("nan") for k in KEYS], "stat": [100.0 * c["stat"][k] for k in KEYS], "disc": dd["disc"]}
            pr = profile_lin(c)
            if pr is not None:
                z, tw = pr
                rec["profile_z90"] = {"z": z[z >= 90].tolist(), "twist_lin_deg": tw[z >= 90].tolist()}
            rows.append((name, up, rec))
            res["discs"].setdefault(name, {})[up] = rec
    print(f"{'disc':10s} {'up':5s} | lin flap  edge   twist  | nonlin flap  edge   twist | omega0 aero flap edge twist   (closed-form twist ratio)")
    for name, up, rec in rows:
        if rec is None:
            print(f"{name:10s} {up:5s} | failed / incomplete")
            continue
        ratio = rec["stat"][2] / cf["full"]["twist_deg"] if up == "up0" else float("nan")
        print(f"{name:10s} {up:5s} | {rec['lin'][0]:8.4f} {rec['lin'][1]:7.4f} {rec['lin'][2]:8.4f} | {rec['nonlin'][0]:8.4f} {rec['nonlin'][1]:7.4f} {rec['nonlin'][2]:8.4f} "
              f"| {rec['stat'][0]:8.4f} {rec['stat'][1]:7.4f} {rec['stat'][2]:8.4f}  ({ratio:.4f})")
    # refinement changes: the sequence q2 r32 over orders, q2 refine at fixed order, q1 over orders
    print("== relative change of the tip twist between consecutive refinements (%), lin / nonlin / omega-0 aero")
    seqs = {"q2 r32 order": [(f"q2o{o}r32") for o in sorted({v['disc']['order_elem'] for n, v in d['discs'].items() if v['disc']['quadrature'] == 2})],
            "q1 order": [(f"q1o{o}r2") for o in sorted({v['disc']['order_elem'] for n, v in d['discs'].items() if v['disc']['quadrature'] == 1})]}
    res["steps"] = {}
    for label, names in seqs.items():
        for up in ("up0", "up4"):
            prev = None
            for n in names:
                rec = res["discs"].get(n, {}).get(up)
                if rec is None:
                    continue
                if prev is not None:
                    st = [100.0 * (rec[k][2] / prev[1][k][2] - 1.0) for k in ("lin", "nonlin", "stat")]
                    res["steps"][f"{label}/{up}/{prev[0]}->{n}"] = st
                    print(f"  {label:13s} {up}: {prev[0]:9s} -> {n:9s}  " + "  ".join(f"{x:+7.2f}" for x in st))
                prev = (n, rec)
    for o in sorted({v['disc']['order_elem'] for v in d['discs'].values() if v['disc']['quadrature'] == 2}):
        for up in ("up0", "up4"):
            a, b = res["discs"].get(f"q2o{o}r8", {}).get(up), res["discs"].get(f"q2o{o}r32", {}).get(up)
            if a and b:
                print(f"  refine 8 -> 32 at order {o:2d} {up}: " + "  ".join(f"{100.0 * (b[k][2] / a[k][2] - 1.0):+7.2f}" for k in ("lin", "nonlin", "stat")))
    # profile change z >= 90 (trapezoid, r32) between consecutive orders
    print("== z >= 90 twist profile (linear total) rms change between consecutive orders [deg] and relative to the profile rms")
    for up in ("up0", "up4"):
        prev = None
        for o in sorted({v['disc']['order_elem'] for v in d['discs'].values() if v['disc']['quadrature'] == 2}):
            rec = res["discs"].get(f"q2o{o}r32", {}).get(up)
            if rec is None or "profile_z90" not in rec:
                continue
            z, tw = np.array(rec["profile_z90"]["z"]), np.array(rec["profile_z90"]["twist_lin_deg"])
            if prev is not None:
                tw0 = np.interp(z, prev[0], prev[1])
                print(f"  {up} o{prev[2]} -> o{o}: rms diff {np.sqrt(np.mean((tw - tw0) ** 2)):.4f} deg ({100 * np.sqrt(np.mean((tw - tw0) ** 2)) / np.sqrt(np.mean(tw ** 2)):.2f} % of rms twist)")
            prev = (z, tw, o)
    Path(sys.argv[2]).write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    main()
