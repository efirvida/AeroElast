"""T70 / S47: the BeamDyn driver load frame at precone != 0 -- RED/GREEN cases for the tools' root-orientation / load mapping.

The BeamDyn 5.0 driver (``openfast-src/modules/beamdyn/src/Driver_Beam_Subs.f90``) reads a point load row ``eta Fx Fy Fz Mx My Mz`` and, through the mesh mapping
``Transfer_Point_to_Point(mplLoads -> u%PointLoad)`` and ``BD_InputGlobalLocal`` (``BeamDyn.f90:5471``), applies it to the blade; the frame is established by the cases below, not
assumed.  Every case is a statement about *physics that cannot depend on the harness*, measured through the harness's own public path
(``l7l_bd.scaled_rows`` + ``l7l_bd.run_batch``, i.e. whatever mapping and driver the tools currently use), so the same file is RED on the defective mapping and GREEN on the fixed one:

  INV    the same physical blade-frame load set (production rows x0.01, omega 0, gravity 0, order 32 refine 32) applied to the precone 0 and the precone -4 (``up`` 4) models gives the
         same blade-frame tip flap / edge / twist (frame indifference of a static blade): |rel| <= TOL_INV; likewise the single interior force / moment rows;
  CLOSED the omega-0 tip response of the production rows equals the exact closed form of the deck 6x6 (``l7l_closed.respond``, no BeamDyn, no cone) to TOL_CF at both precones
         (T67: closed form = BeamDyn at precone 0 to 0.02 / 0.04 / 0.12 %); the rows' resultants are of known magnitude (twist = int M_z / GJ along the beam plus the load-offset terms);
         single rows are not compared with the closed form (discretisation-limited near the tip at precone 0 already, see below);
  SNAP   the rows are moved onto the nearest GLL node with the blade-frame offset moment before the driver reads them (``l7c_cone_beamdyn.snap_rows_to_nodes``; the driver's own point-to-node
         lever arm is evaluated in the rotated global frame while F and M are read in the blade frame, so an off-node load picks up ~ sin(cone) r F): at precone 0, where BeamDyn's own transfer
         is correct, the snapped production rows reproduce the unsnapped ones to TOL_SNAP (asserted: these rows enter every reported number); the single rows are printed as diagnostics
         (Fy / Fz at eta 0.7 differ 0.8 / 0.35 % in their tiny twist / flap, a ~3 mm convention difference of the load-point position between BeamDyn's polynomial geometry and the key-point
         spline, 2e-5 m and 5e-4 deg absolute) together with the precone -4 unsnapped response (not asserted);
  STATE  the rated no-load state of the coned blade (7.56 rpm, tip flap 1.13379 m, twist -0.49108 deg, RootMyr 4.6400 MN m at order 10 refine 2) is the one the T55 harness validated against
         full OpenFAST (L95: 0.02 %): the root-orientation change must not move it (PRESERVE).

Tolerances (written before the run): TOL_INV 0.3 %, TOL_CF 0.3 %, TOL_SNAP 0.3 %, TOL_STATE 0.05 %.  Rationale: the T67 closed-form-vs-BeamDyn agreement at precone 0 is 0.12 % in twist, and the
single-precision BeamDyn driver output of an interior load at a rotated root agrees with the straight one to 0.3 % at worst in the probe (``logs/l3v2/p7m70/probe*.txt``);
the defect being fixed moves the omega-0 twist by +2.7 .. +6.4 % (L113), 10-20x the bound.  A bound is never widened to turn a case green.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7m_frame.py --work <dir> [--out <json>] [--order 32 --refine 32]
Exit status 1 when any case fails.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7c_cone_beamdyn as C  # noqa: E402
import l7l_bd as B  # noqa: E402
import l7l_closed as L  # noqa: E402

TOL_INV = 3e-3
TOL_CF = 3e-3
TOL_STATE = 5e-4
TOL_SNAP = 3e-3
UPS = (0.0, 4.0)
# the single rows: (label, eta, column in (eta F M), magnitude [N or N m]); eta 0.648 is a GLL node of the order-10 element, 0.7 an off-node station
SINGLES = (("Fy_eta0.7", 0.7, 2, 1.0e4), ("Fz_eta0.7", 0.7, 3, 1.0e4), ("Fx_eta0.7", 0.7, 1, 1.0e4), ("Mz_eta0.7", 0.7, 6, 1.0e5), ("Mx_eta0.7", 0.7, 4, 1.0e5),
           ("Fz_tip", 1.0, 3, 1.0e4), ("Mz_tip", 1.0, 6, 1.0e4))
NOLOAD_O10 = {"tip_flap_m": 1.13378656, "tip_edge_m": 0.0449534245, "tip_twist_deg": -0.4910806716115604, "RootMyr": 4.6399605e6}  # logs/l3v2/p7c/cone_beamdyn.json up+4 noload (T0 False harness, L95)


def single_row(eta, col, mag):
    r = np.zeros((1, 7))
    r[0, 0], r[0, col] = eta, mag
    return r


def tip(r):
    return np.array([r["tip_flap_m"], r["tip_edge_m"], r["tip_twist_deg"]])


TWIST_FLOOR_DEG = 1.0e-3  # the single-precision BeamDyn driver output resolves ~1e-7 of the largest value; below 1e-3 deg a twist is not a response worth a relative bound


def rel(a, b):
    """Max of the translation-vector relative difference |d(flap, edge)| / |(flap, edge)| and the twist relative difference |d twist| / max(|twist|, TWIST_FLOOR_DEG)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(max(np.linalg.norm(a[:2] - b[:2]) / max(np.linalg.norm(b[:2]), 1e-12), abs(a[2] - b[2]) / max(abs(b[2]), TWIST_FLOOR_DEG)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--order", type=int, default=32)
    ap.add_argument("--refine", type=int, default=32)
    ap.add_argument("--ntasks", type=int, default=8)
    ap.add_argument("--legacy", action="store_true", help="the defective T55-T67 mapping (the RED of this file): rows rotated by D^T, GlbRotBladeT0 False, no snapping")
    a = ap.parse_args()
    C.LEGACY["on"] = a.legacy
    d = {"quadrature": 2, "order_elem": a.order, "refine": a.refine}
    prod = B.production_rows()
    specs, keys = [], []

    def add(key, up, rows, omega, disc=d):
        specs.append((f"fr_{'_'.join(map(str, key))}_up{up:g}", up, rows, omega, disc, "deck"))
        keys.append((key, up))

    for up in UPS:
        add(("prod_stat",), up, B.scaled_rows(prod, 0.01, up), 0.0)
        add(("prod_stat_x1",), up, B.scaled_rows(prod, 1.0, up), 0.0)
        for lab, eta, col, mag in SINGLES:
            add((lab,), up, B.scaled_rows(single_row(eta, col, mag), 1.0, up), 0.0)
    d10 = {"quadrature": 2, "order_elem": 10, "refine": 2}
    add(("noload_rated_o10",), 4.0, None, C.OMEGA, d10)
    res = dict(zip(keys, B.run_batch(a.work, specs, a.ntasks), strict=True))
    # unsnapped rows (BeamDyn's own point-to-node transfer), same cases, other case directory names
    C.SNAP["on"] = False
    specs_u = [(f"u{sp[0]}", *sp[1:]) for sp in specs if not sp[0].startswith("fr_noload")]
    keys_u = [k for k, sp in zip(keys, specs, strict=True) if not sp[0].startswith("fr_noload")]
    res_u = dict(zip(keys_u, B.run_batch(a.work, specs_u, a.ntasks), strict=True))
    C.SNAP["on"] = True
    bad = [k for k, r in res.items() if "error" in r]
    if bad:
        print("RUN ERRORS", bad)
        sys.exit(2)

    kp = B.keypoints()
    arrays = L.deck_arrays(kp, "full")

    def closed(rows):
        return L.respond(kp, arrays, rows)[-1] * np.array([1.0, 1.0, 180.0 / np.pi])  # flap [m], edge [m], twist [deg] at the tip

    out, fails = {"disc": d, "tol": {"inv": TOL_INV, "closed": TOL_CF, "state": TOL_STATE}, "inv": {}, "closed": {}, "state": {}}, []
    labels = [("prod_stat",), ("prod_stat_x1",)] + [(s[0],) for s in SINGLES]
    for lab in labels:
        t0, t4 = tip(res[(lab, 0.0)]), tip(res[(lab, 4.0)])
        e = rel(t4, t0)
        out["inv"][lab[0]] = {"up0": t0.tolist(), "up4": t4.tolist(), "max_rel": e}
        ok = e <= TOL_INV
        print(f"INV    {lab[0]:13s} up0 {t0[0]:10.5f} {t0[1]:9.5f} {t0[2]:9.5f}  up4 {t4[0]:10.5f} {t4[1]:9.5f} {t4[2]:9.5f}  max rel {e:9.2e}  {'PASS' if ok else 'FAIL'}")
        if not ok:
            fails.append(("INV", lab[0]))
    # single rows are NOT compared with the closed form: a point load in the soft near-tip region is discretisation-limited in BeamDyn even at precone 0 (tip torque 3.250 vs 3.476 deg,
    # 6.5 %, order 32 refine 32; K66 falls 190x in the last 5 %, T67) so they carry no 0.3 % reference; the smooth production load set does (0.1 % at precone 0)
    cf_rows = {"prod_stat": B.scaled_rows(prod, 0.01, 0.0, frame="raw")}
    for lab, rows in cf_rows.items():
        ref = closed(rows)
        for up in UPS:
            t = tip(res[((lab,), up)])
            e = rel(t, ref)
            out["closed"][f"{lab}_up{up:g}"] = {"bd": t.tolist(), "closed": ref.tolist(), "max_rel": e}
            ok = e <= TOL_CF
            print(f"CLOSED {lab:13s} up{up:g} BD {t[0]:10.5f} {t[1]:9.5f} {t[2]:9.5f}  closed {ref[0]:10.5f} {ref[1]:9.5f} {ref[2]:9.5f}  max rel {e:9.2e}  {'PASS' if ok else 'FAIL'}")
            if not ok:
                fails.append(("CLOSED", f"{lab}_up{up:g}"))
    out["snap"] = {}
    for lab in labels:
        ts, tu = tip(res[(lab, 0.0)]), tip(res_u[(lab, 0.0)])
        t4u = tip(res_u[(lab, 4.0)])
        e, e4 = rel(ts, tu), rel(t4u, tu)
        out["snap"][lab[0]] = {"snapped_up0": ts.tolist(), "native_up0": tu.tolist(), "native_up4": t4u.tolist(), "rel_snapped_vs_native_up0": e, "rel_native_up4_vs_up0": e4}
        ok = e <= TOL_SNAP or not lab[0].startswith("prod")
        print(f"SNAP   {lab[0]:13s} up0 snapped {ts[0]:10.5f} {ts[1]:9.5f} {ts[2]:9.5f}  native {tu[0]:10.5f} {tu[1]:9.5f} {tu[2]:9.5f}  rel {e:9.2e}  {'PASS' if ok else 'FAIL'}{'' if lab[0].startswith('prod') or e <= TOL_SNAP else ' (diag)'}   (native up4 vs native up0 {e4:9.2e}, diagnostic)")
        if not ok:
            fails.append(("SNAP", lab[0]))
    r = res[(("noload_rated_o10",), 4.0)]
    for k, v in NOLOAD_O10.items():
        val = r["root"]["RootMyr"] if k == "RootMyr" else r[k]
        e = abs(val - v) / abs(v)
        out["state"][k] = {"value": val, "reference": v, "rel": e}
        ok = e <= TOL_STATE
        print(f"STATE  {k:13s} {val:14.8g} ref {v:14.8g} rel {e:9.2e}  {'PASS' if ok else 'FAIL'}")
        if not ok:
            fails.append(("STATE", k))
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(out, indent=1) + "\n")
    print("FAILED:", fails if fails else "none")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
