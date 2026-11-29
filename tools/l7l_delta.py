"""T67 / S47 (1) closure test of the cross-compliance reading, in closed form.

If the shell's larger flap->edge coupling is a different principal-axis orientation of its sections (real structure), then rotating the deck's sections by a
spanwise offset delta(z) fitted ONLY to the shell's unit-load response must also reproduce the shell's production-load tip edge excess over BeamDyn (the partition remainder R),
which is a different measurement.  Steps (``tools/l7l_closed.py`` machinery, BD twist sign, properties = deck x S-1 table as the BeamDyn ``full`` variant):
  1  rho_shell(z_k) = u_edge'' / u_flap'' of the shell tip-flap-load response (conj read, K0) over stations (z_{k-1}, z_k, z_{k+1}), k = 1 .. n-3 (z 25 .. 100);
  2  delta_k (deg) at those z, linearly interpolated, clamped outside: least squares of rho_closed(delta) - rho_shell (same finite-difference stencil on the closed-form response);
  3  with delta: closed-form tip flap / edge / twist of the production rows (omega 0) and the unit-load tip 3x3, vs without delta (deck x table).
    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7l_delta.py <comp_N.json> <out.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7l_bd as BD  # noqa: E402
import l7l_closed as CL  # noqa: E402
import twist_p1 as tp  # noqa: E402


def d2(z, v):
    (z0, z1, z2), (v0, v1, v2) = z, v
    return 2.0 * ((v2 - v1) / (z2 - z1) - (v1 - v0) / (z1 - z0)) / (z2 - z0)


def rho_from(C, zs, t):
    return np.array([d2([zs[i] for i in (k - 1, k, k + 1)], [C[i, 1, t, 0] for i in (k - 1, k, k + 1)]) /
                     d2([zs[i] for i in (k - 1, k, k + 1)], [C[i, 0, t, 0] for i in (k - 1, k, k + 1)]) for k in range(1, t - 1)])


def closed_C(kp, zs, delta_fn):
    arr = CL.deck_arrays(kp, "full_tab", delta_fn)
    z = arr[2]
    n = len(zs)
    C = np.zeros((n, 3, n, 3))
    for s in (n - 1,):
        for j in range(3):
            prof = CL.respond(kp, arr, CL.unit_row(kp, zs[s], j))
            for r in range(n):
                C[r, :, s, j] = [np.interp(zs[r], z, prof[:, i]) for i in range(3)]
    return C, arr


def main():
    sh = json.loads(Path(sys.argv[1]).read_text())
    zs = np.array(sh["stations_zbar"])
    t = len(zs) - 1
    Cs = np.array(sh["states"]["K0"]["conj"])
    kp = BD.keypoints()
    rho_s = rho_from(Cs, zs, t)
    zk = zs[1:t - 1]
    mk = lambda d: (lambda z: np.interp(z, zk, d))  # noqa: E731

    def resid(d):
        C, _ = closed_C(kp, zs, mk(d))
        return rho_from(C, zs, t) - rho_s

    r0 = resid(np.zeros(len(zk)))
    sol = least_squares(resid, np.zeros(len(zk)), diff_step=1e-2, x_scale=1.0)
    d = sol.x
    print(f"stations z_k {np.round(zk, 1).tolist()}\nrho shell {np.round(rho_s, 4).tolist()}\nrho closed (no delta) {np.round(r0 + rho_s, 4).tolist()}\n"
          f"delta [deg] {np.round(d, 3).tolist()}\nrho closed (delta) {np.round(sol.fun + rho_s, 4).tolist()} (cost {sol.cost:.2e})")
    out = {"z_k": zk.tolist(), "rho_shell": rho_s.tolist(), "rho_closed0": (r0 + rho_s).tolist(), "delta_deg": d.tolist(), "rho_closed_delta": (sol.fun + rho_s).tolist()}
    rows = BD.production_rows()
    for nm, fn in (("table", None), ("table+delta", mk(d))):
        arr = CL.deck_arrays(kp, "full_tab", fn)
        prof = CL.respond(kp, arr, rows)
        C, _ = closed_C(kp, zs, fn)
        out[nm] = {"production_tip": [float(prof[-1, 0]), float(prof[-1, 1]), float(np.rad2deg(prof[-1, 2]))], "unit_tip": C[t, :, t, :].tolist(),
                   "edge_profile": {f"{z:.1f}": float(np.interp(z, arr[2], prof[:, 1])) for z in (25, 40, 55, 70, 85, 100, 110)}}
        print(f"{nm:12s} production rows omega 0: tip flap {prof[-1, 0]:.4f} edge {prof[-1, 1]:.4f} twist {np.rad2deg(prof[-1, 2]):.4f} deg; unit tip Cfe {C[t, 1, t, 0]:.4e} Cef {C[t, 0, t, 1]:.4e} "
              f"(shell conj {Cs[t, 1, t, 0]:.4e})")
    out["edge_excess_closed_m"] = out["table+delta"]["production_tip"][1] - out["table"]["production_tip"][1]
    print(f"edge excess from delta alone (closed form): {out['edge_excess_closed_m']:+.4f} m")
    Path(sys.argv[2]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
