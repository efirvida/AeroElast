"""Why the twist under the edge load changes sign: an independent cantilever computed from statics on its deformed curve.

The section forces of a cantilever under dead loads follow from equilibrium alone, so the blade is integrated from the root with the 6x6 stiffness of the beam reference
(SONATA 0R), without BeamDyn and without shell elements. Then single ingredients are switched: the same LINEAR response is repeated on an unloaded blade whose axis is
already displaced by a fraction of the mean deflection. Usage: scripts/aeroenv.sh python tools/edge_torsion_lever.py
"""
import json, sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
SHARE, HUB, R = {"F": 0.115, "E": 0.245, "M": 0.023}, 3.97, 120.97
AT = (0.4, 0.6, 0.8, 0.9)
TO_BEAM = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])  # blade frame (x towards the leading edge, y downwind) to beam frame (x downwind, y trailing edge)


def data(sign, ds=0.5):
    import l5tw_t133_split as T
    import l5tw_t5d_core as C5D
    import l5tw_t53_bd as B

    B.harness()
    import l5_oneway_bd_parity as bp
    import twist_p1 as tp

    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    d = np.load(T._p("n20")["loads"])
    X = C5D.to_blade_frame_points(d["X"], T.PRECONE, (0.0, 0.0, -HUB)) @ TO_BEAM.T
    f = {c: C5D.to_blade_frame_vectors(d[c], T.PRECONE) @ TO_BEAM.T for c in ("total", "F", "E", "M")}
    n = int(round(kp[-1, 2] / ds))
    z = np.linspace(0, kp[-1, 2], n + 1)
    from scipy.interpolate import CubicSpline

    c = np.column_stack([CubicSpline(kp[:, 2], kp[:, 0])(z), CubicSpline(kp[:, 2], kp[:, 1])(z), z])
    tw = np.radians(np.interp(z, kp[:, 2], kp[:, 3])) * sign
    t = np.gradient(c, axis=0)
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    E0 = np.zeros((n + 1, 3, 3))
    for i in range(n + 1):  # smallest rotation from z to the tangent, then the structural twist
        v = np.cross([0, 0, 1], t[i])
        s = np.linalg.norm(v)
        tilt = Rotation.from_rotvec(v / max(s, 1e-15) * np.arctan2(s, t[i][2])).as_matrix()
        E0[i] = tilt @ Rotation.from_rotvec([0, 0, tw[i]]).as_matrix()
    q = json.loads((REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json").read_text())
    eta, K = np.array(q["eta"]), np.array(q["K"])
    K = 0.5 * (K + K.transpose(0, 2, 1))
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]
    Ki = np.stack([[np.interp(s / s[-1], eta, K[:, a, b]) for b in range(6)] for a in range(6)]).transpose(2, 0, 1)
    own = np.clip(np.round(X[:, 2] / z[-1] * n).astype(int), 1, n)
    arm = X - c[own]
    L = {}
    for name, g in f.items():
        F = np.stack([np.bincount(own, g[:, a], n + 1) for a in range(3)], 1)
        G = np.stack([[np.bincount(own, arm[:, a] * g[:, b], n + 1) for b in range(3)] for a in range(3)]).transpose(2, 0, 1)  # sum of arm (x) force: turns with the section
        L[name] = (F, G)
    return z, c, E0, np.linalg.inv(Ki), L


def solve(c, E0, C, load, tol=1e-10):
    """Deformed axis and section rotations of the cantilever; the arms of the loads turn with their section, the forces keep their direction."""
    F, G = load
    n, ds = len(c), np.diff(c, axis=0)
    r, Q = c.copy(), np.tile(np.eye(3), (n, 1, 1))
    eps = np.array([[0, 0, 0], [0, 0, 1], [0, -1, 0]]), np.array([[0, 0, -1], [0, 0, 0], [1, 0, 0]]), np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
    relax = 1.0
    last = np.inf
    for it in range(400):
        W = np.einsum("nab,nbc->nac", Q, G)
        m = np.stack([np.einsum("ab,nab->n", e, W) for e in eps], 1)
        N = np.cumsum(F[::-1], 0)[::-1]
        A = np.cumsum((np.cross(r, F) + m)[::-1], 0)[::-1]
        mid, Qm = 0.5 * (r[1:] + r[:-1]), Q[:-1]
        T = np.einsum("nab,nbc->nac", Qm, 0.5 * (E0[1:] + E0[:-1]))
        Nm, Mm = N[1:], A[1:] - np.cross(mid, N[1:])
        loc = np.concatenate([np.einsum("nba,nb->na", T, Nm), np.einsum("nba,nb->na", T, Mm)], 1)
        e = np.einsum("nab,nb->na", 0.5 * (C[1:] + C[:-1]), loc)
        h = np.linalg.norm(ds, axis=1)
        w = np.einsum("nab,nb->na", T, e[:, 3:]) * h[:, None]
        step = Rotation.from_rotvec(w).as_matrix()
        Q2 = np.empty_like(Q)
        Q2[0] = np.eye(3)
        for i in range(n - 1):
            Q2[i + 1] = step[i] @ Q2[i]
        half = Rotation.from_rotvec(0.5 * w).as_matrix()
        d = np.einsum("nab,nb->na", half @ Q2[:-1], ds) + np.einsum("nab,nb->na", T, e[:, :3]) * h[:, None]
        r2 = np.vstack([c[0], c[0] + np.cumsum(d, 0)])
        gap = np.abs(r2 - r).max()
        if gap > last:
            relax = max(0.5 * relax, 0.1)
        last = gap
        r = r + relax * (r2 - r)
        Q = Rotation.from_rotvec(relax * Rotation.from_matrix(np.einsum("nab,ncb->nac", Q2, Q)).as_rotvec()).as_matrix() @ Q
        if gap < tol:
            return r, Q
    raise RuntimeError(f"no convergence: {gap:.1e}")


def rdz(Q):
    v = Rotation.from_matrix(Q).as_rotvec()
    t = np.maximum(np.linalg.norm(v, axis=1), 1e-300)
    return np.degrees(4 * np.arctan(np.tan(t / 4) * v[:, 2] / t))


def add(a, b, s=1.0):
    return a[0] + s * b[0], a[1] + s * b[1]


def main():
    at = lambda v, z: [round(float(np.interp(x * R - HUB, z, v)), 4) for x in AT]  # noqa: E731
    ref = {k: json.loads((REPO / f"logs/shell_shear_sign/beam_w0_{k}.json").read_text()) for k in ("F", "E")}
    err, keep = {}, {}
    for sign in (1, -1):  # the sign of the deck twist is chosen on BENDING only
        z, c, E0, C, L = data(sign)
        zero = (np.zeros_like(L["E"][0]), np.zeros_like(L["E"][1]))
        lin = {}
        for k in ("F", "E"):
            r, Q = solve(c, E0, C, add(zero, L[k], 0.01 * SHARE[k]))
            lin[k] = {"flap": (r - c)[:, 0] * 100, "edge": (r - c)[:, 1] * 100, "rdzr": rdz(Q) * 100}
        err[sign] = max(abs(np.interp(0.8 * R - HUB, z, lin[k][a]) / np.interp(0.8 * R - HUB, ref[k]["z"], ref[k][a]["linear"]) - 1) for k, a in (("F", "flap"), ("E", "edge")))
        for k in ("F", "E"):
            print(f"sign {sign:+d} {k} linear, here / BeamDyn: " + " | ".join(f"{a} {at(lin[k][a], z)} / {at(ref[k][a]['linear'], ref[k]['z'])}" for a in ("flap", "edge", "rdzr")))
        keep[sign] = z, c, E0, C, L, zero, lin
    sign = min(err, key=err.get)
    print(f"deck twist sign {sign:+d} (bending error {err})")
    z, c, E0, C, L, zero, lin = keep[sign]
    out = {"twist_sign": sign, "bending_error": err[sign], "z": z.tolist(), "linear_E": lin["E"]["rdzr"].tolist()}

    def response(curve, frames, mean, k="E"):
        a, b = (rdz(solve(curve, frames, C, add(mean, L[k], s * SHARE[k]))[1]) for s in (1, -1))
        return 0.5 * (a - b)

    full = response(c, E0, L["total"])
    print("E about the mean load, here  ", at(full, z))
    print("E about the mean load, BeamDyn", at(ref["E"]["rdzr"]["nonlinear"], ref["E"]["z"]))
    r, Q = solve(c, E0, C, L["total"])
    out["nonlinear_E"], out["axis"], out["axis_mean"] = full.tolist(), c.tolist(), r.tolist()
    print("same linear response on an UNLOADED blade whose axis is moved by a fraction of the mean deflection:")
    out["shape_only"] = {}
    for a in (0, 0.25, 0.5, 0.75, 1.0):
        curve = solve(c, E0, C, add(zero, L["total"], a)) if 0 < a else (c, np.tile(np.eye(3), (len(c), 1, 1)))
        frames = curve[1] @ E0
        G = {k: (L[k][0], curve[1] @ L[k][1]) for k in ("E",)}
        u = 0.01 * SHARE["E"]
        p, m = (rdz(solve(curve[0], frames, C, (s * u * G["E"][0], s * u * G["E"][1]))[1]) for s in (1, -1))
        v = 0.5 * (p - m) * 100
        out["shape_only"][str(a)] = v.tolist()
        print(f"   {a:4.2f}: tip offset from the root axis {curve[0][-1, 0] - c[0, 0]:+6.2f} m  twist {at(v, z)}")
    # classic second-order torque of a bent beam: M_edge (curvature of the flap bending) - M_flap (curvature of the edge bending)
    def moments(load):
        F, G = load
        A = np.cumsum(np.cross(c, F)[::-1], 0)[::-1] + np.cumsum(np.stack([G[:, 1, 2] - G[:, 2, 1], G[:, 2, 0] - G[:, 0, 2], G[:, 0, 1] - G[:, 1, 0]], 1)[::-1], 0)[::-1]
        return A - np.cross(c, np.cumsum(F[::-1], 0)[::-1])

    Mt = np.einsum("nba,nb->na", E0, moments(L["total"]))
    Me = np.einsum("nba,nb->na", E0, moments(L["E"])) * SHARE["E"]
    ds = np.r_[0, np.linalg.norm(np.diff(c, axis=0), axis=1)]
    gj = 1 / C[:, 5, 5]
    k = lambda M: np.einsum("nab,nb->na", C[:, 3:5, 3:5], M[:, :2])  # noqa: E731  curvatures of the two bendings
    # equilibrium of a curved beam: T' = -(curvature x moment) along the axis, so the torque of a section is the sum of that product from it to the tip
    twist = lambda q: np.degrees(np.cumsum(np.cumsum((q * ds)[::-1])[::-1] / gj * ds))  # noqa: E731
    first = twist(k(Mt)[:, 0] * Me[:, 1] - k(Mt)[:, 1] * Me[:, 0])
    second = twist(k(Me)[:, 0] * Mt[:, 1] - k(Me)[:, 1] * Mt[:, 0])
    out["formula"] = {"edge moment on flap curvature": first.tolist(), "flap moment on edge curvature": second.tolist()}
    print("change of the twist by the full calculation   ", at(full - lin["E"]["rdzr"], z))
    print("change by the shape alone                     ", at(np.array(out["shape_only"]["1.0"]) - lin["E"]["rdzr"], z))
    print("formula: edge moment on the flap curvature    ", at(first, z))
    print("formula: flap moment on the edge curvature    ", at(second, z))
    print("formula: sum                                  ", at(first + second, z))
    print("EI flap / EI edge                             ", at(np.minimum(1 / C[:, 3, 3], 1 / C[:, 4, 4]) / np.maximum(1 / C[:, 3, 3], 1 / C[:, 4, 4]), z))
    (REPO / "logs/shell_shear_sign/edge_torsion_lever.json").write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
