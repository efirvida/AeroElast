"""The beam of chapter 8 integrated directly, to check BeamDyn (validation report, chapter 8).

A cantilever under loads of fixed direction is statically determinate: the force and moment in every section follow from the loads beyond it and the deflected shape.
With the same geometrically exact strains, sections and loads as BeamDyn, the shape is found by integrating from the root and repeating until it stops moving.
There is no finite element here, so nothing depends on the order of BeamDyn's polynomial. BeamDyn itself is also run with polynomials of higher order.

Usage: beam_arbiter.py    needs IEA15_DECK_DIR; writes logs/shell_shear_sign/beam_arbiter.json
"""
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
import l5tw_t53_bd as B  # noqa: E402
import l5tw_t133_split as T  # noqa: E402
import twist_p1 as P  # noqa: E402

SHARE, STATIONS, LOADS = 0.245, (0.25, 0.4, 0.6, 0.7, 0.8, 0.9, 0.95), (0.0625, 0.15, 0.3, 0.5, 0.75, 1.0)
LOGS = REPO / "logs/shell_shear_sign"


class Beam:
    def __init__(self, deck, n_sub):
        self.eta, self.s, K, self.R0 = deck.dense(n_sub)
        frac = deck.arc_kp / deck.length
        at = lambda e: np.column_stack([np.interp(e, frac, deck.kp[:, a]) for a in range(3)])  # noqa: E731
        self.r0, self.at = at(self.eta), at
        self.step = np.diff(self.s)
        self.S = np.linalg.inv(0.5 * (K[1:] + K[:-1]))
        u, _, vt = np.linalg.svd(0.5 * (self.R0[1:] + self.R0[:-1]))
        self.Rm = u @ vt

    def solve(self, rows, tol=1e-11):
        """Position and elastic rotation (matrix) at every grid point under the point loads ``rows`` (eta F M)."""
        f, m, el = rows[:, 1:4], rows[:, 4:7], rows[:, 0]
        cell = np.clip(np.searchsorted(self.eta, el, side="right") - 1, 0, len(self.step) - 1)
        w = ((el - self.eta[cell]) / np.diff(self.eta)[cell])[:, None]
        mid = 0.5 * (self.eta[1:] + self.eta[:-1])
        beyond = el[None] > mid[:, None]
        r, Q = self.r0.copy(), np.tile(np.eye(3), (len(self.eta), 1, 1))
        for _it in range(200):
            p = r[cell] * (1 - w) + r[cell + 1] * w
            c = 0.5 * (r[1:] + r[:-1])
            N = beyond @ f
            M = beyond @ (m + np.cross(p, f)) - np.cross(c, N)
            new, turn = r.copy(), Q.copy()
            for i, h in enumerate(self.step):
                Qm = turn[i]
                for _ in range(3):  # the rotation at the middle of the cell
                    L = Qm @ self.Rm[i]
                    e = self.S[i] @ np.r_[L.T @ N[i], L.T @ M[i]]
                    Qm = Rotation.from_rotvec(0.5 * h * (L @ e[3:])).as_matrix() @ turn[i]
                L = Qm @ self.Rm[i]
                new[i + 1] = new[i] + Qm @ (self.r0[i + 1] - self.r0[i]) + h * (L @ e[:3])
                turn[i + 1] = Rotation.from_rotvec(h * (L @ e[3:])).as_matrix() @ turn[i]
            move = np.abs(new - r).max()
            r, Q = new, turn
            if move < tol * 100:
                return r, Q
        raise RuntimeError(f"no convergence, last movement {move:.1e} m")

    def twist(self, rows):
        q = self.solve(rows)[1]
        v = Rotation.from_matrix(q).as_rotvec()
        t = np.linalg.norm(v, axis=1)
        z = np.degrees(4 * np.arctan(np.tan(t / 4) * np.divide(v[:, 2], t, out=np.zeros_like(t), where=t > 0)))  # as BeamDyn's output is read
        return z

    def shift(self, rows):
        """Displacement (flap, edge) at every grid point, in the axes of BeamDyn."""
        return (self.solve(rows)[0] - self.r0)[:, :2]


def load_rows(d):
    """Mean load and edgewise part, slab by slab. The slabs are keyed by floor(z / slab), as they were made."""
    key = lambda z: np.floor(np.asarray(z) / d["config"]["slab_m"]).astype(int)  # noqa: E731
    total = np.array(d["rows"]["total"], float)
    edge = np.zeros_like(total)
    edge[:, 0] = total[:, 0]
    pos = {int(a): i for i, a in enumerate(key(d["z_rows"]["total"]))}
    for a, row in zip(key(d["z_rows"]["E"]), np.array(d["rows"]["E"], float), strict=True):
        edge[pos[int(a)], 1:7] += row[1:7]
    return total, edge


def mix(total, edge, a, b):
    rows = total.copy()
    rows[:, 1:7] = a * total[:, 1:7] + b * edge[:, 1:7]
    return rows


def refined(order, refine):
    """BeamDyn with a polynomial of another order and more quadrature points than the reference model (order 10, 2)."""
    tune, Deck = P.tune_deck, P.Deck

    def tuned(work, **k):
        tune(work, **k)
        f = Path(work) / "bd_primary.dat"
        t, a = re.subn(r"^\s*10(\s+order_elem)", rf" {order}\1", f.read_text(), flags=re.M)
        t, b = re.subn(r"^\s*2(\s+refine)", rf" {refine}\1", t, flags=re.M)
        if (a, b) != (1, 1):
            raise RuntimeError("the lines of the order and the refinement were not found")
        f.write_text(t)

    class Finer(Deck):  # one output row per quadrature point
        def __init__(self, *a):
            super().__init__(*a)
            st = self._stations
            self.eta = np.append(np.concatenate([np.linspace(u, v, refine + 1)[:-1] for u, v in zip(st[:-1], st[1:], strict=True)]), st[-1])
            line = lambda q: np.column_stack([np.interp(self.eta, self._frac, q[:, i]) for i in range(3)])  # noqa: E731
            self.qp, self.tangent = line(self.kp), P._unit(line(np.gradient(self.kp, self.arc_kp, axis=0)))

    P.tune_deck, P.Deck = tuned, Finer
    return lambda: (setattr(P, "tune_deck", tune), setattr(P, "Deck", Deck))


def measure(twist, total, edge, small, loads):
    """Linear twist and nonlinear change, mean load and edgewise increment; ``twist(rows)`` gives the profile."""
    lin_e = SHARE * (twist(mix(total, edge, 0, small)) - twist(mix(total, edge, 0, -small))) / (2 * small)
    lin_m = (twist(mix(total, edge, small, 0)) - twist(mix(total, edge, -small, 0))) / (2 * small)
    out = {"edge_linear": lin_e.tolist(), "mean_linear": lin_m.tolist(), "loads": {}}
    for q in loads:
        tangent = (twist(mix(total, edge, q, SHARE)) - twist(mix(total, edge, q, -SHARE))) / 2
        out["loads"][f"{q:g}"] = {"edge_change": (tangent - lin_e).tolist(), "mean_change": (twist(mix(total, edge, q, 0)) - q * lin_m).tolist()}
    return out


def name_of(order, refine):
    return f"o{order}_{refine}"


def main():
    B.SONATA, B.OMEGA = T.BLADE_0R.resolve(), 0.0
    h = B.harness()
    work = Path(os.environ["SCRATCH"]) / "beam_increment/arbiter"
    total, edge = load_rows(json.loads(Path(T._p("n20")["bd"]).read_text()))
    here = lambda z, v: np.array([np.interp(x * B.R_ROTOR - B.HUB, z, v) for x in STATIONS])  # noqa: E731
    out = {"stations": STATIONS, "beamdyn": {}, "direct": {}}
    for order, refine in ((6, 2), (10, 2), (14, 8), (18, 8), (24, 8)):
        undo = refined(order, refine)
        count = iter(range(1000))

        def twist(rows, name=name_of(order, refine), count=count):
            case = work / name / str(next(count))
            case.mkdir(parents=True, exist_ok=True)
            r = B.bd_run_full(h, case, "up4_run", rows)
            return here(r["z"], B.angles(r)["rdzr"])

        out["beamdyn"][f"{order}"] = measure(twist, total, edge, 1e-2, (0.3, 1.0))
        case = work / name_of(order, refine) / "tip"
        case.mkdir(parents=True, exist_ok=True)
        r = B.angles(B.bd_run_full(h, case, "up4_run", total))
        out["beamdyn"][f"{order}"]["tip"] = [float(r["flap"][-1]), float(r["edge"][-1])]  # full mean load, m
        undo()
        print("BeamDyn, order", order, json.dumps(out["beamdyn"][f"{order}"]["loads"]), flush=True)
    case = work / "o10_2/0/up4_run"
    kp = P.read_keypoints((case / "bd_primary.dat").read_text())
    deck = P.Deck(kp[:, :3], case / "IEA-15-240-RWT_BeamDyn_blade.dat", -kp[:, 3])  # BeamDyn changes the sign of the twist when it reads the file (BeamDyn_IO.f90)
    for n_sub in (4, 12):
        b = Beam(deck, n_sub)
        whole = measure(b.twist, total, edge, 1e-3, LOADS)
        z = b.r0[:, 2]
        out["direct"][f"{len(b.s)}"] = {k: here(z, v).tolist() for k, v in whole.items() if k != "loads"} | {"loads": {q: {k: here(z, v).tolist() for k, v in w.items()} for q, w in whole["loads"].items()}}
        print("direct,", len(b.s), "points", json.dumps(out["direct"][f"{len(b.s)}"]["loads"]), flush=True)
    out["direct"][f"{len(b.s)}"]["tip"] = b.shift(mix(total, edge, 1, 0))[-1].tolist()
    print("tip flap and edge, full mean load, m:", {k: np.round(v["tip"], 3).tolist() for k, v in out["beamdyn"].items()}, "direct", np.round(out["direct"][f"{len(b.s)}"]["tip"], 3).tolist())
    small = 1e-3
    for name, (a, c) in {"mean": (small, 0), "edge": (0, small)}.items():  # linear displacements under the whole mean load and its whole edgewise part
        whole[f"{name}_shift"] = ((b.shift(mix(total, edge, a, c)) - b.shift(mix(total, edge, -a, -c))) / (2 * small)).round(7).tolist()
    out["profile"] = {"r_R": ((z + B.HUB) / B.R_ROTOR).tolist(), "z": z.tolist()} | whole  # the finest grid, along the whole span
    (LOGS / "beam_arbiter.json").write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
