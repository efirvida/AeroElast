"""T123 read stage (no factorisation): the stored fields and modes of ``tools/l5tw_t123.py`` into ``tables.md`` and ``result.json`` with the rule of the pre-set.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t123_read.py            # everything that is stored
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t112 as T112
import l5tw_t119 as D
import l5tw_t120 as T120
import l5tw_t122 as T122
import l5tw_t122_read as R122
import l5tw_t123 as T

OUT = T.OUT
OPS, READS, LOADS, FR = ("K", "Keff"), ("R0", "R1", "R2"), ("L0", "L1"), ("0.6", "0.8", "0.95")
LABELS = ("ALL MESHES", "FOUR FINEST", "NOT CONVERGED", "NOT EVALUABLE")
ENG = 0.05
PAIR = ("N20_S20", "N30_S30")
Z_SPLIT = (94.0, 94.5, 95.0, 95.5, 96.0, 96.5, 97.0)
Z95R = 0.95 * T112.R_ROTOR - T112.HUB


# ---------------------------------------------------------------------------------------------------------------- pure
def heights(ref_r) -> dict:
    z = np.asarray(ref_r, float) - T112.HUB
    return {"grid": np.arange(85.0, 113.01, 0.5), "strips": np.flatnonzero((z >= 85.0) & (z <= 113.0))}


def profile(ref_r, strip_deg, grid_z, grid_deg, strips) -> dict:
    """Increments from the read's own value at eta 0.25: the grid, the strips of the set, 0.6 / 0.8 / 0.95 R."""
    ref_r, strip_deg = np.asarray(ref_r, float), np.asarray(strip_deg, float)
    t0 = T112.theta_at_z(ref_r, strip_deg, T112.z_of_eta(D.ETA_REF))
    v = [np.asarray(grid_deg, float) - t0, strip_deg[list(strips)] - t0, [T112.theta_at_z(ref_r, strip_deg, T112.z_of_frac(float(f))) - t0 for f in FR]]
    return {"names": [f"{z:.1f}" for z in grid_z] + [f"strip {k}" for k in strips] + [f"{f} R" for f in FR], "z": np.r_[grid_z, ref_r[list(strips)] - T112.HUB, [T112.z_of_frac(float(f)) for f in FR]], "values": np.concatenate(v)}


def cell(names, z, n_grid: int, v: dict) -> dict:
    """The pre-set rule on one read x load x operator; ``v[mesh]`` = values over the height set (grid first)."""
    out = {}
    q = [{m: float(v[m][i]) for m in T.MESHES} for i in range(len(names))]
    for tag in ("strict", "engineering"):
        h = [T.height_label(x, T.strict_band(x["N40_S30"]) if tag == "strict" else ENG) for x in q]
        lab = [x["label"] for x in h]
        out[tag] = {"verdict": max(lab, key=LABELS.index), "counts": {k: lab.count(k) for k in LABELS}, "converged_part_m": T.contiguous(z[:n_grid], [x in LABELS[:2] for x in lab[:n_grid]]), "fails_at": [n for n, x in zip(names, lab, strict=True) if x not in LABELS[:2]], "labels": lab}
    s4, s7 = np.array([x["spread_finest"] for x in h]), np.array([x["spread"] for x in h])
    out["heights"] = [{"name": n, "z": float(zz), **{k: x[k] for k in ("spread", "spread_finest", "d_chord", "d_span", "d_pair")}, "N40_S30": qq["N40_S30"]} for n, zz, x, qq in zip(names, z, h, q, strict=True)]
    out["worst"], out["best"] = out["heights"][int(np.argmax(s4))], out["heights"][int(np.argmin(s4))]
    out["max_spread_finest"], out["max_spread"], out["max_pair"] = float(s4.max()), float(s7.max()), float(np.abs([x["d_pair"] for x in h]).max())
    return out


def mu_rule(mu: dict) -> dict:
    def fam(ms):
        s = [100.0 * (mu[b] - mu[a]) / abs(mu[a]) for a, b in zip(ms, ms[1:], strict=False)]
        return s, abs(s[-1]) <= 2.0 and abs(s[-1]) <= abs(s[-2])

    c, okc = fam(D.CHORD_FAMILY)
    s, oks = fam(D.SPAN_FAMILIES[20])
    return {"chord_steps_pct": c, "span_steps_pct": s, "last_chord_pct": c[-1], "last_span_pct": s[-1], "word": "CONVERGES" if okc and oks else "DOES NOT CONVERGE"}


def pick(modes, lo: float, hi: float, regions) -> list[int]:
    return [i for i, m in enumerate(modes) if lo <= m["z_peak_m"] <= hi and m["region"] in regions]


def can_replace(a: dict, b: dict) -> bool:
    """Pre-set section 3: the simpler option ``a`` replaces ``b``: same label at every height, largest four-finest spread at most 1.25 times."""
    return a["labels"] == b["labels"] and a["max"] <= 1.25 * b["max"]


# ---------------------------------------------------------------------------------------------------------------- one mesh
class Mesh:
    """Geometry of this unit, T120's stored production rings and every read of the height set on one mesh."""

    def __init__(self, name: str, variant: str = "base"):
        self.name = name
        g = dict(np.load(OUT / f"fields/geo_{name}_{variant}.npz"))
        self.g, self.X, self.span, self.conn = g, g["X"], g["span"], g["conn"]
        self.skin_el, web = np.flatnonzero(~g["is_web"]), g["is_web"]
        self.skin, self.web = self.conn[self.skin_el], self.conn[web]
        self.rg = T120.Rings(T120.T119.REPO / f"logs/l5_twoway/t120/rings/rings_{name}.npz")
        self.j = T.match(self.X, self.rg.X)  # T120's coupling-node order -> this unit's shell nodes
        self.ref_r = self.rg.ref_r
        self.H = heights(self.ref_r)
        self.off = float((self.X @ self.span - g["z"]).mean())  # span coordinate minus blade height
        label = np.full(len(self.rg.X), -1)
        for i, r in enumerate(self.rg.rings):
            label[r] = i
        zs = self.ref_r - T112.HUB
        near = lambda z: self.rg.rings[label[int(np.argmin(np.where(label >= 0, np.abs(self.rg.s - z), np.inf)))]]  # noqa: E731
        self.rule_reproduces_strips = int(sum(np.array_equal(np.sort(near(z)), np.sort(r)) for z, r in zip(zs, self.rg.strip, strict=True) if len(r) >= 3))
        self.grid_rings = [near(z) for z in self.H["grid"]]
        self.use = np.flatnonzero((zs > 20.0) & (zs < 114.0))
        self.cut_strip = {int(k): T.cut_operator(self.X, self.skin, self.span, zs[k] + self.off) for k in self.use}
        self.cut_grid = [T.cut_operator(self.X, self.skin, self.span, z + self.off) for z in self.H["grid"]]
        w = self.rg.S.ring_tributary_lengths
        self.w0 = ([w(r, self.rg.edges, self.rg.X) for r in self.rg.strip], [w(r, self.rg.edges, self.rg.X) for r in self.grid_rings])
        self.w2 = ([T.projected_weights(r, self.rg.edges, self.rg.X, self.span) for r in self.rg.strip], [T.projected_weights(r, self.rg.edges, self.rg.X, self.span) for r in self.grid_rings])

    def strip_read(self, U, read: str) -> np.ndarray:
        """``U`` on the shell nodes; every production strip (NaN where the read has none)."""
        if read == "R1":
            out = np.full(len(self.ref_r), np.nan)
            for k, c in self.cut_strip.items():
                out[k] = T.cut_read(c, U)
            return out
        Uc = U[self.j]
        tab = self.rg.table(Uc)
        return np.array([self.rg.rotation(Uc, r, w, tab) for r, w in zip(self.rg.strip, (self.w0 if read == "R0" else self.w2)[0], strict=True)])

    def grid_read(self, U, read: str) -> np.ndarray:
        if read == "R1":
            return np.array([T.cut_read(c, U) for c in self.cut_grid])
        Uc = U[self.j]
        tab = self.rg.table(Uc)
        return np.array([self.rg.rotation(Uc, r, w, tab) for r, w in zip(self.grid_rings, (self.w0 if read == "R0" else self.w2)[1], strict=True)])

    def profile(self, U, read: str) -> dict:
        return profile(self.ref_r, self.strip_read(U, read), self.H["grid"], self.grid_read(U, read), self.H["strips"])

    def field(self, variant: str, load: str, op: str) -> np.ndarray:
        return np.load(OUT / f"fields/u6_{self.name}_{variant}_{load}_{op}.npz")["u6"]

    def split(self, U, z: float) -> dict | None:
        c = T.cut_operator(self.X, self.skin, self.span, z + self.off)
        fr = T.cut_regions(c, self.X, self.web, self.span, z + self.off)
        if fr is None:
            return None
        s = T.split_twist(c, fr, U)
        s["total"], s["chord_m"], s["te_width_m"] = T.cut_read(c, U), fr["chord"], fr["te_width"]
        for p in ("te_suction", "te_pressure"):
            e = self.skin_el[s[f"{p}_el"]]
            m = fr["region"] == p
            s[f"{p}_h_mm"], s[f"{p}_foam_mm"], s[f"{p}_wall_m"] = float(1e3 * self.g["h"][e]), float(1e3 * self.g["foam"][e]), float(c["w"][m].sum())
            s[f"{p}_h_median_mm"] = float(1e3 * np.median(self.g["h"][self.skin_el[c["el"][m]]]))
        return s


def gates_mesh(m: Mesh) -> dict:
    """README section 6, what can be checked from stored fields."""
    out = {"nearest_ring_rule_reproduces_strip_rings": m.rule_reproduces_strips, "n_strips": len(m.ref_r)}
    j119 = None
    for op in OPS:
        f = np.load(OUT.parent / f"t119/fields/{m.name}_base_{op}.npz")
        j119 = T.match(m.X, f["X"]) if j119 is None else j119
        U = np.full_like(m.X, np.nan)
        U[j119] = f["U"]
        ref = json.loads((OUT.parent / f"t119/shell_{m.name}_base_{op}.json").read_text())
        out[f"R0_stored_{op}"] = R122.same_reads(ref["ring_strip_deg"], m.strip_read(U, "R0"), 1e-9)
        out[f"R0_own_{op}"] = R122.same_reads(ref["ring_strip_deg"], m.strip_read(m.field("base", "L0", op)[:, :3], "R0"), 1e-8)
        U1 = m.field("base", "L1", op)[:, :3]
        ks = [int(k) for k in m.H["strips"][::4]]
        a = R122.cut_twist(m.X, U1, m.skin, m.span, [m.ref_r[k] - T112.HUB + m.off for k in ks])["deg"]
        out[f"R1_vs_t122_function_{op}"] = R122.same_reads(a, m.strip_read(U1, "R1")[ks], 1e-9)
        if m.name in PAIR:
            g, u = np.load(OUT.parent / f"t122/fields/geo_{m.name}_mb2.npz"), np.load(OUT.parent / f"t122/fields/u6_{m.name}_mb2_area_{op}.npz")["u6"]
            V = np.empty_like(U1)
            V[T.match(m.X, g["X"])] = u[:, :3]
            out[f"L1_vs_t122_{op}"] = R122.same_reads(m.strip_read(V, "R1"), m.strip_read(U1, "R1"), 1e-6)
    return out


# ---------------------------------------------------------------------------------------------------------------- tables
def fmt(x, n=3) -> str:
    return "-" if x is None or not np.isfinite(x) else f"{x:+.{n}f}"


def main() -> int:  # noqa: PLR0915
    T.check_preset()
    res: dict = {"gates": {}, "cells": {}, "missing": [], "info": {}}
    L = ["# L5 T123 tables (static, T119's common load; `tools/l5tw_t123_read.py`)", "", "Reads: R0 production ring, R1 flat cut, R2 ring nodes with projected wall lengths. Loads: L0 per node (production), L1 per unit area. Twist = increment from eta 0.25 [deg].", ""]
    M, V = {}, {}
    names = z = None
    for name in T.MESHES:
        if not all((OUT / f"solve_{name}_base_{ld}_{op}.json").exists() for ld in LOADS for op in OPS):
            res["missing"].append(name)
            continue
        m = M[name] = Mesh(name)
        res["gates"][name] = gates_mesh(m)
        for ld in LOADS:
            for op in OPS:
                U = m.field("base", ld, op)[:, :3]
                d = json.loads((OUT / f"solve_{name}_base_{ld}_{op}.json").read_text())
                res["gates"][name][f"solve_{ld}_{op}"] = {"backward_error": d["backward_error"]["eta"], "load_gate": d["load_gate"], "load_info": d["load_info"]}
                for r in READS:
                    p = m.profile(U, r)
                    names, z = p["names"], p["z"]
                    V[r, ld, op, name] = p["values"]
        print(name, "read", flush=True)
    n_grid = 57
    np.savez_compressed(OUT / "profiles.npz", names=np.array(names), z=z, **{"_".join(k): v for k, v in V.items()})
    if not res["missing"]:
        for r in READS:
            for ld in LOADS:
                for op in OPS:
                    res["cells"][f"{r}_{ld}_{op}"] = c = cell(names, z, n_grid, {m: V[r, ld, op, m] for m in T.MESHES})
                    c["t119_labels"] = {f: {k: D.verdict([V[r, ld, op, m][len(names) - 3 + i] for m in ms], D.family_h(ms, kind))["label"] for k, ms, kind in (("chord", D.CHORD_FAMILY, "chord"), ("span", D.SPAN_FAMILIES[20], "span"))} for i, f in enumerate(FR)}
        L += ["## (A) Profile verdict (72 heights, seven meshes)", "", "| read | load | operator | strict verdict | strict: heights all / four finest / not | engineering verdict | eng.: all / four finest / not | converged part of the 0.5 m grid, engineering [m] | worst height: four-finest spread | best | largest seven-mesh spread | largest N30 - N20 |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for k, c in res["cells"].items():
            r, ld, op = k.split("_")
            s, e = c["strict"], c["engineering"]
            cnt = lambda x: " / ".join(str(x["counts"][i]) for i in LABELS[:3])  # noqa: E731
            L.append(f"| {r} | {ld} | {op} | {s['verdict']} | {cnt(s)} | {e['verdict']} | {cnt(e)} | " + ", ".join(f"{a:g} - {b:g}" for a, b in e["converged_part_m"]) + f" | {c['worst']['name']}: {c['worst']['spread_finest']:.3f} | {c['best']['name']}: {c['best']['spread_finest']:.3f} | {c['max_spread']:.3f} | {c['max_pair']:.3f} |")
        L += ["", "### At 0.6 / 0.8 / 0.95 R", "", "| read | load | operator | radius | " + " | ".join(T.MESHES) + " | spread of 7 | spread of 4 finest | N40 - N30 | S30 - S25 | N30_S30 - N20_S20 | strict | eng. | T119 label chord; span |", "|" + "---|" * (len(T.MESHES) + 12)]
        for k, c in res["cells"].items():
            r, ld, op = k.split("_")
            for i, f in enumerate(FR):
                h = c["heights"][len(names) - 3 + i]
                L.append(f"| {r} | {ld} | {op} | {f} R | " + " | ".join(fmt(V[r, ld, op, m][len(names) - 3 + i]) for m in T.MESHES) + f" | {h['spread']:.3f} | {h['spread_finest']:.3f} | {fmt(h['d_chord'])} | {fmt(h['d_span'])} | {fmt(h['d_pair'])} | {c['strict']['labels'][len(names) - 3 + i]} | {c['engineering']['labels'][len(names) - 3 + i]} | {c['t119_labels'][f]['chord']}; {c['t119_labels'][f]['span']} |")
        for op in OPS:
            L += ["", f"### {op}: per height, spread of the seven meshes / of the four finest / N40 - N30 / S30 - S25 [deg]", "", "| height | z [m] | " + " | ".join(f"{r} {ld}" for r in READS for ld in LOADS) + " |", "|" + "---|" * 8]
            for i, n in enumerate(names):
                L.append(f"| {n} | {z[i]:.2f} | " + " | ".join("{spread:.3f} / {spread_finest:.3f} / {d_chord:+.3f} / {d_span:+.3f}".format(**res["cells"][f"{r}_{ld}_{op}"]["heights"][i]) for r in READS for ld in LOADS) + " |")
        rep = {}
        cc = lambda r, ld, op: {"labels": res["cells"][f"{r}_{ld}_{op}"]["engineering"]["labels"], "max": res["cells"][f"{r}_{ld}_{op}"]["max_spread_finest"]}  # noqa: E731
        for op in OPS:
            rep[f"R1+L0 instead of R1+L1, {op}"] = can_replace(cc("R1", "L0", op), cc("R1", "L1", op))
            for ld in LOADS:
                rep[f"R2 instead of R1 with {ld}, {op}"] = can_replace(cc("R2", ld, op), cc("R1", ld, op))
        res["replacement"] = rep
        L += ["", f"Replacement rule (engineering band): {rep}"]
    # ---- (B)
    L += ["", "## (B) 1 mm web floor", "", "| mesh | read | load | operator | largest abs(F1 - base) [deg] | at | word | F1 - base at 0.6 / 0.8 / 0.95 R |", "|---|---|---|---|---|---|---|---|"]
    res["floor"], F = {}, {}
    for name in PAIR:
        if name not in M or not (OUT / f"solve_{name}_F1_L1_Keff.json").exists():
            res["missing"].append(f"{name} F1")
            continue
        for ld in LOADS:
            for op in OPS:
                U = M[name].field("F1", ld, op)[:, :3]
                for r in READS:
                    F[r, ld, op, name] = v = M[name].profile(U, r)["values"]
                    d = v - V[r, ld, op, name]
                    i = int(np.argmax(np.abs(d)))
                    res["floor"][f"{name}_{r}_{ld}_{op}"] = {"max_abs": float(abs(d[i])), "at": names[i], "word": "NEUTRAL" if abs(d[i]) <= 0.01 else "NOT NEUTRAL", "at_radii": d[-3:].tolist(), "n_above": int((np.abs(d) > 0.01).sum()), "above": [names[q] for q in np.flatnonzero(np.abs(d) > 0.01)]}
                    x = res["floor"][f"{name}_{r}_{ld}_{op}"]
                    L.append(f"| {name} | {r} | {ld} | {op} | {x['max_abs']:.4f} | {x['at']} | {x['word']} ({x['n_above']} heights above) | " + " / ".join(fmt(t, 4) for t in d[-3:]) + " |")
    if len({k[3] for k in F}) == 2:
        L += ["", "| read | load | operator | N30 - N20 unfloored, largest abs | floored, largest abs | largest change of N30 - N20 | at | changes the mesh picture (> 0.02) |", "|---|---|---|---|---|---|---|---|"]
        for r in READS:
            for ld in LOADS:
                for op in OPS:
                    a, b = V[r, ld, op, PAIR[1]] - V[r, ld, op, PAIR[0]], F[r, ld, op, PAIR[1]] - F[r, ld, op, PAIR[0]]
                    i = int(np.argmax(np.abs(b - a)))
                    res["floor"][f"pair_{r}_{ld}_{op}"] = {"base": float(np.abs(a).max()), "F1": float(np.abs(b).max()), "change": float(abs(b - a)[i]), "at": names[i], "changes": bool(abs(b - a)[i] > 0.02)}
                    L.append(f"| {r} | {ld} | {op} | {np.abs(a).max():.3f} | {np.abs(b).max():.3f} | {abs(b - a)[i]:.4f} | {names[i]} | {'YES' if abs(b - a)[i] > 0.02 else 'no'} |")
    # ---- (C)(i) split
    L += ["", "## (C)(i) Exact split of the R1 twist (own rotation, not the increment) [deg]: seven-mesh spread / four-finest spread of each part", "", "| load | operator | z [m] | total | " + " | ".join(T.PARTS) + " | largest part |", "|" + "---|" * 10]
    res["split"] = {}
    for ld in LOADS:
        for op in OPS:
            U = {n: m.field("base", ld, op)[:, :3] for n, m in M.items()}
            for zz in (*Z_SPLIT, Z95R):
                s = {n: m.split(U[n], zz) for n, m in M.items()}
                res["split"][f"{ld}_{op}_{zz:.2f}"] = s
                if len(s) < 7:
                    continue
                sp = {p: (np.ptp([s[n][p] for n in T.MESHES]), np.ptp([s[n][p] for n in T.FINEST])) for p in ("total", *T.PARTS)}
                err = max(abs(sum(s[n][p] for p in T.PARTS) - s[n]["total"]) for n in s)
                res["gates"]["split_sum_max_deg"] = max(err, res["gates"].get("split_sum_max_deg", 0.0))
                L.append(f"| {ld} | {op} | {zz:.2f} | " + " | ".join(f"{sp[p][0]:.3f} / {sp[p][1]:.3f}" for p in ("total", *T.PARTS)) + f" | {max(T.PARTS, key=lambda p: sp[p][0])} |")
    L += ["", "### The trailing panels per mesh: largest deflection relative to the box [mm], laminate there [mm]", "", "| load | operator | z [m] | side | " + " | ".join(T.MESHES) + " | N40: thickness (foam) at that point, median thickness, wall width [m] |", "|" + "---|" * 12]
    for ld in LOADS:
        for op in OPS:
            for zz in (94.0, 95.0, 95.5, 96.5, Z95R):
                s = res["split"].get(f"{ld}_{op}_{zz:.2f}", {})
                for p in ("te_suction", "te_pressure"):
                    e = s.get("N40_S30")
                    L.append(f"| {ld} | {op} | {zz:.2f} | {p[3:]} | " + " | ".join(f"{1e3 * s[n][f'{p}_max_m']:.0f}" if n in s and s[n] else "-" for n in T.MESHES) + (f" | {e[f'{p}_h_mm']:.1f} ({e[f'{p}_foam_mm']:.1f}), {e[f'{p}_h_median_mm']:.1f}, {e[f'{p}_wall_m']:.2f} |" if e else " | - |"))
    # ---- modes
    L += ["", "## (C)(i) Lowest pairs of K_eff x = mu K x", "", "| mesh | variant | negative | trailing panel z 94 - 97: mu (z) | first two beyond z 112.3: mu (z) | its share of R1 at z 95.0 / 95.5 / 0.95 R, L1 (first; then the two tip modes together at 0.95 R) |", "|---|---|---|---|---|---|"]
    res["modes"] = {}
    for name in M:
        for v in T.FLOOR:
            p = OUT / f"eig_{name}_{v}.json"
            if not p.exists():
                continue
            e = json.loads(p.read_text())["sets"]["prestress"]
            x = np.load(OUT / f"fields/modes_{name}_{v}.npz")
            m, jx = M[name], T.match(x["X"], M[name].X)
            pan, tip = pick(e, 94.0, 97.0, ("te",)), pick(e, 112.3, 118.0, ("te", "noweb"))[:2]
            mu = [1.0 + q["nu"] for q in e]

            def share(i, zz, ld="L1", m=m, x=x, e=e, mu=mu, jx=jx):
                return e[i]["x_dot_f"][ld] / mu[i] * T.cut_read(T.cut_operator(m.X, m.skin, m.span, zz + m.off), x["prestress"][i][jx].astype(float))

            r = {"n_negative": int(sum(u < 0 for u in mu)), "mu": mu, "panel": [[mu[i], e[i]["z_peak_m"]] for i in pan], "tip": [[mu[i], e[i]["z_peak_m"]] for i in tip], "panel_share": {f"{zz:.2f}": {ld: float(sum(share(i, zz, ld) for i in pan[:1])) for ld in LOADS} for zz in (94.0, 95.0, 95.5, 96.5, Z95R)}, "tip_share_095": {ld: float(sum(share(i, Z95R, ld) for i in tip)) for ld in LOADS}}
            res["modes"][f"{name}_{v}"] = r
            L.append(f"| {name} | {v} | {r['n_negative']} | " + ", ".join(f"{a:.4f} ({b:.1f})" for a, b in r["panel"]) + " | " + ", ".join(f"{a:.4f} ({b:.1f})" for a, b in r["tip"]) + " | " + " / ".join(fmt(r["panel_share"][f"{zz:.2f}"]["L1"]) for zz in (95.0, 95.5, Z95R)) + f"; {fmt(r['tip_share_095']['L1'])} |")
    if all(f"{n}_base" in res["modes"] and res["modes"][f"{n}_base"]["panel"] for n in T.MESHES):
        res["mu_rule"] = {"panel z 94 - 97": mu_rule({n: res["modes"][f"{n}_base"]["panel"][0][0] for n in T.MESHES})}
        if all(len(res["modes"][f"{n}_base"]["tip"]) == 2 for n in T.MESHES):
            res["mu_rule"] |= {f"tip mode {i + 1}": mu_rule({n: res["modes"][f"{n}_base"]["tip"][i][0] for n in T.MESHES}) for i in (0, 1)}
        for k, r in res["mu_rule"].items():
            L += ["", f"mu, {k}: {r['word']}; chordwise steps {[round(q, 2) for q in r['chord_steps_pct']]} %, spanwise steps {[round(q, 2) for q in r['span_steps_pct']]} %"]
        L += ["", "### R1 spread with the lowest panel mode taken out, K_eff [deg]", "", "| load | z [m] | seven meshes: with / without | four finest: with / without |", "|---|---|---|---|"]
        for ld in LOADS:
            for zz in (94.0, 95.0, 95.5, 96.5):
                a = {n: res["split"][f"{ld}_Keff_{zz:.2f}"][n]["total"] for n in T.MESHES}
                b = {n: a[n] - res["modes"][f"{n}_base"]["panel_share"][f"{zz:.2f}"][ld] for n in T.MESHES}
                L.append(f"| {ld} | {zz} | {np.ptp(list(a.values())):.3f} / {np.ptp(list(b.values())):.3f} | {np.ptp([a[n] for n in T.FINEST]):.3f} / {np.ptp([b[n] for n in T.FINEST]):.3f} |")
    L += ["", "### Linear buckling under the aero load: lambda = factor on the aero load", "", "| mesh | variant | state | load | lowest three lambda (z, region) |", "|---|---|---|---|---|"]
    res["buckling"] = {}
    for name in PAIR:
        for v in T.FLOOR:
            p = OUT / f"eig_{name}_{v}_aero.json"
            for tag, ms in (json.loads(p.read_text())["sets"] if p.exists() else {}).items():
                b = [(-1.0 / q["nu"], q["z_peak_m"], q["region"]) for q in ms if q["nu"] < 0]
                res["buckling"][f"{name}_{v}_{tag}"] = b
                _, state, ld = tag.split("_")
                L.append(f"| {name} | {v} | {state} | {ld} | " + ", ".join(f"{a:.3f} ({q:.1f} m, {r})" for a, q, r in b[:3]) + " |")
    # ---- load patterns
    L += ["", "## (C)(iii) Load pattern on the trailing panel, strips at z 90 - 111 m", "", "| mesh | load | share of the strip force on the trailing panel, min / median / max | mean force per area on it [Pa], median | R1 at 0.6 / 0.8 / 0.95 R, K | K_eff | panel deflection at z 95.5, K / K_eff, larger side [mm] | at 0.95 R [mm] |", "|---|---|---|---|---|---|---|---|"]
    res["pattern"] = {}
    for name in PAIR:
        if name not in M:
            continue
        m = M[name]
        area = T122.node_areas(m.X, m.conn, ~m.g["is_web"])
        off = np.r_[0, np.cumsum(m.g["ring_len"])]
        zz = m.ref_r - T112.HUB
        for ld in ("L0", "L1", "L2"):
            if f"f_{ld}" not in m.g or not (OUT / f"solve_{name}_base_{ld}_Keff.json").exists():
                continue
            f, sh, pr = m.g[f"f_{ld}"], [], []
            for k in np.flatnonzero((zz > 90) & (zz < 111)):
                nd = np.flatnonzero(m.g["sup"] & (np.abs(m.g["z"] - zz[k]) <= 1.19))
                te = nd[m.g["region"][nd] == "te"]
                tot = f[nd].sum(0)
                sh.append(float(f[te].sum(0) @ tot / (tot @ tot)))
                pr.append(float(np.linalg.norm(f[te].sum(0)) / area[te].sum()))
            row = {"te_share": sh, "te_pressure_Pa": pr}
            for op in OPS:
                U = m.field("base", ld, op)[:, :3]
                row[f"R1_{op}"] = m.profile(U, "R1")["values"][-3:].tolist()
                for q in (95.5, Z95R):
                    s = m.split(U, q)
                    row[f"defl_{op}_{q:.2f}_mm"] = 1e3 * max(s["te_suction_max_m"], s["te_pressure_max_m"])
            res["pattern"][f"{name}_{ld}"] = row
            L.append(f"| {name} | {ld} | {min(sh):.2f} / {np.median(sh):.2f} / {max(sh):.2f} | {np.median(pr):.0f} | " + " / ".join(fmt(q) for q in row["R1_K"]) + " | " + " / ".join(fmt(q) for q in row["R1_Keff"]) + f" | {row['defl_K_95.50_mm']:.0f} / {row['defl_Keff_95.50_mm']:.0f} | {row[f'defl_K_{Z95R:.2f}_mm']:.0f} / {row[f'defl_Keff_{Z95R:.2f}_mm']:.0f} |")
        _ = off
    # ---- nonlinear
    L += ["", "## (C)(ii) StaticNonlinearSolver, N20_S20 F1", "", "| case | status | lambda reached | states | R1 increment at z 95.5 / 0.95 R at the last state: nonlinear / (lambda x linear K) | panel deflection there, nonlinear / linear [mm]: z 95.5; 0.95 R | failing iterate |", "|---|---|---|---|---|---|---|"]
    res["nonlinear"] = {}
    for p in sorted(OUT.glob("nl_*.json")):
        d = json.loads(p.read_text())
        name, _v, ld = d["tag"].split("_F1_")[0], "F1", d["tag"].split("_F1_")[1].split("_")[0]
        cf = d["tag"].endswith("_cf")
        r = {k: d.get(k) for k in ("status", "lambda_reached", "states", "failing_iterate", "job")}
        if d["states"] and name in M:
            m, x = M[name], np.load(OUT / f"fields/nl_{d['tag']}.npz")
            jx = T.match(x["X"], m.X)
            lin = m.field("F1", ld, "Keff")[:, :3] if cf and d["lambda_reached"] >= 1.0 else x["lin_K"][jx][:, :3]  # addendum 1: the case's own load vector with K; at full load with rotation K_eff
            i1, i2 = names.index("95.5"), names.index("0.95 R")
            r["history"] = []
            for lam in d["states"]:
                U = x[f"lam_{lam:.6f}"][jx][:, :3]
                a, b = m.profile(U, "R1")["values"], m.profile(lam * lin, "R1")["values"]
                h = {"lambda": lam, "R1_95.5": [a[i1], b[i1]], "R1_0.95R": [a[i2], b[i2]], "max_rot": float(np.abs(x[f"lam_{lam:.6f}"][:, 3:]).max())}
                for q in (95.5, Z95R):
                    s, t = m.split(U, q), m.split(lam * lin, q)
                    h[f"defl_{q:.2f}_mm"] = {side: [1e3 * s[f"{side}_max_m"], 1e3 * t[f"{side}_max_m"]] for side in ("te_suction", "te_pressure")}
                r["history"].append(h)
            h = r["history"][-1]
            pq = lambda q: "; ".join(f"{side[3:]} {a:.1f} / {b:.1f}" for side, (a, b) in h[f"defl_{q:.2f}_mm"].items())  # noqa: E731, B023
            L.append(f"| {d['tag']} | {d['status'][:90]} | {d['lambda_reached']:.4f} | {len(d['states'])} | {h['R1_95.5'][0]:+.4f} / {h['R1_95.5'][1]:+.4f}; {h['R1_0.95R'][0]:+.4f} / {h['R1_0.95R'][1]:+.4f} | {pq(95.5)}; {pq(Z95R)} | {d.get('failing_iterate')} |")
        else:
            L.append(f"| {d['tag']} | {d['status'][:90]} | {d['lambda_reached']} | 0 | - | - | {d.get('failing_iterate')} |")
        res["nonlinear"][d["tag"]] = r
    L += ["", "## Gates", "", "```", json.dumps(res["gates"], indent=0, default=float).replace("\n", " "), "```", "", f"Missing: {res['missing']}"]
    (OUT / "tables.md").write_text("\n".join(L) + "\n")
    (OUT / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(f"written tables.md ({len(L)} lines); missing {res['missing']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
