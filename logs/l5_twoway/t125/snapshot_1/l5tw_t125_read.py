"""T125 read stage (no factorisation): the stored fields and modes of ``tools/l5tw_t125.py`` and, with the SAME functions, the as-built ones of T123, into ``tables.md`` and ``result.json`` (rule: ``logs/l5_twoway/t125/README.md``).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t125_read.py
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
import l5tw_t122_read as R122
import l5tw_t123 as T
import l5tw_t123_read as R123
import l5tw_t125 as T125

OUT, LOGS = T125.OUT, T125.OUT.parent
READS, LOADS, OPS, FR = ("R0", "R1", "RB", "RS"), ("L0", "L1"), ("K", "Keff"), R123.FR
NAME = {"R0": "production ring", "R1": "flat cut", "RB": "box on the flat cut", "RS": "`box_skin`"}
ENG, N_GRID, LABELS = R123.ENG, 57, R123.LABELS
Z95R = R123.Z95R
CELLS = [(r, ld, op) for r in READS for ld in LOADS for op in OPS]


# ---------------------------------------------------------------------------------------------------------------- pure
def unbroken(z, value, band) -> dict:
    """From the lowest height outward: the last height before the first ``value`` above ``band`` (a missing read is a failure); ``to`` is None when the lowest height fails."""
    z, v = np.asarray(z, float), np.asarray(value, float)
    o = np.argsort(z, kind="stable")
    ok = (v <= np.broadcast_to(band, v.shape) + 1e-12)[o]  # NaN compares False
    bad = np.flatnonzero(~ok)
    k = int(bad[0]) if len(bad) else len(z)
    return {"to": float(z[o][k - 1]) if k else None, "first_fail": float(z[o][k]) if k < len(z) else None, "n_pass": int(ok.sum()), "n": int(len(z))}


def cell(names, z, n_grid: int, v: dict) -> dict:
    """T123's rule (``T.height_label``) on one read x load x operator, plus the unbroken range of the seven and of the four finest meshes on the 0.5 m grid and on grid + strips."""
    q = [{m: float(v[m][i]) for m in T.MESHES} for i in range(len(names))]
    n_h = len(names) - len(FR)  # the radii are not heights of the profile
    out: dict = {"range": {}}
    h = [T.height_label(x, ENG) for x in q]
    s7, s4 = np.array([x["spread"] for x in h]), np.array([x["spread_finest"] for x in h])
    for tag in ("strict", "engineering"):
        band = np.array([T.strict_band(x["N40_S30"]) if tag == "strict" else ENG for x in q])
        lab = [T.height_label(x, b)["label"] for x, b in zip(q, band, strict=True)]
        out[tag] = {"verdict": max(lab, key=LABELS.index), "counts": {k: lab.count(k) for k in LABELS}, "labels": lab}
        out["range"][tag] = {k: unbroken(z[:n], s[:n], band[:n]) for k, s, n in (("seven", s7, n_grid), ("four", s4, n_grid), ("seven_with_strips", s7, n_h), ("four_with_strips", s4, n_h))}
    out["heights"] = [{"name": n, "z": float(zz), "N40_S30": x["N40_S30"], **{k: y[k] for k in ("spread", "spread_finest", "d_chord", "d_span", "d_pair")}} for n, zz, x, y in zip(names, z, q, h, strict=True)]
    for k, s in (("worst_four", s4), ("worst_seven", s7)):
        i = int(np.nanargmax(s))
        out[k] = {"name": names[i], "value": float(s[i]), "not_evaluable": [n for n, x in zip(names, s, strict=True) if not np.isfinite(x)]}
    return out


def panel_mode(modes, lo: float = 94.0, hi: float = 96.0) -> dict:
    """Pre-set section 5: GONE when no computed pair peaks in the trailing panel at ``lo`` - ``hi`` m."""
    top = float(1.0 + max(m["nu"] for m in modes))
    i = R123.pick(modes, lo, hi, ("te",))
    if not i:
        return {"word": "GONE", "mu": None, "z": None, "highest_mu_computed": top}
    m = min((modes[k] for k in i), key=lambda x: x["nu"])
    return {"word": "PRESENT", "mu": 1.0 + m["nu"], "z": m["z_peak_m"], "highest_mu_computed": top}


def part_spread(s: dict) -> dict:
    """Spread over the seven / four finest meshes of every part of the exact split of the flat-cut twist."""
    out = {}
    for tag, ms in (("seven", T.MESHES), ("four", T.FINEST)):
        p = {k: float(np.ptp([s[m][k] for m in ms])) for k in ("total", *T.PARTS)}
        out[tag] = {**p, "largest": max(T.PARTS, key=lambda k: p[k])}
    return out


# ---------------------------------------------------------------------------------------------------------------- one mesh
class Mesh(R123.Mesh):
    """T123's reads on the products of a given folder with the ring file of the SAME mesh, plus the two box reads."""

    def __init__(self, name: str, folder: Path, rings: Path):  # the parent's constructor is tied to T123's folder and T120's pre-fix rings
        self.name, self.folder = name, folder
        g = dict(np.load(folder / f"fields/geo_{name}_base.npz"))
        self.g, self.X, self.span, self.conn = g, g["X"], g["span"], g["conn"]
        self.skin_el = np.flatnonzero(~g["is_web"])
        self.skin, self.web = self.conn[self.skin_el], self.conn[g["is_web"]]
        self.rg = rg = T120.Rings(rings)
        self.j = T.match(self.X, rg.X)
        self.ref_r = rg.ref_r
        self.H = R123.heights(self.ref_r)
        self.off = float((self.X @ self.span - g["z"]).mean())
        label = np.full(len(rg.X), -1)
        for i, r in enumerate(rg.rings):
            label[r] = i
        zs = self.ref_r - T112.HUB
        near = [int(label[int(np.argmin(np.where(label >= 0, np.abs(rg.s - z), np.inf)))]) for z in self.H["grid"]]
        self.grid_rings, self.grid_boxes = [rg.rings[i] for i in near], [rg.boxes[i] for i in near]
        w = rg.S.ring_tributary_lengths
        self.w0 = (rg.w_strip, [rg.w_ring[i] for i in near])
        self.w2 = ([T.projected_weights(r, rg.edges, rg.X, self.span) for r in rg.strip], [T.projected_weights(r, rg.edges, rg.X, self.span) for r in self.grid_rings])
        self.wb = (rg.w_strip_box, [w(r, rg.edges, rg.X) for r in self.grid_boxes])
        self.no_box = [f"{z:.1f}" for z, b in zip(self.H["grid"], self.grid_boxes, strict=True) if len(b) < 3] + [f"strip {k}" for k in self.H["strips"] if len(rg.strip_box[k]) < 3]
        cut = lambda z: T.cut_operator(self.X, self.skin, self.span, z + self.off)  # noqa: E731
        self.cut_strip = {int(k): cut(zs[k]) for k in np.flatnonzero((zs > 20.0) & (zs < 114.0))}
        self.cut_grid = [cut(z) for z in self.H["grid"]]
        reg = lambda c, z: T.cut_regions(c, self.X, self.web, self.span, z + self.off)  # noqa: E731
        self.reg_strip = {k: reg(c, zs[k]) for k, c in self.cut_strip.items()}
        self.reg_grid = [reg(c, z) for c, z in zip(self.cut_grid, self.H["grid"], strict=True)]

    def field(self, load: str, op: str) -> np.ndarray:
        return np.load(self.folder / f"fields/u6_{self.name}_base_{load}_{op}.npz")["u6"][:, :3]

    @staticmethod
    def _box(c, fr, U) -> float:
        return float("nan") if fr is None else T.split_twist(c, fr, U)["box"]

    def _skin_box(self, U, boxes, wb, rings, w0) -> np.ndarray:
        """Production ``box_skin``: the ring where the section has no box."""
        Uc = U[self.j]
        tab = self.rg.table(Uc)
        b = np.array([self.rg.rotation(Uc, r, w, tab) for r, w in zip(boxes, wb, strict=True)])
        return np.where(np.isfinite(b), b, [self.rg.rotation(Uc, r, w, tab) for r, w in zip(rings, w0, strict=True)])

    def strip_read(self, U, read: str) -> np.ndarray:
        if read == "RB":
            out = np.full(len(self.ref_r), np.nan)
            for k, c in self.cut_strip.items():
                out[k] = self._box(c, self.reg_strip[k], U)
            return out
        return self._skin_box(U, self.rg.strip_box, self.wb[0], self.rg.strip, self.w0[0]) if read == "RS" else super().strip_read(U, read)

    def grid_read(self, U, read: str) -> np.ndarray:
        if read == "RB":
            return np.array([self._box(c, fr, U) for c, fr in zip(self.cut_grid, self.reg_grid, strict=True)])
        return self._skin_box(U, self.grid_boxes, self.wb[1], self.grid_rings, self.w0[1]) if read == "RS" else super().grid_read(U, read)

    def wall(self, z: float, side: str) -> dict:
        """Laminate of one trailing panel on the cut at ``z``: wall width, median thickness, thickest foam."""
        c = T.cut_operator(self.X, self.skin, self.span, z + self.off)
        e = self.skin_el[c["el"][T.cut_regions(c, self.X, self.web, self.span, z + self.off)["region"] == side]]
        return {"width_m": float(c["w"][T.cut_regions(c, self.X, self.web, self.span, z + self.off)["region"] == side].sum()), "h_median_mm": float(1e3 * np.median(self.g["h"][e])), "foam_max_mm": float(1e3 * self.g["foam"][e].max())}


def profiles(ms: dict) -> tuple[list, np.ndarray, dict]:
    V, names, z = {}, None, None
    for n, m in ms.items():
        for ld in LOADS:
            for op in OPS:
                U = m.field(ld, op)
                for r in READS:
                    p = m.profile(U, r)
                    names, z = p["names"], p["z"]
                    V[r, ld, op, n] = p["values"]
    return names, z, V


def load_doc(folder: Path, mesh: str, ld: str, op: str) -> dict:
    return json.loads((folder / f"solve_{mesh}_base_{ld}_{op}.json").read_text())


# ---------------------------------------------------------------------------------------------------------------- gates
def strips_gate(a, b, tol) -> dict:
    return R122.same_reads(a, b, tol)


def gates(M: dict, O: dict, names, V, W) -> dict:  # noqa: E741
    """README section 6; ``M`` / ``V`` this unit, ``O`` / ``W`` T123's as-built products read with this unit's functions."""
    g: dict = {"backward_error_max": 0.0, "conserve": {}, "own_reads_vs_production": {}, "t124_after": {}, "control": {}, "stored_t123_reads": {}}
    fin = np.load(OUT / "fields/geo_N30_S30_base.npz")
    ref = fin["f_L0"]
    for n, m in M.items():
        for ld in LOADS:
            f = m.g[f"f_{ld}"]
            a, b = np.linalg.norm(ref, axis=1) > 0, np.linalg.norm(f, axis=1) > 0
            g["conserve"][f"{n}_{ld}"] = {k: x for k, x in D.conserve_gate(fin["X"][a], ref[a], m.X[b], f[b]).items() if k in ("force_rel", "moment_rel", "pass")}
            for op in OPS:
                d = load_doc(OUT, n, ld, op)
                g["backward_error_max"] = max(g["backward_error_max"], d["backward_error"]["eta"])
                U = m.field(ld, op)
                g["own_reads_vs_production"][f"{n}_{ld}_{op}"] = {"ring": strips_gate(d["ring_strip_deg"], m.strip_read(U, "R0"), 1e-9), "box_skin": strips_gate(d["box_strip_deg"], m.strip_read(U, "RS"), 1e-9)}
    g["backward_error_pass"] = bool(g["backward_error_max"] <= D.BE_TOL)
    st = np.load(LOGS / "t123/profiles.npz")
    for r in ("R0", "R1"):
        g["stored_t123_reads"][r] = max(float(np.nanmax(np.abs(W[r, ld, op, n] - st[f"{r}_{ld}_{op}_{n}"]))) for ld in LOADS for op in OPS for n in O)
    pb = json.loads((LOGS / "t123/posthoc_box.json").read_text())
    g["stored_t123_reads"]["RB (up to its reference value)"] = max(float(np.nanmax(np.abs((lambda x, y: (x - x[0]) - (y - y[0]))(W["RB", ld, op, "N40_S30"][:55], np.array(pb[f"{ld}_{op}"]["N40"]))))) for ld in LOADS for op in OPS)
    g["stored_t123_reads"]["pass"] = bool(max(g["stored_t123_reads"].values()) <= 1e-9)
    # T124's "after" products
    import l5tw_t124 as T124

    for n in T124.MESHES:
        rec = json.loads((LOGS / f"t124/solve_{n}_after.json").read_text())["reads"]
        _nm, tw, _x = T124.twist_values(n, "after")
        e = {"ring_strips_deg": 0.0, "tips_m": 0.0, "profiles_deg": 0.0}
        for ld in LOADS:
            for op in OPS:
                d, x = load_doc(OUT, n, ld, op), rec[f"{ld}_{op}"]
                e["ring_strips_deg"] = max(e["ring_strips_deg"], strips_gate(x["ring_strip_deg"], d["ring_strip_deg"], 1e-8)["max_abs_deg"])
                e["tips_m"] = max(e["tips_m"], *(abs(d[k] - x[k]) for k in ("tip_flap_m", "tip_edge_m")))
                e["profiles_deg"] = max(e["profiles_deg"], *(float(np.nanmax(np.abs(tw[f"{r}_{ld}_{op}"] - V[r, ld, op, n]))) for r in ("R0", "R1")))
        g["t124_after"][n] = {**e, "pass": bool(max(e.values()) <= 1e-8)}
    # the control: this unit's chain on the pre-fix mesher
    for n in T.MESHES:
        if not (OUT / f"control/solve_{n}_base_L1_Keff.json").exists():
            continue
        c = Mesh(n, OUT / "control", OUT / f"control/fields/rings_{n}.npz")
        e = {}
        for op in OPS:
            s, d = json.loads((LOGS / f"t119/shell_{n}_base_{op}.json").read_text()), load_doc(OUT / "control", n, "L0", op)
            e[f"{op}: ring strips vs T119"], e[f"{op}: box strips vs T119"] = strips_gate(s["ring_strip_deg"], d["ring_strip_deg"], 1e-9), strips_gate(s["box_strip_deg"], d["box_strip_deg"], 1e-9)
            e[f"{op}: own ring read vs T119"] = strips_gate(s["ring_strip_deg"], c.strip_read(c.field("L0", op), "R0"), 1e-9)
        _n, _z, vc = profiles({n: c})
        e["72 heights, all reads and loads, vs T123's fields [deg]"] = float(max(np.nanmax(np.abs(x - W[k])) for k, x in vc.items()))
        e["pass"] = bool(all(x["pass"] for x in e.values() if isinstance(x, dict)))
        g["control"][n] = {**e, "mesher": load_doc(OUT / "control", n, "L0", "K")["mesher_sha256"][:12], "aeroelast": load_doc(OUT / "control", n, "L0", "K")["aeroelast"]}
    g["pass"] = bool(g["backward_error_pass"] and all(x["pass"] for x in g["conserve"].values()) and all(y["pass"] for x in g["own_reads_vs_production"].values() for y in x.values()) and g["stored_t123_reads"]["pass"]
                     and all(x["pass"] for x in g["t124_after"].values()) and g["control"] and all(x["pass"] for x in g["control"].values()))
    return g


# ---------------------------------------------------------------------------------------------------------------- tables
def fmt(x, n=3) -> str:
    return "-" if x is None or not np.isfinite(x) else f"{x:+.{n}f}"


def rng(r: dict) -> str:
    return "none" if r["to"] is None else f"{r['to']:g}"


def mesh_rows() -> tuple[list, dict]:
    L, res = ["| mesh | nodes | elements | rings | quality gate | violations | AR max / p95 | participant mesh a vertex subset | same counts as T119 |", "|" + "---|" * 9], {}
    for n in T.MESHES:
        a, b = (json.loads(p.read_text()) for p in (OUT / f"mesh/{n}.json", LOGS / f"t119/mesh/{n}.json"))
        if not a["build_ok"]:
            L.append(f"| {n} | REJECTED: {a['error'][:200]} |" + " - |" * 7)
            res[n] = {"ok": False, "error": a["error"]}
            continue
        ar = a["aspect_ratio"]["all"]
        same = all(a[k] == b[k] for k in ("n_nodes", "n_elements", "element_sets")) and a["rings"]["n_rings"] == b["rings"]["n_rings"]
        res[n] = {"ok": bool(a["quality_gate_final"]["passed"]), "n_nodes": a["n_nodes"], "n_elements": a["n_elements"], "subset": a["participant"].get("subset"), "same_counts": same, "key": a["cache"]["key"], "fresh": not a["cache"]["existed_before"]}
        L.append(f"| {n} | {a['n_nodes']} | {a['n_elements']} | {a['rings']['n_rings']} | {'pass' if res[n]['ok'] else 'REJECTED'} | {sum(a['quality_gate_final']['violations'].values())} | {ar['max']:.1f} / {ar['p95']:.2f} | {res[n]['subset']} | {same} |")
    return L, res


def mode_rows() -> tuple[list, dict]:
    L, res = ["| mesh | state | negative | lowest six: mu (z, region) | trailing-panel mode z 94 - 96 m | highest mu computed |", "|" + "---|" * 6], {}
    for n in T125.MODES_ON:
        for st, p in (("as built", LOGS / f"t123/eig_{n}_base.json"), ("corrected", OUT / f"eig_{n}_base.json")):
            e = json.loads(p.read_text())["sets"]["prestress"]
            w = panel_mode(e)
            neg = sum(1.0 + m["nu"] < 0 for m in e)
            res[f"{n} {st}"] = {**w, "n_negative": neg, "modes": [[1.0 + m["nu"], m["z_peak_m"], m["region"], m["region_share"], m["z_std_m"]] for m in e]}
            L.append(f"| {n} | {st} | {neg} | " + ", ".join(f"{1 + m['nu']:.3f} ({m['z_peak_m']:.1f}, {m['region']})" for m in e[:6]) + f" | {w['word']}" + (f": {w['mu']:.3f} ({w['z']:.1f})" if w["mu"] is not None else "") + f" | {w['highest_mu_computed']:.3f} |")
    return L, res


def main() -> int:  # noqa: PLR0915
    T.OUT = OUT
    T.check_preset()
    miss = [f"{n} {ld} {op}" for n in T.MESHES for ld in LOADS for op in OPS if not (OUT / f"solve_{n}_base_{ld}_{op}.json").exists()]
    if miss:
        raise SystemExit(f"not solved, no verdict: {miss}")
    M = {n: Mesh(n, OUT, OUT / f"fields/rings_{n}.npz") for n in T.MESHES}
    O = {n: Mesh(n, LOGS / "t123", LOGS / f"t120/rings/rings_{n}.npz") for n in T.MESHES}  # noqa: E741
    names, z, V = profiles(M)
    _n, _z, W = profiles(O)
    np.savez_compressed(OUT / "profiles.npz", names=np.array(names), z=z, **{"_".join(k): v for k, v in V.items()}, **{"asbuilt_" + "_".join(k): v for k, v in W.items()})
    print("profiles read", flush=True)
    res: dict = {"gates": gates(M, O, names, V, W), "cells": {}, "as_built": {}, "family": {}, "split": {}}
    L = ["# L5 T125 tables (static, T119's common load, corrected mesher 319844a8; `tools/l5tw_t125_read.py`)", "", "Reads: " + ", ".join(f"{k} = {v}" for k, v in NAME.items()) + ". Loads: L0 per node (production), L1 per unit area. Twist = increment from eta 0.25 [deg]. *As built* = T123's stored fields (pre-fix mesher) read with the same functions.", ""]
    L += [f"ALL GATES PASS: {res['gates']['pass']}", ""]
    ml, res["meshes"] = mesh_rows()
    L += ["## Meshes as built", "", *ml, ""]
    for k in CELLS:
        res["cells"]["_".join(k)] = cell(names, z, N_GRID, {m: V[(*k, m)] for m in T.MESHES})
        res["as_built"]["_".join(k)] = cell(names, z, N_GRID, {m: W[(*k, m)] for m in T.MESHES})
    for band, t in (("engineering", "0.05 deg"), ("strict", "max(1 %, 0.01 deg)")):
        L += [f"## Unbroken range from z 85 m, band {t}: last passing height [m] (as built -> corrected), 0.5 m grid", "", "| read | load | operator | four finest | seven meshes | first failing height, four / seven | with the 12 strips: four / seven | heights passing of 72: seven / four only / not / no read | profile verdict |", "|" + "---|" * 9]
        for k in CELLS:
            c, o = res["cells"]["_".join(k)], res["as_built"]["_".join(k)]
            r, ro, n = c["range"][band], o["range"][band], c[band]["counts"]
            L.append(f"| {k[0]} | {k[1]} | {k[2]} | {rng(ro['four'])} -> **{rng(r['four'])}** | {rng(ro['seven'])} -> **{rng(r['seven'])}** | {r['four']['first_fail']} / {r['seven']['first_fail']} | {rng(r['four_with_strips'])} / {rng(r['seven_with_strips'])} | " + " / ".join(str(n[x]) for x in LABELS) + f" | {c[band]['verdict']} |")
        L.append("")
    L += ["## Worst height (72), spread [deg], as built -> corrected", "", "| read | load | operator | four finest | seven meshes | largest abs(N30_S30 - N20_S20) | heights without a read |", "|" + "---|" * 7]
    for k in CELLS:
        c, o = res["cells"]["_".join(k)], res["as_built"]["_".join(k)]
        pr = [float(np.nanmax(np.abs([h["d_pair"] for h in x["heights"]]))) for x in (o, c)]
        L.append("| " + " | ".join(k) + " | " + " | ".join(f"{o[w]['value']:.3f} ({o[w]['name']}) -> {c[w]['value']:.3f} ({c[w]['name']})" for w in ("worst_four", "worst_seven")) + f" | {pr[0]:.3f} -> {pr[1]:.3f} | {', '.join(c['worst_seven']['not_evaluable']) or '-'} |")
    L += ["", "## 0.6 / 0.8 / 0.95 R per mesh: corrected (as built) [deg]", "", "| read | load | operator | radius | " + " | ".join(T.MESHES) + " | N30_S30 - N20_S20 | spread of 4 finest | spread of 7 | strict | 0.05 deg | T119 label: chordwise; spanwise |", "|" + "---|" * (len(T.MESHES) + 10)]
    for k in CELLS:
        c, o = res["cells"]["_".join(k)], res["as_built"]["_".join(k)]
        for i, f in enumerate(FR):
            j = len(names) - 3 + i
            fam = res["family"]["_".join((*k, f))] = {st: {w: D.verdict([A[(*k, m)][j] for m in ms], D.family_h(ms, w)) for w, ms in (("chord", D.CHORD_FAMILY), ("span", D.SPAN_FAMILIES[20]))} for st, A in (("corrected", V), ("as built", W))}
            h, q = c["heights"][j], o["heights"][j]
            L.append("| " + " | ".join(k) + f" | {f} R | " + " | ".join(f"{fmt(V[(*k, m)][j])} ({fmt(W[(*k, m)][j])})" for m in T.MESHES) + f" | {fmt(h['d_pair'])} ({fmt(q['d_pair'])}) | {h['spread_finest']:.3f} ({q['spread_finest']:.3f}) | {h['spread']:.3f} ({q['spread']:.3f}) | {c['strict']['labels'][j]} | {c['engineering']['labels'][j]} | {fam['corrected']['chord']['label']}; {fam['corrected']['span']['label']} |")
    L += ["", "## T119's family verdicts, corrected (as built); last difference / estimated remaining error [deg]", "", "| read | load | operator | radius | chordwise S30 | spanwise N20 |", "|" + "---|" * 6]
    for k, fam in res["family"].items():
        t = lambda w, fam=fam: f"{fam['corrected'][w]['label']} ({fam['as built'][w]['label']}); {fmt(fam['corrected'][w]['diffs_deg'][-1], 4)} / {fmt(fam['corrected'][w]['extrapolated_error_deg'], 4)}"  # noqa: E731
        L.append("| " + " | ".join(k.split("_")) + f" R | {t('chord')} | {t('span')} |")
    # ---- what stands in the way
    L += ["", "## Exact split of the flat-cut twist: spread of each part, four finest (seven) [deg], and the wall with the largest one", "", "| load | operator | z [m] | total | " + " | ".join(T.PARTS) + " | largest: four / seven | N40 suction trailing panel: width [m], median thickness, thickest foam [mm] | its deflection, N40 [mm] |", "|" + "---|" * 12]
    err = 0.0
    for ld in LOADS:
        for op in OPS:
            U = {n: m.field(ld, op) for n, m in M.items()}
            for zz in (*np.arange(85.0, 112.01, 0.5), Z95R):
                s = {n: M[n].split(U[n], zz) for n in M}
                if any(x is None for x in s.values()):
                    continue
                err = max(err, *(abs(sum(x[p] for p in T.PARTS) - x["total"]) for x in s.values()))
                p = part_spread(s)
                e = s["N40_S30"]
                res["split"][f"{ld}_{op}_{zz:.2f}"] = {**p, "te_suction_max_mm": {n: 1e3 * x["te_suction_max_m"] for n, x in s.items()}, "N40": {k: e[k] for k in ("te_suction_wall_m", "te_suction_h_median_mm", "te_suction_foam_mm")}}
                if zz == Z95R or float(zz).is_integer() or zz in (93.5, 94.5, 95.5):
                    w = M["N40_S30"].wall(zz, "te_suction")
                    L.append(f"| {ld} | {op} | {zz:.2f} | " + " | ".join(f"{p['four'][q]:.3f} ({p['seven'][q]:.3f})" for q in ("total", *T.PARTS)) + f" | {p['four']['largest']} / {p['seven']['largest']} | {w['width_m']:.2f}, {w['h_median_mm']:.2f}, {w['foam_max_mm']:.1f} | {1e3 * e['te_suction_max_m']:.0f} |")
    res["gates"]["split_sum_max_deg"] = err
    # ---- modes, inertia, tips, rotations
    L += ["", "## Lowest pairs of K_eff x = mu K x", ""]
    if all((OUT / f"eig_{n}_base.json").exists() for n in T125.MODES_ON):
        ml, res["modes"] = mode_rows()
        L += ml
    else:
        L.append("not computed")
    L += ["", "## Inertia, tips, rotations (L0; tips and rotations as built -> corrected)", "", "| mesh | operator | negative eigenvalues (LDL^T) | tip flap [m] | tip edge [m] | largest rotation [rad] (z [m]) | nodes above 0.5 rad | box fallback strips |", "|" + "---|" * 8]
    res["solves"] = {}
    for n in T.MESHES:
        for op in OPS:
            d, o = load_doc(OUT, n, "L0", op), json.loads((LOGS / f"t119/shell_{n}_base_{op}.json").read_text())
            a, b = o["rotations"], d["rotations"]
            res["solves"][f"{n}_{op}"] = {"negative_pivots": d["negative_pivots"], "tip_flap_m": d["tip_flap_m"], "tip_edge_m": d["tip_edge_m"], "tip_flap_as_built_m": o["tip_flap_m"], "tip_edge_as_built_m": o["tip_edge_m"], "rotations": b, "box_fallback_strips": d["box_fallback_strips"], "centrifugal_resultant_N": d["centrifugal_resultant_N"]}
            L.append(f"| {n} | {op} | {d['negative_pivots']} | {o['tip_flap_m']:.4f} -> {d['tip_flap_m']:.4f} | {o['tip_edge_m']:.4f} -> {d['tip_edge_m']:.4f} | {a['max_rot_rad']:.2f} ({a['z_of_max_m']:.1f}) -> {b['max_rot_rad']:.2f} ({b['z_of_max_m']:.1f}) | {a['n_nodes_above']} -> {b['n_nodes_above']} | {d['box_fallback_strips']} |")
    res["tip_family"] = {f"{q}_{op}": {w: D.verdict([load_doc(OUT, m, "L0", op)[q] for m in ms], D.family_h(ms, w)) for w, ms in (("chord", D.CHORD_FAMILY), ("span", D.SPAN_FAMILIES[20]))} for q in ("tip_flap_m", "tip_edge_m") for op in OPS}
    L += ["", "Tips, last step in % of the finest value (band 1 %): " + "; ".join(f"{k}: chordwise {v['chord']['last_diff_pct_of_finest']:.3f}, spanwise {v['span']['last_diff_pct_of_finest']:.3f}" for k, v in res["tip_family"].items())]
    L += ["", "`box_skin` reads the ring where the section has no box: " + "; ".join(f"{n}: {', '.join(m.no_box) or 'none'}" for n, m in M.items())]
    res["no_box"] = {n: m.no_box for n, m in M.items()}
    for op in OPS:
        L += ["", f"## {op}: per height, corrected: spread of the four finest / of the seven / N30_S30 - N20_S20 [deg]", "", "| height | z [m] | " + " | ".join(f"{r} {ld}" for r in READS for ld in LOADS) + " |", "|" + "---|" * (2 + len(READS) * len(LOADS))]
        for i, n in enumerate(names):
            L.append(f"| {n} | {z[i]:.2f} | " + " | ".join("{spread_finest:.3f} / {spread:.3f} / {d_pair:+.3f}".format(**res["cells"][f"{r}_{ld}_{op}"]["heights"][i]) for r in READS for ld in LOADS) + " |")
    L += ["", "## Gates", "", "```", json.dumps(res["gates"], indent=1, default=float), "```"]
    (OUT / "tables.md").write_text("\n".join(L) + "\n")
    (OUT / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(f"written tables.md ({len(L)} lines); gates pass {res['gates']['pass']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
