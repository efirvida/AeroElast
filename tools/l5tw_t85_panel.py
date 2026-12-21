"""L5 T85 (odd/tasks/l5-two-way.md T78 follow-up; README logs/l5_twoway/t85/README.md): under-resolution (H-R), near-buckling physics (H-B) or load introduction (H-L) behind the outboard
trailing-edge-panel mesh dependence.

    stored   (login node, seconds to a minute, snapshot on the path): elements across the TE panel and across the stored buckling half-waves, lambda_1 per family and mesh, the flat-plate error law of
             T60 applied to the blade lobe, amplitudes against 1 / (1 - 1 / lambda)                       -> logs/l5_twoway/t85/stored.json
    patch    (one SLURM job per mesh): the blade (``--eta-lo 0``) or an OUTBOARD PATCH of it (``--eta-lo`` > 0: the mesher's existing ``eta_bounds`` option, nothing in src/ changed) at ``--n`` chord
             divisions: lambda of the lowest modes by family (T60 recipe, A = K) and the static normal displacement of the panel under a mesh-independent smooth traction, K only and K_eff
                                                                                                           -> logs/l5_twoway/t85/patch_<tag>.json
    result   (login node): gates, series steps, observed order, pre-set readings                         -> logs/l5_twoway/t85/result.json

Pieces reused, not edited: ``l5tw_t33_twist_diag`` (Mesh, ring_geometry, region_labels), ``l5tw_t81_ring_sampling`` (T33 loader), ``l5tw_t60_modes`` (Geometry, mode_extras), ``l5tw_t56_kg`` (eigen_modes,
mode_summary, widen_t39), ``l5tw_t39_prestress`` (operators, light_case, slab_frames, te_node_set), ``l5tw_t36_te_mode`` (Solver), ``l5tw_t5f_cross`` (build_shell_from_run_case).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))
LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t85"
SCRATCH = Path(os.environ.get("SCRATCH", ""))
TOL_LAMBDA = 0.03  # README 2: a step below 3 % is settled
TOL_AMP = 0.03
TOL_FOLLOW = 0.10  # README 2 (H-B): the amplitude ratio follows 1 / (1 - 1 / lambda) within 10 %
MIN_RATIO = 1.25  # the finest pair must be a refinement step of at least this factor in N
PANEL_Z = (94.0, 96.5)  # README 3: the smooth traction acts on the TE-region nodes of these z [m] (the te_95 mode sits at z 95.3)
STATION_RR = (0.8, 0.9, 0.95)
R_ROTOR = 120.97


# ---------------------------------------------------------------------------------------------------------------- pure arithmetic (tested)
def elements_per_side(n_te: int) -> int:
    """Elements from the trailing junction to the trailing edge on ONE skin, from the number of nodes strictly behind the junction on both skins (``2k + 1``: k per side + the shared edge node)."""
    return 0 if n_te <= 0 else (int(n_te) + 1) // 2


def half_wave_elements(extent: float, size: float) -> float:
    if size <= 0.0:
        raise ValueError("element size must be positive")
    return float(extent) / float(size)


def amplification(lam: float) -> float:
    """1 / (1 - 1 / lambda): the pole of a linear-prestress response (T39, ``l5tw_t56_core.amplification``); needs lambda > 1."""
    if not lam > 1.0:
        raise ValueError(f"lambda {lam} <= 1: the prestressed operator is not positive definite, no amplification")
    return 1.0 / (1.0 - 1.0 / lam)


def step_pct(a: float, b: float) -> float:
    if a == 0.0:
        raise ValueError("step from zero")
    return 100.0 * (b - a) / a


def plate_error_at(s: float, errors: dict) -> float:
    """Relative error of MITC4's tension + shear buckling factor at refinement ``s`` (1 = the blade's own grid) from the stored levels ``{1: e1, 2: e2, 4: e4, 8: e8}`` (T60 Q1b-S): power law between the
    stored levels, the end segments extended outside."""
    lv = sorted(errors)
    xs = np.log([float(v) for v in lv])
    ys = np.log([float(errors[v]) for v in lv])
    x = math.log(s)
    k = int(np.clip(np.searchsorted(xs, x) - 1, 0, len(xs) - 2))
    slope = (ys[k + 1] - ys[k]) / (xs[k + 1] - xs[k])
    return float(math.exp(ys[k] + slope * (x - xs[k])))


def lambda_from_plate(lam_ref: float, s: float, errors: dict) -> float:
    """The blade factor at refinement ``s`` relative to the reference mesh, IF it carried the plate's discretisation error: ``lam_ref (1 + e(s)) / (1 + e(1))`` (derived, README 1.3)."""
    return float(lam_ref * (1.0 + plate_error_at(s, errors)) / (1.0 + plate_error_at(1.0, errors)))


def observed_order(values, ns, lo: float = 0.05, hi: float = 8.0):
    """Order p of ``v(N) = v_inf + a N^-p`` from three meshes (steps must shrink with refinement and keep one sign), bisection on the ratio of the two steps; None when the series has no such order."""
    (va, vb, vc), (na, nb, nc) = values, ns
    d1, d2 = va - vb, vb - vc
    if d1 == 0.0 or d2 == 0.0 or d1 * d2 < 0.0:
        return None
    target = d1 / d2

    def ratio(p):
        return (na ** -p - nb ** -p) / (nb ** -p - nc ** -p)

    f = lambda p: ratio(p) - target  # noqa: E731
    if f(lo) * f(hi) > 0.0:
        return None
    a, b = lo, hi
    for _ in range(200):
        m = 0.5 * (a + b)
        if f(a) * f(m) <= 0.0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


def richardson_limit(values, ns, p: float) -> float:
    """Limit of the last two meshes of a series of order ``p``."""
    (vb, vc), (nb, nc) = values, ns
    return float(vc + (vc - vb) * nc ** -p / (nb ** -p - nc ** -p))


def series_steps(series: dict) -> list[dict]:
    ns = sorted(series)
    return [{"from": a, "to": b, "pct": step_pct(series[a], series[b])} for a, b in zip(ns[:-1], ns[1:], strict=True)]


def gate_rel(reference: float, value: float, tol: float) -> dict:
    d = (value - reference) / reference if reference else float("nan")
    return {"reference": reference, "value": value, "rel": d, "tol": tol, "pass": bool(d == d and abs(d) <= tol)}


def read_hypotheses(lam: dict, a_keff: dict, a_k: dict, tol_lambda: float = TOL_LAMBDA, tol_amp: float = TOL_AMP, tol_follow: float = TOL_FOLLOW) -> dict:
    """The pre-set reading rules (README 2), applied to ``lam[N]`` (lowest te_95 factor), ``a_keff[N]`` and ``a_k[N]`` (peak panel displacement, K_eff and K only).

    H-R SUPPORTED: |step of lambda| and |step of the K_eff amplitude| both below the thresholds on the finest pair AND an earlier pair at or above the lambda threshold (it moved, then settled).
    NOT DECIDED: lambda still moves by the threshold or more on the finest pair (no plateau within the meshes available).  NOT SUPPORTED: lambda settled but never moved, or settled with an amplitude that did not.
    H-B SUPPORTED: every |step of lambda| below the threshold from the first pair and, on every pair, the K_eff amplitude ratio equals the amplifier ratio x the K-only ratio within ``tol_follow``."""
    ns = sorted(lam)
    if len(ns) < 2:
        raise ValueError("two meshes at least")
    steps = series_steps(lam)
    asteps = series_steps({n: a_keff[n] for n in ns})
    ok_ratio = ns[-1] / ns[-2] >= MIN_RATIO
    last_l, last_a = abs(steps[-1]["pct"]) / 100.0, abs(asteps[-1]["pct"]) / 100.0
    moved_before = any(abs(s["pct"]) / 100.0 >= tol_lambda for s in steps[:-1])
    if last_l >= tol_lambda:
        hr = "NOT DECIDED"
    elif last_a < tol_amp and moved_before:
        hr = "SUPPORTED"
    else:
        hr = "NOT SUPPORTED"
    follows = []
    for a, b in zip(ns[:-1], ns[1:], strict=True):
        meas = a_keff[b] / a_keff[a]
        pred = amplification(lam[b]) / amplification(lam[a]) * a_k[b] / a_k[a]
        follows.append({"from": a, "to": b, "measured": meas, "predicted": pred, "deviation": meas / pred - 1.0})
    settled = all(abs(s["pct"]) / 100.0 < tol_lambda for s in steps)
    hb = "SUPPORTED" if settled and all(abs(f["deviation"]) <= tol_follow for f in follows) else "NOT SUPPORTED"
    return {"finest_pair": [ns[-2], ns[-1]], "finest_pair_ratio_ok": bool(ok_ratio), "lambda_steps": steps, "amplitude_steps": asteps,
            "H-R": {"verdict": hr, "moved_before": bool(moved_before)}, "H-B": {"verdict": hb, "follows": follows, "lambda_settled_from_first_pair": bool(settled)}}


def panel_relative(un_panel, slab_panel, ref_by_slab: dict) -> np.ndarray:
    """Normal displacement of the panel nodes minus that of the box (cap nodes) of their own 1 m slab: removes the rigid motion and the global bending of the blade (amendment A1: the absolute displacement
    of the loaded nodes contains the cantilever deflection of the whole blade under the traction and is not a panel quantity).  A slab without a box reference raises KeyError."""
    return np.array([float(u) - float(ref_by_slab[k]) for u, k in zip(un_panel, slab_panel, strict=True)])


def make_case(base: Path, out_dir: Path, n: int, eta_lo: float, span_aspect: float | None = None) -> Path:
    """Copy of the run's ``case/solid.yaml`` with ``chord_divisions`` = n and, for ``eta_lo`` > 0, the mesher's existing ``eta_bounds`` = [eta_lo, 1.0] (an outboard patch); with ``span_aspect`` given, the
    mesher's existing ``span_aspect`` (spanwise size = span_aspect x chordwise size, T89 / STUDY.md G2) too; nothing else changes, and without it the base's ``span_aspect`` is kept as it is."""
    import yaml

    if not 0.0 <= eta_lo < 1.0:
        raise ValueError(f"eta_lo must be in [0, 1), got {eta_lo}")
    if span_aspect is not None and not (math.isfinite(span_aspect) and span_aspect > 0.0):
        raise ValueError(f"span_aspect must be finite and > 0, got {span_aspect}")
    cfg = yaml.safe_load(Path(base).read_text())
    p = cfg["mesh"]["generator"]["params"]
    p["chord_divisions"] = n
    p.pop("eta_bounds", None)
    if eta_lo > 0.0:
        p["eta_bounds"] = [float(eta_lo), 1.0]
    if span_aspect is not None:
        p["span_aspect"] = float(span_aspect)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / "solid.yaml"
    out.write_text(yaml.safe_dump(cfg))
    return out


# ---------------------------------------------------------------------------------------------------------------- stage stored
def _j(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def lowest_by_family(modes: list[dict], family: str):
    c = [m for m in modes if m.get("family") == family and m.get("lambda") is not None]
    return min(c, key=lambda m: m["lambda"]) if c else None


def panel_counts(T33, m, strip: int) -> dict:
    """Panel geometry of strip ring ``strip`` of T33 mesh ``m``: nodes behind the trailing junction, elements per side, chord extent of the panel and the element sizes (chord, span)."""
    ring = m.strip_rings[strip]
    z = float(m.Xb[ring, 2].mean())
    full = m.full_ring(ring)
    g = T33.ring_geometry(m, full)
    win = m.window(z, g)
    if win is None:
        return {"strip": strip, "z": z, "window": False}
    lab = T33.region_labels(m, full, g, win)
    n_te = int((lab == "te").sum())
    e_frac, c_ring = float(win[3]), float(np.ptp(g["c"]))
    k = elements_per_side(n_te)
    zs = np.array(sorted(zz for zz, _ in m.groups))
    near = zs[np.abs(zs - z) <= 1.0]
    dz = float(np.median(np.diff(near))) if len(near) > 2 else float("nan")
    return {"strip": strip, "z": z, "window": True, "r_over_R": float(m.ref_r[strip] / R_ROTOR), "n_te_nodes": n_te, "elements_per_side": k, "E": e_frac, "c_ring": c_ring,
            "panel_chord_m": e_frac * c_ring, "chord_element_m": e_frac * c_ring / k if k else float("nan"), "span_spacing_m": dz}


def cmd_stored(a) -> int:
    import l5tw_t81_ring_sampling as T81

    t0 = time.time()
    doc: dict = {"written": time.strftime("%Y-%m-%d"), "snapshot": str(a.snap)}
    # (1) elements across the panel on the stored meshes
    counts = {}
    for tag, field in (("n15", "n15r"), ("n20", "n20r"), ("n30", "n30r"), ("n40", "n40s")):
        T33 = T81._t33(tag if tag != "n40" else None, a.snap)
        m = T33.Mesh(field)
        rows = {}
        for x in STATION_RR:
            k = int(np.argmin(np.abs(m.ref_r / R_ROTOR - x)))
            rows[f"{x:g}"] = panel_counts(T33, m, k)
        counts[tag] = {"nodes": int(len(m.X)), "stations": rows}
        print(f"[{time.time() - t0:5.0f}s] {tag} counts", flush=True)
    doc["panel_counts"] = counts
    # (2) stored factors and lobes (T60 N15 / N20 / N22 / N30; T39 / T40 N40)
    modes = {}
    for tag in ("n15", "n20", "n22", "n30"):
        d = _j(LOGS / f"t60/modes/modes_{tag}.json")
        ms = d["modes"]["modes"]
        modes[tag] = {"nodes": d["mesh"]["nodes"], "chord_divisions": d["chord_divisions"],
                      "families": {f: ({k: lm[k] for k in ("lambda", "z_of_largest_node", "family")} | {"lobe": lm["lobe"]}) for f in ("te_95", "tip_skin", "web_end") if (lm := lowest_by_family(ms, f))},
                      "lowest": {"lambda": ms[0]["lambda"], "family": ms[0]["family"]}}
    b40 = _j(LOGS / "t39/buckling_n40.json")["buckling"]
    w40 = _j(LOGS / "t40/webend_n40_floor0.001.json")["modes"]
    modes["n40"] = {"nodes": 182196, "chord_divisions": 40, "note": "STORED, band-only te value (T39 te_nodes_of_band, the rest held: an upper bound) and the z >= 105 block of T40 (floor 0.001); no lobe stored",
                    "families": {"te_95": {"lambda": b40["te_nodes_of_band"]["lambda_cr"][0]}, "tip_skin": {"lambda": [m["lambda"] for m in w40 if m["z_of_largest_node"] > 112.6][0]}, "web_end": {"lambda": w40[0]["lambda"]}},
                    "lowest": {"lambda": w40[0]["lambda"], "family": "web_end"}}
    doc["stored_lambda"] = modes
    # (3) plate law and its application to the blade lobe
    pl = _j(LOGS / "t60/plate/plate_shear.json")
    errors = {int(k): v for k, v in pl["reading"]["ours"]["errors"].items()}
    doc["plate"] = {"errors": errors, "spec": pl["spec"]["lobe"] | {"grid": [pl["spec"]["n_long"], pl["spec"]["n_short"]]}, "source": "logs/l5_twoway/t60/plate/plate_shear.json (T60 Q1b-S, tension + shear, MITC4, x1 = the N20 te_95 lobe grid 35 x 10)"}
    law = {}
    for fam in ("te_95", "tip_skin"):
        ref = modes["n20"]["families"][fam]["lambda"]
        row = {}
        for n in (15, 20, 30, 40):
            row[str(n)] = {"s": n / 20.0, "lambda_law": lambda_from_plate(ref, n / 20.0, errors), "lambda_stored": modes[f"n{n}"]["families"][fam]["lambda"]}
            row[str(n)]["rel_law_vs_stored"] = row[str(n)]["lambda_law"] / row[str(n)]["lambda_stored"] - 1.0
        row["converged_law"] = ref / (1.0 + plate_error_at(1.0, errors))
        row["amplification_N20"], row["amplification_converged_law"] = amplification(ref), amplification(row["converged_law"])
        law[fam] = row
    doc["plate_law_on_blade"] = law
    # (4) amplitudes (transcribed from logs/l5_twoway/t36/table.md, guarded against the file text) against the amplifier
    t36 = (LOGS / "t36/table.md").read_text()
    amp = {"residual_mm_s": {20: 141.8, 30: 150.8, 40: 181.0}, "residual_mm_K_only": {20: 66.3, 30: 68.2, 40: 73.3}, "residual_mm_K_eff_aero": {20: 131.7, 30: 140.1, 40: 169.0}, "residual_mm_cap_only": {20: 9.3, 30: 10.3, 40: 12.8},
           "lambda_T39_te_band": {20: 1.545, 30: 1.490, 40: 1.415}}
    for key in ("141.8", "150.8", "181.0", "66.3", "68.2", "73.3", "131.7", "140.1", "169.0"):
        if key not in t36:
            raise SystemExit(f"transcribed amplitude {key} not found in t36/table.md")
    amp["amplifier_T39"] = {n: amplification(v) for n, v in amp["lambda_T39_te_band"].items()}
    amp["keff_over_k"] = {n: amp["residual_mm_K_eff_aero"][n] / amp["residual_mm_K_only"][n] for n in (20, 30, 40)}
    amp["ratio_to_N20"] = {"amplifier": {n: amp["amplifier_T39"][n] / amp["amplifier_T39"][20] for n in (30, 40)}, "keff_over_k": {n: amp["keff_over_k"][n] / amp["keff_over_k"][20] for n in (30, 40)},
                           "residual_s": {n: amp["residual_mm_s"][n] / amp["residual_mm_s"][20] for n in (30, 40)}, "residual_cap_only": {n: amp["residual_mm_cap_only"][n] / amp["residual_mm_cap_only"][20] for n in (30, 40)}}
    amp["ratio_to_N20"]["amplifier_x_Konly"] = {n: amp["ratio_to_N20"]["amplifier"][n] * amp["residual_mm_K_only"][n] / amp["residual_mm_K_only"][20] for n in (30, 40)}
    amp["w_over_h_N20"] = 141.8e-3 / 5.1e-3  # panel residual / median TE thickness 4.7-5.4 mm of T36 H3 (z 94-96, N20 4.89 mm; T39 5.4 mm): order of magnitude only
    doc["amplitudes"] = amp
    # box twist 0.95 R (T33 'box' read, webs included; own ring; T36 pair tables / T35 trend)
    doc["box_095_T33_box"] = {"s_production_loads": {20: -3.3229, 30: -3.3630, 40: -3.5172}, "c_cap_only_loads": {20: -3.1473, 30: -3.1550, 40: -3.5252}, "source": "logs/l5_twoway/t36/pair_n{20,30,40}c_n{20,30,40}s/table.md (own ring)",
                                  "coupled_box_skin_T83": {15: -3.2613, 20: -3.3283, 30: -3.3818}}
    bs = doc["box_095_T33_box"]["coupled_box_skin_T83"]
    doc["box_095_T33_box"]["order_T83_series"] = observed_order([bs[15], bs[20], bs[30]], (15, 20, 30))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "stored.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(f"[{time.time() - t0:5.0f}s] stored.json written", flush=True)
    return 0


# ---------------------------------------------------------------------------------------------------------------- stage patch
def nodal_areas(geo, n_nodes: int) -> np.ndarray:
    """Tributary area of every node: the sum over its elements of area / corners (mesh-independent traction = pressure x this)."""
    out = np.zeros(n_nodes)
    for ids, ar in zip(geo.ids, geo.area, strict=True):
        out[ids] += ar / len(ids)
    return out


def cmd_patch(a) -> int:
    import l5tw_t5f_cross as X5F
    import l5tw_t33_twist_diag as T33
    import l5tw_t36_te_mode as T36M
    import l5tw_t39_prestress as T39P
    import l5tw_t56_kg as T56K
    import l5tw_t60_modes as T60M
    from aeroelast.core.mesh.cone import cone_directions

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    T56K.widen_t39()
    case = make_case(a.base_case, a.out_dir / "cases" / a.tag / "case", a.n, a.eta_lo, a.span_aspect)
    mesh, asm, info = X5F.build_shell_from_run_case(case, X5F.CONE)
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    dpn = asm.dofs_per_node
    stamp(f"{info['describe']} -> nodes {info['nodes']} elements {info['elements']} dofs {asm.dofs_count} z [{(Xc @ span).min():.2f}, {(Xc @ span).max():.2f}]")
    doc = {"tag": a.tag, "chord_divisions": a.n, "eta_lo": a.eta_lo, "mesh": info, "case_yaml": str(case.relative_to(REPO)), "aeroelast": sys.modules["aeroelast"].__file__, "nev": a.nev, "snapshot": str(a.snap)}
    a.out_dir.mkdir(parents=True, exist_ok=True)

    def save():
        (a.out_dir / f"patch_{a.tag}.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")

    lc = T39P.light_case(mesh, asm, Xc, span)
    K, Kg, _Ksp, K_eff, free, _ = T39P.operators(asm, mesh)
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = T39P.slab_frames(lc, outer, zn[outer])
    web_nodes = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allWebEls"].elements for n in e.node_ids])
    geo = T60M.Geometry(mesh, asm, Xc, span, frames, outer, zn, web_nodes, lc)
    stamp("operators, pre-stress and geometry ready")
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    lobes, shapes = [], []

    def summarise(full):
        rep = T56K.mode_summary(full, dpn, lc, frames, outer, zn, te_nodes, te_pos)
        extra, lobe = T60M.mode_extras(full, dpn, geo, K, Kg, None, rep, zn)
        lobes.append(lobe)
        shapes.append(full)
        return {**rep, **extra}

    res = T56K.eigen_modes(K, Kg, free, dpn, a.nev, summarise)
    for m in res["modes"]:
        m.pop("kg_work", None)
    doc["modes"] = res
    doc["lambdas"] = [m["lambda"] for m in res["modes"] if m["lambda"] is not None]
    stamp(f"lambda {np.round(doc['lambdas'], 4).tolist()} families {[m['family'] for m in res['modes']]}")
    save()
    # the smooth traction: p = 1 kPa x tributary area along the chord-normal direction on the TE-region nodes of PANEL_Z (mesh-independent: a pressure, not a node count)
    area = nodal_areas(geo, len(Xc))
    sel = np.flatnonzero((geo.region == "te") & (zn >= PANEL_Z[0]) & (zn < PANEL_Z[1]) & geo.has_outer)
    dhat = np.zeros((len(Xc), 3))
    for i in sel:
        fr = frames.get(np.floor(zn[i]))
        d = np.cross(span, fr["e1"])
        dhat[i] = d / np.linalg.norm(d)
    f = np.zeros((len(Xc), dpn))
    f[sel, :3] = 1000.0 * area[sel, None] * dhat[sel]
    f = f.ravel()
    stamp(f"traction on {len(sel)} nodes, area {area[sel].sum():.4f} m2, resultant {np.linalg.norm(f.reshape(-1, dpn)[:, :3].sum(0)):.3f} N")
    cap = np.flatnonzero((geo.region == "cap") & geo.has_outer)
    slab_of = lambda idx: [int(np.floor(zn[i])) for i in idx]  # noqa: E731
    out = {"n_loaded_nodes": int(len(sel)), "area_m2": float(area[sel].sum()), "pressure_Pa": 1000.0, "z_window_m": list(PANEL_Z)}
    for name, A in (("K", K), ("K_eff", K_eff)):
        u = T36M.Solver(asm, A, free).solve(f).reshape(-1, dpn)[:, :3]
        un = (u[sel] * dhat[sel]).sum(1)
        ref = {}
        for k in set(slab_of(sel)):
            members = cap[np.array(slab_of(cap)) == k]
            fr = frames.get(float(k))
            d = np.cross(span, fr["e1"])
            d = d / np.linalg.norm(d)
            ref[k] = float((u[members] @ d).mean())
        rel = panel_relative(un, slab_of(sel), ref)
        out[name] = {"rel_max_abs_mm": float(1e3 * np.abs(rel).max()), "rel_rms_mm": float(1e3 * np.sqrt((rel**2).mean())), "rel_z_of_max": float(zn[sel][int(np.argmax(np.abs(rel)))]), "box_ref_mm": {str(k): 1e3 * v for k, v in sorted(ref.items())},
                     "max_abs_normal_mm": float(1e3 * np.abs(un).max()), "rms_normal_mm": float(1e3 * np.sqrt((un**2).mean())), "mean_normal_mm": float(1e3 * un.mean()), "z_of_max": float(zn[sel][int(np.argmax(np.abs(un)))])}
        stamp(f"{name}: {out[name]}")
    out["K_eff_over_K_max"] = out["K_eff"]["max_abs_normal_mm"] / out["K"]["max_abs_normal_mm"]
    out["K_eff_over_K_rel"] = out["K_eff"]["rel_max_abs_mm"] / out["K"]["rel_max_abs_mm"]
    doc["panel_traction"] = out
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


# ---------------------------------------------------------------------------------------------------------------- stage result
GATE_FULL = {20: {"te_95": 1.5321306180442573, "tip_skin": 1.3102277908801863}, 30: {"te_95": 1.4788, "tip_skin": 1.2447}}  # stored full-blade values (T60 modes_n20 / modes_n30)


def cmd_result(a) -> int:
    patches = {int(_j(p)["chord_divisions"]): _j(p) for p in sorted(OUT.glob("patch_p*.json")) if "elapsed_s" in _j(p)}
    full = [_j(p) for p in sorted(OUT.glob("patch_full*.json")) if "elapsed_s" in _j(p)]
    doc: dict = {"patch_meshes": sorted(patches)}
    fam = lambda d, f: (lowest_by_family(d["modes"]["modes"], f) or {}).get("lambda")  # noqa: E731
    gates = {}
    for n, ref in GATE_FULL.items():
        if n in patches:
            for f_, v in ref.items():
                if fam(patches[n], f_) is not None:
                    gates[f"lambda_{f_}_patch_N{n}_vs_full_stored"] = gate_rel(v, fam(patches[n], f_), 0.02)
    if full and 20 in patches:
        gates["lambda_te_95_full_N20_reproduces_T60"] = gate_rel(GATE_FULL[20]["te_95"], fam(full[0], "te_95"), 1e-3)
        gates["amplitude_K_eff_patch_N20_vs_full_N20"] = gate_rel(full[0]["panel_traction"]["K_eff"]["rel_max_abs_mm"], patches[20]["panel_traction"]["K_eff"]["rel_max_abs_mm"], 0.03)
    doc["gates"] = gates
    doc["gates_all_pass"] = bool(gates) and all(g["pass"] for g in gates.values())
    rows = {}
    for n, d in sorted(patches.items()):
        rows[n] = {"nodes": d["mesh"]["nodes"], "te_95": fam(d, "te_95"), "tip_skin": fam(d, "tip_skin"), "web_end": fam(d, "web_end"), "lowest": d["modes"]["modes"][0]["lambda"], "elapsed_s": d["elapsed_s"],
                   "A_K_mm": d["panel_traction"]["K"]["rel_max_abs_mm"], "A_Keff_mm": d["panel_traction"]["K_eff"]["rel_max_abs_mm"], "Keff_over_K": d["panel_traction"]["K_eff_over_K_rel"],
                   "lobe_te_95": (lowest_by_family(d["modes"]["modes"], "te_95") or {}).get("lobe")}
    doc["patch_table"] = rows
    ns = [n for n in rows if rows[n]["te_95"] is not None]
    if len(ns) >= 2 and doc["gates_all_pass"]:
        lam = {n: rows[n]["te_95"] for n in ns}
        doc["reading"] = read_hypotheses(lam, {n: rows[n]["A_Keff_mm"] for n in ns}, {n: rows[n]["A_K_mm"] for n in ns})
        if len(ns) >= 3:
            last3 = sorted(ns)[-3:]
            p = observed_order([lam[n] for n in last3], last3)
            doc["order_te_95_last3"] = p
            if p:
                doc["lambda_limit_richardson"] = richardson_limit([lam[last3[1]], lam[last3[2]]], last3[1:], p)
                doc["amplifier_at_limit"] = amplification(doc["lambda_limit_richardson"])
    else:
        doc["reading"] = "NOT READ: fewer than two te_95 meshes or a gate failed"
    (OUT / "result.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(json.dumps({k: doc[k] for k in ("gates_all_pass", "patch_table")}, indent=1, default=float)[:3000])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stored")
    s.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t69/snap")
    s.set_defaults(fn=cmd_stored)
    p = sub.add_parser("patch")
    p.add_argument("--tag", required=True)
    p.add_argument("--n", type=int, required=True)
    p.add_argument("--eta-lo", type=float, required=True)
    p.add_argument("--base-case", type=Path, required=True)
    p.add_argument("--snap", type=Path, required=True)
    p.add_argument("--nev", type=int, default=8)
    p.add_argument("--span-aspect", type=float, default=None, help="mesher span_aspect (T89 G2); default: the base case's value")
    p.add_argument("--out-dir", type=Path, default=OUT, help="directory of cases/ and patch_<tag>.json (default logs/l5_twoway/t85)")
    p.set_defaults(fn=cmd_patch)
    r = sub.add_parser("result")
    r.set_defaults(fn=cmd_result)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
