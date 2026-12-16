"""L5 T61 (odd/tasks/l5-two-way.md S5 S11): the twist the BEM receives from ``bem.twist_estimator`` ``ring`` and ``box_skin`` on the stored time-mean deformed state of run 11786724 (N20),
and the static one-pass BEM thrust / torque / power with each (NOT coupled).  Criteria: ``logs/l5_twoway/t61/README.md`` section 6 (written before any number).

    scripts/aeroenv.sh python -u tools/l5tw_t61_onepass.py --out logs/l5_twoway/t61/onepass.json        # SLURM: builds the N20 participant (~4 min), then 3 static BEM evaluations of 36 azimuths

One participant of the run's own ``case/fluid.yaml`` is built with ``twist_estimator: box_skin`` from the working tree ``src``; the ``ring`` twist is the same participant with its box indices
switched off for that call (``_strip_box_indices = None``), the radius and the prebend are the participant's and identical for both.  Recipe of ``tools/l5tw_t48_t49_swaps.py`` (T43 / T49): static
production BEM (``Setup.evaluate``, 36 azimuths), presweep not passed, pp of the rigid twin.  Gates (a failing gate withholds the reading): rigid vs the stored record, the participant ring read
vs T53's stored ``skin_arc`` at every strip and at the stations, the box read vs T53's stored ``skin_between_arc`` at the finite strips (the 0.06 deg of README 4 (5)).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

QTY = ("thrust", "torque", "power")
STATIONS = (0.3, 0.6, 0.8, 0.95)  # r/R of the table
T49_RANGE = {"thrust": (0.08, 0.44), "torque": (0.15, 0.44), "power": (0.15, 0.44)}  # pp, L140: removing the 0.95 R twist gap (F3 / AD / F2, every window)
FACTOR = 3.0  # the stated reading rule
TOL_BOX_DEG = 0.06  # README 4 (5): fixed by the parent before any run
TOL_RING_DEG = 1e-6  # the participant's ring read vs T53's stored skin_arc: same code path and data
TOL_RIGID_PP = 1e-6
T53_READS = REPO / "logs/l5_twoway/t53/reads_t51.json"
MEANS = REPO / "logs/l5_twoway/t51/means.npz"
RUN = Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t51/n20_sv_tight60_kgu_false-11786724"


# ---------------------------------------------------------------------------------------------------------------
# pure helpers (tested)
# ---------------------------------------------------------------------------------------------------------------
def effect_pp(new: dict, base: dict, rigid: dict) -> dict:
    """``new - base`` in percentage points of the rigid value, per quantity."""
    return {q: 100.0 * (new[q] - base[q]) / rigid[q] for q in QTY}


def reading(value_pp: float, lo: float, hi: float, factor: float = FACTOR) -> dict:
    """README 6: CONSISTENT iff the sign is positive and ``value`` lies within a factor ``factor`` of the range ``[lo, hi]`` (``lo / factor .. hi * factor``)."""
    band = (lo / factor, hi * factor)
    positive = bool(value_pp > 0.0)
    return {"value_pp": float(value_pp), "sign_positive": positive, "band": band, "consistent": bool(positive and band[0] <= value_pp <= band[1])}


def agreement(a, b, indices) -> dict:
    """Largest ``|a - b|`` over the ``indices`` where both are finite (``n`` of them) and where it occurs."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    idx = [int(i) for i in indices if np.isfinite(a[i]) and np.isfinite(b[i])]
    if not idx:
        return {"n": 0, "max_abs": float("nan"), "worst_index": None}
    d = np.abs(a[idx] - b[idx])
    return {"n": len(idx), "max_abs": float(d.max()), "worst_index": idx[int(d.argmax())]}


def compare_fallback(fallback, stored_deg) -> dict:
    """The participant's fallback strips beside the strips where T53's stored ``skin_between_arc`` is NaN."""
    mine = sorted(int(k) for k in fallback)
    t53 = [int(k) for k in np.flatnonzero(np.isnan(np.asarray(stored_deg, float)))]
    return {"participant": mine, "t53_nan": t53, "only_participant": sorted(set(mine) - set(t53)), "only_t53": sorted(set(t53) - set(mine))}


def bracketing_strips(ref_r, r_station: float) -> tuple[int, int]:
    """The two strips whose linear interpolation gives the station value (``l5tw_t53_core.station_value``)."""
    r = np.asarray(ref_r, float)
    hi = int(np.clip(np.searchsorted(r, r_station, side="left"), 1, len(r) - 1))
    return hi - 1, hi


# ---------------------------------------------------------------------------------------------------------------
# the measurement
# ---------------------------------------------------------------------------------------------------------------
def run(a) -> dict:
    import l5tw_t30_delta_split as T30
    import l5tw_t33_twist_diag as T33
    import l5tw_t43_region_swap as T43
    import l5tw_t48_t49_swaps as T49
    import l5tw_t53_core as C53

    rig_rec, _ = T30.rigid_record(a.rigid_record)
    su = T30.Setup(a.run, a.snap)
    su.cfg["bem"]["twist_estimator"] = "box_skin"
    prod = su.participant()
    if prod.box_skin_fallback_strips is None or prod._strip_box_indices is None:
        raise RuntimeError("the participant did not build the box indices")
    rigid = su.rigid()
    gates: dict = {"rigid_vs_record_pp": {q: 100.0 * (rigid[q] / rig_rec[q] - 1.0) for q in QTY}}
    T43.check_gate("rigid_vs_record", gates["rigid_vs_record_pp"], T49.GATE_TOL_PP)

    box_indices = prod._strip_box_indices
    prod._strip_box_indices = None  # the ring read: the participant exactly as the key-off one
    pb, r_ring, tw_ring, info, Uc = T30.f1_field(su, a.means)
    prod._strip_box_indices = box_indices
    r_box, tw_box = prod._compute_deformed_geometry(Uc)
    runtime_fallbacks = int(getattr(prod, "last_box_skin_runtime_fallbacks", -1))  # strips whose box read was None on this field (-1: the code has no counter)
    if not np.array_equal(r_ring, r_box):
        raise RuntimeError("the radius differs between the estimators (it must not)")
    sense = prod._twist_mesh_to_bem
    deg = {"ring": np.degrees((tw_ring - su.tw_ref) / sense), "box_skin": np.degrees((tw_box - su.tw_ref) / sense)}  # mesh sense, nose-down negative (T53)
    t53 = json.loads(a.t53_reads.read_text())
    ref_r = np.asarray(t53["ref_r"], float)
    if np.abs(ref_r - su.ba.r).max() > 1e-9:
        raise RuntimeError("T53 strips differ from the BEM strips of the YAML")
    st = {k: np.asarray(v, float) for k, v in t53["strips"].items()}
    finite = [k for k in range(len(ref_r)) if np.isfinite(st["skin_between_arc"][k])]
    core = [k for k in range(len(ref_r)) if ref_r[k] >= 0.5 * T33.R_ROTOR]
    gates["ring_vs_t53_skin_arc_deg"] = agreement(deg["ring"], st["skin_arc"], range(len(ref_r)))
    gates["box_vs_t53_skin_between_arc_deg_all_finite"] = agreement(deg["box_skin"], st["skin_between_arc"], finite)
    gates["box_vs_t53_skin_between_arc_deg_core"] = agreement(deg["box_skin"], st["skin_between_arc"], [k for k in finite if k in core])
    stations = {}
    for s in STATIONS:
        rs = s * T33.R_ROTOR
        lo, hi = bracketing_strips(ref_r, rs)
        row = {"strips": [lo, hi], "r_over_R": [float(ref_r[lo] / T33.R_ROTOR), float(ref_r[hi] / T33.R_ROTOR)]}
        for name in ("ring", "box_skin"):
            row[name] = C53.station_value(ref_r, deg[name], rs)[0]
        row["t53_skin_arc"] = C53.station_value(ref_r, st["skin_arc"], rs)[0]
        row["t53_skin_between_arc"] = C53.station_value(ref_r, st["skin_between_arc"], rs)[0]
        row["t53_box"] = C53.station_value(ref_r, st["box"], rs)[0]
        row["box_skin_minus_ring"] = row["box_skin"] - row["ring"]
        stations[f"{s:.2f}"] = row
    gates["ring_vs_t53_skin_arc_stations_deg"] = max(abs(v["ring"] - v["t53_skin_arc"]) for v in stations.values() if np.isfinite(v["ring"]))
    bracket_ok = {s: agreement(deg["box_skin"], st["skin_between_arc"], v["strips"]) for s, v in stations.items()}
    gates["box_vs_t53_at_bracketing_strips_deg"] = bracket_ok
    gate_pass = bool(
        max(abs(x) for x in gates["rigid_vs_record_pp"].values()) <= T49.GATE_TOL_PP
        and gates["ring_vs_t53_skin_arc_deg"]["max_abs"] <= TOL_RING_DEG
        and all(v["n"] == 0 or v["max_abs"] <= TOL_BOX_DEG for v in bracket_ok.values() if v is not None)
    )
    tips = list(range(len(ref_r) - 5, len(ref_r)))
    doc = {
        "aeroelast": su.aeroelast_file, "run": str(a.run), "means": str(a.means), "field_vs_run_csv": info["mean_field_vs_mean_of_fed_values"],
        "mesh": "N20 chord-scaled, run 11786724 (T51); 33091 coupling nodes; not a convergence claim",
        "runtime_fallbacks_on_mean_field": runtime_fallbacks,
        "fallback": compare_fallback(prod.box_skin_fallback_strips, st["skin_between_arc"]),
        "fallback_r_over_R": [float(ref_r[k] / T33.R_ROTOR) for k in prod.box_skin_fallback_strips],
        "gates": gates, "gates_pass": gate_pass, "stations": stations,
        "tip_strips": {"strips": tips, "r_over_R": [float(ref_r[k] / T33.R_ROTOR) for k in tips], "ring": [float(deg["ring"][k]) for k in tips], "box_skin": [float(deg["box_skin"][k]) for k in tips]},
        "strips_deg": {"ref_r": ref_r.tolist(), "ring": deg["ring"].tolist(), "box_skin": deg["box_skin"].tolist()},
        "participant_strips_changed": [int(k) for k in np.flatnonzero(np.abs(deg["box_skin"] - deg["ring"]) > 0.0)],
    }
    bem = {"rigid": rigid, "ring": T49.ev(su, pb, r_ring, tw_ring), "box_skin": T49.ev(su, pb, r_ring, tw_box)}
    doc["bem"] = bem
    doc["delta_pct_of_rigid"] = {n: {q: T49.pct(bem[n][q], rigid[q]) for q in QTY} for n in ("ring", "box_skin")}
    eff = effect_pp(bem["box_skin"], bem["ring"], rigid)
    doc["effect_pp"] = eff
    doc["reading"] = {q: reading(eff[q], *T49_RANGE[q]) for q in QTY} if gate_pass else "WITHHELD: a gate failed"
    return doc


def render(d: dict) -> str:
    L = ["# L5 T61 one-pass (static BEM, NOT coupled): twist per estimator on the time-mean deformed state of run 11786724 (N20)", ""]
    L.append(f"gates pass: {d['gates_pass']}; rigid vs record (pp) {d['gates']['rigid_vs_record_pp']}; ring vs T53 skin_arc max {d['gates']['ring_vs_t53_skin_arc_deg']['max_abs']:.3e} deg; "
             f"box vs T53 skin_between_arc: finite strips max {d['gates']['box_vs_t53_skin_between_arc_deg_all_finite']['max_abs']:.4f} deg (n {d['gates']['box_vs_t53_skin_between_arc_deg_all_finite']['n']}), "
             f"r/R >= 0.5 max {d['gates']['box_vs_t53_skin_between_arc_deg_core']['max_abs']:.4f} deg")
    L += [
        "",
        (
            f"fallback strips (participant): {d['fallback']['participant']} (r/R {', '.join(f'{x:.4f}' for x in d['fallback_r_over_R'])}); T53 NaN: {d['fallback']['t53_nan']}; "
            f"only participant {d['fallback']['only_participant']}, only T53 {d['fallback']['only_t53']}"
        ),
        "",
        "| r/R | strips | ring | box_skin | box_skin - ring | T53 skin_arc | T53 skin_between_arc | T53 box |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for s, v in d["stations"].items():
        L.append(f"| {s} | {v['strips'][0]}, {v['strips'][1]} | {v['ring']:.4f} | {v['box_skin']:.4f} | {v['box_skin_minus_ring']:+.4f} | {v['t53_skin_arc']:.4f} | {v['t53_skin_between_arc']:.4f} | {v['t53_box']:.4f} |")
    t = d["tip_strips"]
    L += ["", "tip strips (r/R: ring / box_skin, deg): " + "; ".join(f"{r:.4f}: {a:.4f} / {b:.4f}" for r, a, b in zip(t["r_over_R"], t["ring"], t["box_skin"], strict=True)), "",
          "| quantity | rigid | ring | box_skin | ring (pp of rigid) | box_skin (pp of rigid) | box_skin - ring (pp of rigid) |", "|---|---|---|---|---|---|---|"]
    for q in QTY:
        L.append(f"| {q} | {d['bem']['rigid'][q]:.6g} | {d['bem']['ring'][q]:.6g} | {d['bem']['box_skin'][q]:.6g} | {d['delta_pct_of_rigid']['ring'][q]:+.4f} | {d['delta_pct_of_rigid']['box_skin'][q]:+.4f} | {d['effect_pp'][q]:+.4f} |")
    L.append("")
    if isinstance(d["reading"], str):
        L.append(d["reading"])
    else:
        for q in QTY:
            r = d["reading"][q]
            L.append(f"- {q}: effect {r['value_pp']:+.4f} pp, T49 range {T49_RANGE[q]}, factor-3 band {r['band'][0]:.3f} .. {r['band'][1]:.3f}, sign positive {r['sign_positive']}: **{'CONSISTENT' if r['consistent'] else 'MISS'}**")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True, help="onepass.json; onepass.md is written beside it")
    ap.add_argument("--run", type=Path, default=RUN)
    ap.add_argument("--snap", type=Path, default=REPO, help="tree whose src/ holds the engine (default: this checkout)")
    ap.add_argument("--means", type=Path, default=MEANS)
    ap.add_argument("--t53-reads", type=Path, default=T53_READS)
    ap.add_argument("--rigid-record", type=Path, default=None)
    a = ap.parse_args(argv)
    if a.rigid_record is None:
        import l5tw_t43_region_swap as T43

        a.rigid_record = T43.RECORD
    doc = run(a)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    a.out.with_suffix(".md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
