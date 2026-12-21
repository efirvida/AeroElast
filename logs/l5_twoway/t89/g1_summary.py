"""L5 T89 G1: reads g1_n{30,40,50}.json (raw clean_source reports) and tabulates the README section-4 clauses, each as written (bounds inclusive, no tolerance)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = [{"seam0", "layer/TE_reinforcement_SS/end_nd_arc"}, {"layer/TE_reinforcement_PS/start_nd_arc", "seam1"}]
GAP, ONSET, RL = (5.4e-3, 8e-3), (95.0, 95.9), (0.031, 0.04)
for n in (30, 40, 50):
    d = json.loads((HERE / f"g1_n{n}.json").read_text())
    kept = d["kept_with_row_limits"]
    print(f"== N{n}: clean_source called with h={d['clean_source_call']['h']:.5f} tau={d['clean_source_call']['tau']} mode={d['clean_source_call']['mode']} {d['clean_source_call']['keywords']}; size chord / span at z 95.3: {d['clean_source_call']['size_chord_at_z95.3_m']:.5f} / {d['clean_source_call']['size_span_at_z95.3_m']:.5f} m; {d['n_stations']} stations; kept {len(kept)}")
    for k in kept:
        names = set(k["lines"])
        pred = any(names == p for p in PAIRS)
        iv = [r for r in d["row_limits"]["per_interval"] if k["s_from_m"] - 1e-9 <= 0.5 * (r["s_from_m"] + r["s_to_m"]) <= k["s_to_m"] + 1e-9]
        inside = [r for r in iv if RL[0] <= r["limit_m"] <= RL[1]]
        imin = min(iv, key=lambda r: r["limit_m"])
        print(f"  kept {k['lines']}  predicted pair: {pred}")
        print(f"    min_gap {1e3 * k['min_gap_m']:.3f} mm in [5.4, 8]: {GAP[0] <= k['min_gap_m'] <= GAP[1]}; max_gap {1e3 * k['max_gap_m']:.2f} mm; {k['n_intervals']} intervals")
        print(f"    onset s_from {k['s_from_m']:.3f} m in [95.0, 95.9]: {ONSET[0] <= k['s_from_m'] <= ONSET[1]}; ends s_to {k['s_to_m']:.3f} m")
        print(f"    row_limits over the {len(iv)} intervals: min {imin['limit_m']:.5f} m (at s {imin['s_from_m']:.3f}-{imin['s_to_m']:.3f}), max {max(r['limit_m'] for r in iv):.5f} m; all in [0.031, 0.04]: {len(inside) == len(iv)}; {len(inside)} of {len(iv)} intervals inside; min alone in range: {RL[0] <= imin['limit_m'] <= RL[1]} (min - 0.031 = {1e3 * (imin['limit_m'] - 0.031):+.3f} mm)")
    te_bands = [b for b in d["report"]["bands"] if any(x in ("seam0", "seam1") for x in b["lines"])]
    for b in te_bands:
        print(f"  merged (not kept) {b['lines']}: s {b['s_from_m']:.3f}-{b['s_to_m']:.3f} m, max_gap {1e3 * b['max_gap_m']:.2f} mm")
print("== context (no clause): the row limits of the kept strip in the z range of the te_95 lobe (STUDY.md B1: 90 % energy 93.9-98.6 m, peak 95.3-95.4 m)")
for n in (40, 50):
    d = json.loads((HERE / f"g1_n{n}.json").read_text())
    iv = [r for r in d["row_limits"]["per_interval"] if 95.0 <= 0.5 * (r["s_from_m"] + r["s_to_m"]) <= 98.6]
    print(f"  N{n}: " + ", ".join(f"{r['s_from_m']:.2f}-{r['s_to_m']:.2f}: {r['limit_m']:.4f}" for r in iv))
