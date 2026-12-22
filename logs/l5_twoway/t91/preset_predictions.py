"""T91 pre-set arithmetic. Reads ONLY stored 2026 tables (logs/sonata_style0/t8/recompute.json) and the 2021 default-style
ratios QUOTED from odd/tasks/l3-outboard-section-stiffness.md L16 (typed below). No SONATA number is produced or read.
Run: python3 -I preset_predictions.py <recompute.json>"""
import json, sys
d = json.load(open(sys.argv[1]))
names = d["names"]  # EA, EI_edge, EI_flap, GJ, mass
rat = d["ratios_per_station"]
# L16 (2021 SONATA 0790d49 + ANBA4 8cea675, default style, mesh 400, raw 6x6 diagonals / deck): EA, GJ(K66), flap, edge
L16 = {"0.300": dict(EA=0.990, GJ=0.976, EI_flap=1.0004, EI_edge=0.893),
       "0.400": dict(EA=0.996, GJ=0.972, EI_flap=1.0005, EI_edge=0.945),
       "0.500": dict(EA=1.004, GJ=0.974, EI_flap=1.0002, EI_edge=1.028)}
print("station | quantity | 2026 s0/s2 (R) | 2021 default/deck (Q, L16) | predicted 2021 style-0/deck = product (D)")
for st in ("0.250", "0.400", "0.500", "0.600"):
    for q in ("EA", "EI_flap", "EI_edge", "GJ", "mass"):
        k = names.index(q)
        f = rat[st]["s0/s2"][k]
        c = L16.get(st, {}).get(q)
        print(f"{st} | {q} | {f:.4f} | {'-' if c is None else f'{c:.4f}'} | {'-' if c is None else f'{c*f:.4f}'}")
bm = d["band_means"]["0.25-0.65"]["s0/s2"]
print("band 0.25-0.65 s0/s2 (R):", dict(zip(names, (round(x, 4) for x in bm))))
