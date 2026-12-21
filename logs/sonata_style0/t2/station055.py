"""sonata-style0-adoption T2 section 3 (README): station 0.55 (Q4) and its mass (Q3), reported, not decided.  Reads products only; run: scripts/aeroenv.sh python logs/sonata_style0/t2/station055.py"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_gate as G  # noqa: E402
import sonata_style0_t2 as S  # noqa: E402

T2 = REPO / "logs/sonata_style0/t2"
new = json.loads((T2 / "products/sonata_style0_base_r1.json").read_text())
t84 = json.loads((REPO / "logs/l5_twoway/t84/sonata_style0_table.json").read_text())
old = json.loads((REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json").read_text())
i = new["eta"].index(0.55)
names = ["K11", "K22", "K33(EA)", "K44(EI_edge)", "K55(EI_flap)", "K66(GJ)"]


def vals(t):
    return [t["K"][i][j][j] for j in range(6)] + [t["M"][i][0][0]]


n, o, s = vals(new), vals(old), vals(t84)
print("station 0.55: notes[1] T2", new["notes"][1][-6:], "| T84", t84["notes"][1][-6:], "| style-2 A04", old["notes"][1][-8:])
print(f"{'quantity':14s} {'T2 r1 direct s0':>16s} {'T84 stored s0':>16s} {'A04 interp s2':>16s} {'T2/T84-1':>10s} {'T2/A04':>8s}")
for q, a, b, c in zip([*names, "M11"], n, s, o, strict=True):
    print(f"{q:14s} {a:16.8e} {b:16.8e} {c:16.8e} {a / b - 1:10.2e} {a / c:8.4f}")
# D arithmetic: what a linear interpolation of the style-0 stations 0.50 and 0.555 would give at 0.55 (label D, no run)
d = S.load_station_dir(T2 / "base/r1", [0.5, 0.55, 0.555])
w = (0.55 - 0.5) / (0.555 - 0.5)
K = (1 - w) * d[0.5][0] + w * d[0.555][0]
M = (1 - w) * d[0.5][1] + w * d[0.555][1]
print(f"\nD: interpolation of style-0 0.50 and 0.555 at 0.55 (w = {w:.4f}) / direct station: ", " ".join(f"{q} {K[j, j] / d[0.55][0][j, j]:.4f}" for j, q in enumerate(names)), f"M11 {M[0, 0] / d[0.55][1][0, 0]:.4f}")
print("   max|K_interp - K_direct| / max|K_direct| = %.3e, M %.3e" % (S.rel(K, d[0.55][0]), S.rel(M, d[0.55][1])))
y = G.load_yaml(REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")
ref = float(G.yaml_mass(y, [0.55])[0])
print(f"\nmass at 0.55: M11 {n[6]:.4f} kg/m, yaml inertia_matrix mass {ref:.4f} -> {n[6] / ref - 1:+.4%} (T84 stored: {s[6] / ref - 1:+.4%}); A04 (interpolated style 2): {o[6] / ref - 1:+.4%}")
r = json.loads((T2 / "step2_report_r1.json").read_text())
for k in ("mass_gate", "mass_gate_old"):
    m = r[k]
    j = int(np.argmax(np.abs(m["rel"])))
    print(f"{k}: n {m['n']} mean|rel| {m['mean_abs_rel']:.4%} worst station {m['etas'][j]} {m['rel'][j]:+.4%} (L3 mean rule 5 %: {'met' if m['mean_abs_rel'] <= 0.05 else 'NOT met'}; per-station clause <= 5 %: {'met' if m['max_abs_rel'] <= 0.05 else 'NOT met'})")

# --- the neighbourhood of 0.55 (added after the first run of this script showed the D interpolation 2x off the direct station): style 0 r1 and style 2 (A01 / A02), station files
print("\nneighbourhood (station files; style 2 = A01 / A02 `sonata`, `sonata_extra`; yaml mass = inertia_matrix mass, linear in the grid):")
etas = [0.4, 0.45, 0.5, 0.55, 0.555, 0.6, 0.65]
d0 = S.load_station_dir(T2 / "base/r1", etas)
d2 = S.load_station_dir(REPO / "logs/l3v2/p7n71/sonata", [e for e in etas if e not in (0.55, 0.555)])
d2.update(S.load_station_dir(REPO / "logs/l3v2/p7n71/sonata_extra", [0.555]))
print(f"{'eta':6s} {'yaml mass':>10s} | {'s0 M11':>9s} {'M/yaml-1':>9s} {'K11':>10s} {'K22':>10s} {'EA':>10s} {'EI_edge':>10s} {'EI_flap':>10s} {'GJ':>10s} | {'s2 M11':>9s} {'M/yaml-1':>9s} {'s2 K11':>10s} {'s2 GJ':>10s}")
for e in etas:
    ym = float(G.yaml_mass(y, [e])[0])
    k, m = d0[e]
    row = f"{e:<6g} {ym:10.3f} | {m[0, 0]:9.3f} {m[0, 0] / ym - 1:+9.4f} " + " ".join(f"{k[j, j]:10.3e}" for j in range(6)) + " | "
    if e in d2:
        k2, m2 = d2[e]
        row += f"{m2[0, 0]:9.3f} {m2[0, 0] / ym - 1:+9.4f} {k2[0, 0]:10.3e} {k2[5, 5]:10.3e}"
    print(row)
