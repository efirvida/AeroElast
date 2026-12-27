"""T15v table: python3 summarize_variants.py [variant_*.json ...]  (numpy-free; reads the files written by diag_variant.py)."""
import json
import sys
from pathlib import Path

d = Path(__file__).resolve().parent
files = [Path(p) for p in sys.argv[1:]] or [p for p in sorted(d.glob("variant_*.json")) if not p.stem.endswith("_modes")]
docs = {}
for p in files:
    j = json.loads(p.read_text())
    docs[(p.stem.split("_")[1], "V3" if p.stem.endswith("_v3") else j["variant"])] = j
order = ["V0", "V1a", "V1b", "V1c", "V2a", "V2b"]
for k in list(docs):
    if k[1] == "V3" and ("v3" not in docs[k]):
        del docs[k]
print("| cfg | var | nodes / elements | neg. count (K+K_G+K_SP) | lowest eigenvalue (omega^2) | growth true mass /s | growth production m_diag /s | mass kg (dmass %) | f flap Hz (d%) | f edge Hz (d%) | f torsion Hz (d%) |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for cfg in ("E", "A"):
    base = docs.get((cfg, "V0"))
    for v in order:
        j = docs.get((cfg, v))
        if not j:
            continue
        neg = j.get("negative_eigenvalues", [])
        low = min(neg) if neg else (j["eigenvalues_nearest_zero"][0] if j.get("eigenvalues_nearest_zero") else None)
        nm = j.get("newmark", {})
        def g(key):
            r = nm.get(key)
            if not r:
                return "n/a"
            ext = nm.get("true_mass_extended") if key == "true_mass" else None
            s = f"{r['growth_rate_per_s_last_third']:+.3g} ({'stable' if r['stable'] else 'UNSTABLE'}, {r['steps_done']} st)"
            if ext:
                s += f"; 1000 st: {ext['growth_rate_per_s_last_third']:+.3g} ({'stable' if ext['stable'] else 'UNSTABLE'})"
            return s
        def rel(a, b):
            return f"{100 * (a - b) / b:+.3f}" if base and b else "n/a"
        fm = j.get("first_modes", {})
        bm = base.get("first_modes", {}) if base else {}
        fcol = []
        for k in ("flap", "edge", "torsion"):
            if k in fm:
                idx = [m["omega2"] for m in j["modes_positive"]].index(fm[k]["omega2"])
                fcol.append(f"{fm[k]['freq_hz']:.4f} [#{idx}] ({rel(fm[k]['freq_hz'], bm[k]['freq_hz']) if k in bm else 'n/a'})")
            else:
                fcol.append("n/a")
        mass = j["mass_total_kg_abs_rowsum_x"]
        print(f"| {cfg} | {v} | {j['nodes']} / {j['elements']} | {j['inertia_A']['negative'] if 'inertia_A' in j else 'n/a'} | {low if low is None else f'{low:.5g}'} | {g('true_mass')} | {g('production_m_diag')} | {mass:.3f} ({rel(mass, base['mass_total_kg_abs_rowsum_x']) if base else 'n/a'}) | {' | '.join(fcol)} |")
print()
for (cfg, v), j in sorted(docs.items()):
    for m in j.get("negative_modes", []):
        print(f"{cfg} {v}: omega2 {m['omega2']:.5g} top node {m['top_node']} ({m['top_node_surface']}, z {m['top_node_z']:.3f}) share {m['top_node_share']:.3f}; rotation {m['rotation_fraction']:.4f}; web-only {m['share_web_only_nodes']:.3f}, web free end {m['share_web_free_end_nodes']:.3f}, skin {m['share_skin_nodes']:.3f}, cap {m['share_cap_ring']:.3f}; z90 {m['z_support_90_min_max'][0]:.3f}..{m['z_support_90_min_max'][1]:.3f}")
for (cfg, v), j in sorted(docs.items()):
    if "v3" in j:
        for lab, r in j["v3"].items():
            print(f"V3 {cfg}: {lab}: negative {r['inertia']['negative']}, lowest {r['lowest']:.5g}, negatives {r.get('negative_eigenvalues', [])}")
