"""T16 sweep table: python3 t16_sweep_table.py  (numpy-free).  Reads variant_{E,A}_{V0,V1d,V1e,V1f,V1g,V1b,V1c}.json."""
import json
from pathlib import Path

d = Path(__file__).resolve().parent
names = {"V0": "0 (yaml)", "V1d": "0.5", "V1e": "0.6", "V1f": "0.75", "V1g": "0.9", "V1h": "0.65", "V1i": "0.7", "V1j": "0.85", "V1b": "1", "V1c": "2"}
print("| cfg | floor mm | web elements changed | neg. count | negative eigenvalues / lowest positive (omega^2) | growth true mass /s (150 st) | 1000 st | growth m_diag /s | mass kg (d%) | f flap / edge / torsion Hz (d% each) |")
print("|---|---|---|---|---|---|---|---|---|---|")
for cfg in "EA":
    base = json.loads((d / f"variant_{cfg}_V0.json").read_text())
    for v in ("V0", "V1d", "V1e", "V1h", "V1i", "V1f", "V1j", "V1g", "V1b", "V1c"):
        p = d / f"variant_{cfg}_{v}.json"
        if not p.exists():
            continue
        j = json.loads(p.read_text())
        nm = j.get("newmark", {})
        tm, pm, ex = nm.get("true_mass"), nm.get("production_m_diag"), nm.get("true_mass_extended")
        neg = j.get("negative_eigenvalues") or []
        low = ", ".join(f"{x:.4g}" for x in neg) if neg else f"+{j['eigenvalues_nearest_zero'][0]:.5g}"
        fm, bm = j.get("first_modes", {}), base.get("first_modes", {})
        fr = " / ".join(f"{fm[k]['freq_hz']:.4f} ({100 * (fm[k]['freq_hz'] / bm[k]['freq_hz'] - 1):+.3f})" if k in fm and k in bm else "n/a" for k in ("flap", "edge", "torsion"))
        m = j["mass_total_kg_abs_rowsum_x"]
        g = lambda r: "n/a" if not r else f"{r['growth_rate_per_s_last_third']:+.3g} ({'stable' if r['stable'] else 'UNSTABLE, ' + str(r['steps_done']) + ' st'})"  # noqa: E731
        print(f"| {cfg} | {names[v]} | {j['variant_facts'].get('n_web_elements_changed', 0)} | {j['inertia_A']['negative']} | {low} | {g(tm)} | {g(ex) if ex else '-'} | {g(pm)} | {m:.3f} ({100 * (m / base['mass_total_kg_abs_rowsum_x'] - 1):+.4f}) | {fr} |")
