"""T16 item 3 table: python3 t16_prod_table.py.  Production path (prod_<E|A>_<off|0.001>.json, no script override) against the script variants of L41
(variant_<E|A>_V0 = option off, variant_<E|A>_V1b = 1 mm floor): same quantities, relative differences, and the price against the option off."""
import json
from pathlib import Path

d = Path(__file__).resolve().parent


def get(f):
    j = json.loads((d / f).read_text())
    nm, fm = j["newmark"], j["first_modes"]
    ext = nm.get("true_mass_extended") or {}
    return {"nodes/elements": f"{j['nodes']} / {j['elements']}", "mass kg": j["mass_total_kg_abs_rowsum_x"], "negative eigenvalues": j["inertia_A"]["negative"],
            "lowest eig (omega^2)": min(j.get("negative_eigenvalues") or [j["eigenvalues_nearest_zero"][0]]),
            "growth true 150 /s": nm["true_mass"]["growth_rate_per_s_last_third"], "growth true 1000 /s": ext.get("growth_rate_per_s_last_third"),
            "growth m_diag /s": nm["production_m_diag"]["growth_rate_per_s_last_third"], "f flap Hz": fm["flap"]["freq_hz"], "f edge Hz": fm["edge"]["freq_hz"],
            "f torsion Hz": fm["torsion"]["freq_hz"], "web elements changed": (j["variant_facts"].get("web_floor_report") or {}).get("n_changed", j["variant_facts"].get("n_web_elements_changed", 0)),
            "describe": j["describe"][j["describe"].index("skin_reference"):]}


for cfg in "EA":
    print(f"\n### {cfg}")
    cols = {"prod off": f"prod_{cfg}_off.json", "L41 V0": f"variant_{cfg}_V0.json", "prod 1 mm": f"prod_{cfg}_0.001.json", "L41 V1b": f"variant_{cfg}_V1b.json"}
    data = {k: get(v) for k, v in cols.items() if (d / v).exists()}
    print("| quantity | " + " | ".join(data) + " | prod off vs V0 (rel) | prod 1 mm vs V1b (rel) | price: 1 mm vs off, prod (%) |")
    print("|---|" + "---|" * (len(data) + 3))
    for q in next(iter(data.values())):
        vals = [data[k][q] for k in data]
        def rel(a, b):
            if isinstance(a, (int, float)) and isinstance(b, (int, float)) and b != 0:
                return f"{(a - b) / abs(b):+.2e}"
            return "same" if a == b else "DIFF"
        r1 = rel(data["prod off"][q], data["L41 V0"][q]) if "prod off" in data and "L41 V0" in data else "n/a"
        r2 = rel(data["prod 1 mm"][q], data["L41 V1b"][q]) if "prod 1 mm" in data and "L41 V1b" in data else "n/a"
        pr = f"{100 * (data['prod 1 mm'][q] / data['prod off'][q] - 1):+.4f}" if q in ("mass kg", "f flap Hz", "f edge Hz", "f torsion Hz") and "prod off" in data and "prod 1 mm" in data else ""
        print(f"| {q} | " + " | ".join(f"{v:.8g}" if isinstance(v, float) else str(v) for v in vals) + f" | {r1} | {r2} | {pr} |")
