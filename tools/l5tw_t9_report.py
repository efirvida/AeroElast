"""L5 two-way T9: markdown tables from the JSONs of ``tools/l5tw_t9_run.py`` (pure post-processing, no ``aeroelast`` import).

    python3 tools/l5tw_t9_report.py <out_dir> <items12.json> [<item3.json>] [<item4.json>]      # writes <out_dir>/tables.md

Twist in deg at r/R 0.6 / 0.8 / 0.95 (production strip read), tip flap / edge in m, all of the channel-a aero increment; item 3 is per unit load.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t9_core as C9  # noqa: E402

Q = ("0.6", "0.8", "0.95")


def resp_row(name: str, r: dict, ref: dict | None = None) -> str:
    cells = [f"{r['tip_flap_y_m']:.4f}", f"{r['tip_edge_x_m']:.4f}"] + [f"{r['twist_deg'][q]:+.4f}" for q in Q]
    if ref is not None:
        cells += [f"{r['tip_flap_y_m'] / ref['tip_flap_y_m'] - 1:+.2e}"] + [f"{r['twist_deg'][q] - ref['twist_deg'][q]:+.4f}" for q in Q]
    return f"| {name} | " + " | ".join(cells) + " |"


def resp_table(rows: dict[str, dict], ref_name: str) -> list[str]:
    ref = rows[ref_name]
    head = ["| operator | tip flap | tip edge | tw 0.6 | tw 0.8 | tw 0.95 | flap rel | d tw 0.6 | d tw 0.8 | d tw 0.95 |", "|---|---|---|---|---|---|---|---|---|---|"]
    return head + [resp_row(k, v, ref) for k, v in rows.items()]


def diff_line(name: str, d: dict) -> str:
    return f"| {name} | {d['frob']:.3e} | {d['inf']:.3e} | {d['max_entry']:.3e} | {d['nnz_diff']} |"


def build(docs: list[dict]) -> str:
    out: list[str] = []
    for doc in docs:
        out.append(f"## mesh: {doc['mesh']}\n")
        if "item1" in doc:
            i1 = doc["item1"]
            out += ["### item 1 (parked): K_T(0) vs K", "", "| diff | frob | inf | max entry | nnz > 1e-12 max |", "|---|---|---|---|---|", diff_line("K_T(0) - K, free DOFs", i1["diff_free"]),
                    "", f"elements {i1['elements']['n_nodes_per_element']}; energy share of |dK|_F^2 {i1['diff_energy_share']}", ""]
            out += resp_table({"K (assemble_k)": i1["response_K"], "K_T(0) (assemble_kt)": i1["response_KT0"]}, "K (assemble_k)") + [""]
        if "item2" in doc and "operator_diff_vs_P" in doc["item2"]:
            i2 = doc["item2"]
            out += ["### item 2 (rot): operators vs P = K + K_G + K_SP", "", "| operator - P | frob | inf | max entry | nnz |", "|---|---|---|---|---|"]
            out += [diff_line(k, v) for k, v in i2["operator_diff_vs_P"].items()] + [""]
            out += ["| K_G / K_T - K vs K_G(prod) | frob | inf | max entry | nnz |", "|---|---|---|---|---|"] + [diff_line(k, v) for k, v in i2["Kg_diff_vs_prod"].items()] + [""]
            out += [f"state: {json.dumps(i2['state'])}", ""]
            if "response" in i2:
                out += resp_table(i2["response"], "P_prod_K+KG+KSP") + [""]
        if "item3" in doc:
            for state, ds in doc["item3"].items():
                if "nl" not in ds:
                    continue
                out += [f"### item 3 ({state}): per unit load", "", "| case | its | rel res | tip flap | tw 0.6 | tw 0.8 | tw 0.95 |", "|---|---|---|---|---|---|---|"]
                for name in ("lin_prod", "lin_tangent_at_ref_state"):
                    r = ds[name]
                    out.append(f"| {name} | | | {r['tip_flap_y_m']:.4f} | " + " | ".join(f"{r['twist_deg'][q]:+.4f}" for q in Q) + " |")
                for r in ds["nl"]:
                    if not r["converged"]:
                        out.append(f"| lam {r['lam']:g} {r['tol']} | {r['iterations']} | NOT CONVERGED | | | | |")
                        continue
                    p = r["per_unit"]
                    out.append(f"| lam {r['lam']:g} {r['tol']} | {r['iterations']} | {r['rel_residual']:.1e} | {p['tip_flap_y_m']:.4f} | " + " | ".join(f"{p['twist_deg'][q]:+.4f}" for q in Q) + " |")
                low = [r for r in ds["nl"] if r["tol"] == "tight" and r["converged"] and r["lam"] <= 0.01]
                if len(low) >= 2:
                    ref = ds["lin_tangent_at_ref_state"]["twist_deg"]
                    fits = {q: C9.fit_offset_slope([r["lam"] for r in low], [r["per_unit"]["twist_deg"][q] for r in low]) for q in Q}
                    out += ["", f"fit y = y0 + s lam over the tight points lam <= 0.01 ({len(low)} points), y0 - tangent-at-reference-state in brackets: "
                            + "; ".join(f"tw {q}: y0 {f['y0']:+.4f} ({f['y0'] - ref[q]:+.4f}), s {f['slope']:+.2f}" for q, f in fits.items())]
                if "fit_tight" in ds:
                    out += ["", "fit y = y0 + s lam over the tight points: " + "; ".join(f"{k}: y0 {v['y0']:+.4f}, s {v['slope']:+.3f}, resid {v['resid']:.1e}" for k, v in ds["fit_tight"].items()), ""]
        if "item4" in doc:
            i4 = doc["item4"]
            out += ["### item 4 (lam 0.05)", "", f"placement: {json.dumps(i4.get('placement'))}", ""]
            if "plain_0.05" in i4:
                out += ["plain Newton 0.04 -> 0.05, free-DOF residual peak per iteration:", "", "| it | rel residual | node | z | in root | loaded | dof | max rot | all-DOF peak node in root |", "|---|---|---|---|---|---|---|---|---|"]
                out += [f"| {p['it']} | {p['rel']:.2e} | {p['node']} | {p['node_z']:.2f} | {p['node_in_root']} | {p['node_is_loaded']} | {p['dof_in_node']} | {p['max_rot_rad']:.3e} | {p['all_dofs_node_in_root']} |" for p in i4["plain_0.05"]["peaks"]] + [""]
            for key in ("line_search_0.05", "small_step"):
                if key in i4:
                    out += [f"{key}: {json.dumps({k: v for k, v in i4[key].items() if k != 'per_unit'})}", ""]
    return "\n".join(out)


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    out_dir = Path(sys.argv[1])
    docs = [json.loads(Path(p).read_text()) for p in sys.argv[2:]]
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "tables.md").write_text(build(docs))
    print(f"written {out_dir / 'tables.md'}")


if __name__ == "__main__":
    main()
