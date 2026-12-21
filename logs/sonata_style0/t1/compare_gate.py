"""sonata-style0-adoption T1: gate comparison of a regenerated SONATA station directory against a stored table and stored station files.  Tolerance and reading rule: README.md section 3
(written before the job).  Run on the login node:

    scripts/aeroenv.sh python logs/sonata_style0/t1/compare_gate.py <name> <style> <new_station_dir> <ref_table.json> <ref_station_dirs,comma> <other_table.json> <out_table.json> <out_report.json>

Builds the 26-station table of <new_station_dir> with the T84 builder (tools/l5tw_t84_gate.build_table), compares K and M with <ref_table.json> per station (max |dX| / max |X_ref|) and every
station file present on both sides, checks the style recorded in status.json, and reports the same metric against <other_table.json> (the other style) as the discrimination check.
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_gate as G  # noqa: E402
import l7n_bd as NB  # noqa: E402
import twist_p1 as tp  # noqa: E402

TOL = 1e-9  # README.md section 3
LOOSE = 1e-6


def rel(a, b):
    """per-station max |a - b| / max |b| of two (n, 6, 6) arrays"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return (np.abs(a - b).reshape(len(a), -1).max(axis=1) / np.abs(b).reshape(len(b), -1).max(axis=1)).tolist()


def worst(etas, r):
    i = int(np.argmax(r))
    return {"max": float(r[i]), "eta": float(etas[i]), "bitwise_zero": bool(max(r) == 0.0)}


def compare_tables(new, ref):
    out = {"eta_equal": new["eta"] == ref["eta"], "interp_equal": new["notes"][1] == ref["notes"][1], "interp_new": new["notes"][1], "interp_ref": ref["notes"][1]}
    if out["eta_equal"]:
        for X in ("K", "M"):
            r = rel(new[X], ref[X])
            out[X] = worst(new["eta"], r)
            out[X + "_per_station"] = dict(zip((f"{e:.3f}" for e in new["eta"]), r, strict=True))
    return out


def compare_files(new_dir, ref_dirs):
    new = NB._station_files(Path(new_dir))
    ref = {}
    for d in ref_dirs:
        ref.update(NB._station_files(Path(d)))
    both = sorted(set(new) & set(ref))
    rows = {}
    for e in both:
        _, kn, mn = tp.parse_blade(new[e])
        _, kr, mr = tp.parse_blade(ref[e])
        rows[f"{e:.6f}"] = {"K": rel(kn, kr)[0], "M": rel(mn, mr)[0]}
    return {"only_new": sorted(set(new) - set(ref)), "only_ref": sorted(set(ref) - set(new)), "compared": len(both), "stations": rows,
            "K_max": max(v["K"] for v in rows.values()) if rows else None, "M_max": max(v["M"] for v in rows.values()) if rows else None}


def main(argv):
    name, style, new_dir, ref_table, ref_dirs, other_table, out_table, out_report = argv
    style = int(style)
    new = G.build_table(Path(new_dir), out_table, label=f"cutoff_style {style} (sonata-style0-adoption T1 gate {name})")
    ref, other = (json.loads(Path(p).read_text()) for p in (ref_table, other_table))
    status = json.loads((Path(new_dir) / "status.json").read_text())
    tab, files = compare_tables(new, ref), compare_files(new_dir, [d for d in ref_dirs.split(",") if d])
    disc = compare_tables(new, other)
    failed = {k: v for k, v in status["status"].items() if v.startswith("FAILED")}
    expected_failed = ["0.550000"] if style == 2 else []
    verdict = {
        "table_eta_equal": tab["eta_equal"], "table_interp_equal": tab["interp_equal"],
        "table_K_ok": tab.get("K", {}).get("max", 1.0) <= TOL, "table_M_ok": tab.get("M", {}).get("max", 1.0) <= TOL,
        "files_K_ok": files["K_max"] is not None and files["K_max"] <= TOL, "files_M_ok": files["M_max"] is not None and files["M_max"] <= TOL,
        "style_recorded": status.get("cutoff_style") == style, "failed_stations_as_expected": sorted(failed) == expected_failed,
    }
    verdict["PASS"] = all(verdict.values())
    pieces = [tab.get("K", {}).get("max"), tab.get("M", {}).get("max"), files["K_max"], files["M_max"]]
    worst_all = float("inf") if any(v is None for v in pieces) else max(pieces)  # a missing comparison is never 0
    rep = {"gate": name, "cutoff_style": style, "tolerance": TOL, "new_dir": str(new_dir), "ref_table": ref_table, "ref_station_dirs": ref_dirs, "status_failed": failed,
           "table": tab, "station_files": files, "verdict": verdict, "worst_over_everything": worst_all,
           "reading": "PASS" if verdict["PASS"] else ("NOT REPRODUCED to 1e-9 (determinism weaker than the pre-stated bound; below 1e-6)" if worst_all <= LOOSE and not any(
               not verdict[k] for k in ("table_eta_equal", "table_interp_equal", "style_recorded", "failed_stations_as_expected")) else "FAIL"),
           "discrimination_vs_other_style": {"K": disc.get("K"), "M": disc.get("M"), "other_table": other_table,
                                             "discriminates": bool(disc.get("eta_equal") and max(disc["K"]["max"], disc["M"]["max"]) > 1e-3)}}
    Path(out_report).write_text(json.dumps(rep, indent=1) + "\n")
    print(f"gate {name} style {style}: {rep['reading']}")
    print(" table K", tab.get("K"), "M", tab.get("M"), "interp", tab["interp_new"], "vs", tab["interp_ref"])
    print(" files compared", files["compared"], "K_max", files["K_max"], "M_max", files["M_max"], "only_new", files["only_new"], "only_ref", files["only_ref"])
    print(" verdict", verdict)
    print(" discrimination vs other style: K", disc.get("K"), "M", disc.get("M"), "->", rep["discrimination_vs_other_style"]["discriminates"])
    return 0 if verdict["PASS"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
