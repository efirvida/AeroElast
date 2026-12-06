"""L5 two-way T10: tables of ``tools/l5tw_t10_run.py`` (and ``l5tw_t10_probe.py``) JSONs; pure post-processing, no ``aeroelast`` import.

    python3 tools/l5tw_t10_report.py <run.json> <out_dir> [--probe <probe.json>]

All numbers are per unit load (aero increment over the centrifugal state divided by the load factor), twist in deg at r/R 0.6 / 0.8 / 0.95 by the
production strip read, tip flap / edge in m.  "gap" = ccx - shell (absolute) and ccx / shell - 1 (tip displacements, relative).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t10_core as K  # noqa: E402

F = K.FRACTIONS


def _tw(rd: dict) -> dict:
    return {float(k): v for k, v in rd["twist"].items()}


def norm(rd: dict) -> dict:
    """Reading with float keys in ``twist`` (JSON has strings)."""
    return {"tip_flap": rd["tip_flap"], "tip_edge": rd["tip_edge"], "twist": _tw(rd)}


def gap(a: dict, b: dict) -> dict:
    """``a`` against reference ``b``: absolute differences, relative tip flap / edge."""
    d = K.reading_diff(norm(a), norm(b))
    d["tip_flap_rel"] = K.rel_gap(a["tip_flap"], b["tip_flap"])
    d["tip_edge_rel"] = K.rel_gap(a["tip_edge"], b["tip_edge"])
    return d


def _pct(v):
    return "n/a" if v is None else f"{100 * v:+.2f} %"


def gap_line(label: str, g: dict) -> str:
    return (f"| {label} | {_pct(g['tip_flap_rel'])} | {_pct(g['tip_edge_rel'])} | " + " | ".join(f"{g['twist'][f]:+.3f}" for f in F) + " |")


GAP_HEAD = ["| comparison | tip flap | tip edge | tw 0.6 [deg] | tw 0.8 | tw 0.95 |", "|---|---|---|---|---|---|"]


def linear_gaps(doc: dict) -> dict:
    """ccx linear against the shell linear of the same run: {case: {ref: gap}}; rotating cases against K+K_G+K_SP (production) and K+K_G (the
    CalculiX perturbation step carries no spin softening, see the run docstring)."""
    out = {}
    for name, cs in doc["cases"].items():
        if cs["kind"] != "lin" or name not in doc.get("ccx", {}) or cs["variant"] == "uni":
            continue
        ccx = doc["ccx"][name].get("1")
        if ccx is None:
            continue
        st, ch = cs["state"], cs["channel"]
        refs = {"parked": ["parked"], "rot": ["rot", "rot_noksp"]}[st]
        out[name] = {r: gap(ccx, doc["shell_lin"][r][ch]) for r in refs if r in doc.get("shell_lin", {})}
    return out


def nl_attempts(doc: dict) -> dict:
    """Status of every NLGEOM case on the composite model: last increment reached, wall time, first / worst Newton corrections."""
    out = {}
    for name, cs in doc["cases"].items():
        if cs["kind"] != "nl" or cs["variant"] == "uni":
            continue
        news = cs.get("newton", [])
        out[name] = {"rc": cs.get("rc"), "wall_s": cs.get("wall_s"), "sta": cs.get("sta"), "converged": name in doc.get("ccx", {}),
                     "first_correction_m": news[0]["max_correction"] if news else None, "first_node": news[0]["node"] if news else None,
                     "diverged_events": sum(1 for n in news if n["verdict"] == "divergence"), "iterations_logged": len(news)}
    return out


def bd_effect(doc: dict, state: str, ch: str, lam: float = 1.0, lin: float = 0.01) -> dict | None:
    """BeamDyn nl - lin per unit load (scale ``lam`` minus scale ``lin``)."""
    b = doc.get("bd", {}).get(state, {}).get(ch)
    if not b or f"{lam:g}" not in b or f"{lin:g}" not in b:
        return None
    return K.reading_diff(norm(b[f"{lam:g}"]), norm(b[f"{lin:g}"]))


def proxy_effect(doc: dict, ch: str, lam: float = 1.0) -> dict | None:
    """Uniform-thickness proxy: ccx NLGEOM at ``lam`` minus ccx linear (per unit load), beside BeamDyn's parked nl - lin of the same channel."""
    lin = doc.get("ccx", {}).get(f"uni_parked_lin_{ch}", {}).get("1")
    nl = doc.get("ccx", {}).get(f"uni_parked_nl_{ch}", {}).get(f"{lam:g}")
    if lin is None or nl is None:
        return None
    bd = bd_effect(doc, "parked", ch, lam)
    out = {"ccx_nl_minus_lin": K.reading_diff(norm(nl), norm(lin)), "bd_nl_minus_lin": bd, "ccx_lin": norm(lin), "ccx_nl": norm(nl)}
    if bd:
        bdp = doc["bd"]["parked"][ch]
        out["ratio_ccx_over_bd"] = K.nl_minus_lin_gap(norm(nl), norm(lin), norm(bdp[f"{lam:g}"]), norm(bdp["0.01"]))["ratio"]
    return out


def tables(doc: dict, probe: dict | None = None) -> str:
    L = [f"# L5 T10 tables (N{doc['N']}; per unit load; twist deg at r/R 0.6 / 0.8 / 0.95)", "", f"mesh: {doc['mesh']}", f"ccx: {doc['ccx_bin']}, job {doc.get('jobid')}", ""]
    L += ["## 1. ccx linear vs shell linear (same mesh, layup, clamp, load)", ""]
    for name, refs in linear_gaps(doc).items():
        cs = doc["cases"][name]
        L += [f"### {name} (lam {cs['labels'][-1]:g})", "", *GAP_HEAD]
        for r, g in refs.items():
            L.append(gap_line(f"ccx - shell[{r}]", g))
        L.append("")
    L += ["## 2. values per source (parked / rot, channel a and full)", "", *K.TABLE_HEAD]
    for st in ("parked", "rot", "rot_noksp"):
        for ch in ("a", "full"):
            sl = doc.get("shell_lin", {}).get(st, {}).get(ch)
            if sl:
                L.append(K.reading_row(f"shell lin {st}/{ch}", norm(sl)))
            cc = doc.get("ccx", {}).get(f"s8r_ps_{st}_lin_{ch}", {}).get("1")
            if cc:
                L.append(K.reading_row(f"ccx S8R lin {st}/{ch}", norm(cc)))
            for s in ("0.01", "1"):
                bd = doc.get("bd", {}).get(st, {}).get(ch, {}).get(s) if st != "rot_noksp" else None
                if bd:
                    L.append(K.reading_row(f"BeamDyn {st}/{ch} x{s}", norm(bd)))
    L += ["", "## 3. element / constitutive-law study (parked linear, N8)", "", *GAP_HEAD]
    for name, cs in doc["cases"].items():
        if cs["state"] == "parked" and cs["kind"] == "lin" and cs["variant"] in ("s8r_ps", "s8r_3d", "s4_ps") and name in doc.get("ccx", {}):
            L.append(gap_line(f"{cs['variant']} / {cs['channel']} vs shell", gap(doc["ccx"][name]["1"], doc["shell_lin"]["parked"][cs["channel"]])))
    L += ["", "## 4. NLGEOM on the composite model", ""]
    for name, a in nl_attempts(doc).items():
        s = a["sta"] or {}
        L.append(f"- {name}: converged={a['converged']} rc={a['rc']} wall {(a['wall_s'] or 0):.0f} s; last increment {s.get('last')}, iterations {s.get('total_iterations')}; "
                 f"first Newton correction {a['first_correction_m']} m at node {a['first_node']}; divergence events {a['diverged_events']}")
    if probe:
        L += ["", "### probes (first step, load factor 0.0025 of rated at the first increment)", "", "| variant | binary | first max correction [m] | node | its logged | verdicts |", "|---|---|---|---|---|---|"]
        for k, v in probe.items():
            h = v["history"]
            L.append(f"| {k} | {Path(v['binary']).name} | {h[0]['max_correction']:.3e} | {h[0]['node']} | {len(h)} | " + ", ".join(sorted({x['verdict'] for x in h if x['verdict']})) + " |"
                     if h else f"| {k} | {Path(v['binary']).name} | - | - | 0 | rc {v['rc']} |")
    L += ["", "## 5. BeamDyn nl - lin (scale 1 minus 0.01), per unit load", "", *K.TABLE_HEAD]
    for st in ("parked", "rot"):
        for ch in ("a", "full"):
            e = bd_effect(doc, st, ch)
            if e:
                L.append(K.reading_row(f"BeamDyn {st}/{ch}", e))
    if doc.get("proxy"):
        p = doc["proxy"]
        L += ["", "## 6. proxy: uniform-thickness isotropic shell blade (parked), E scaled to the composite linear tip flap", "",
              f"t {p['thickness_m']} m, E {p['E_Pa']:.4e} Pa (E0 {p['E0_Pa']:.1e}: tip flap {p['tip_flap_E0']:.3f} m, target {p['tip_flap_target']:.3f} m)", "", *K.TABLE_HEAD]
        for ch in ("a", "full"):
            for lam in doc["lams"]:
                e = proxy_effect(doc, ch, lam)
                if e:
                    L.append(K.reading_row(f"ccx uni nl - lin {ch} lam {lam:g}", e["ccx_nl_minus_lin"]))
                    if lam == 1.0 and e["bd_nl_minus_lin"]:
                        L.append(K.reading_row(f"BeamDyn nl - lin {ch}", e["bd_nl_minus_lin"]))
    return "\n".join(L) + "\n"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    probe = None
    if "--probe" in argv:
        k = argv.index("--probe")
        probe = json.loads(Path(argv[k + 1]).read_text())
        argv = argv[:k] + argv[k + 2:]
    if len(argv) != 2:
        raise SystemExit(__doc__)
    doc = json.loads(Path(argv[0]).read_text())
    out = Path(argv[1])
    out.mkdir(parents=True, exist_ok=True)
    summ = {"linear_gaps": linear_gaps(doc), "nl_attempts": nl_attempts(doc), "bd_effect": {f"{s}/{c}": bd_effect(doc, s, c) for s in ("parked", "rot") for c in ("a", "full")},
            "proxy": doc.get("proxy"), "proxy_effect": {f"{c}/{lam:g}": proxy_effect(doc, c, lam) for c in ("a", "full") for lam in doc.get("lams", [])}}
    (out / "summary.json").write_text(json.dumps(summ, indent=1, default=str) + "\n")
    (out / "tables.md").write_text(tables(doc, probe))
    print(f"wrote {out / 'summary.json'} and {out / 'tables.md'}")


if __name__ == "__main__":
    main()
