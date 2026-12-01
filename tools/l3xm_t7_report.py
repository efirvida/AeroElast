"""Mesh-convergence table of the shell on one blade (odd/tasks/l3-cross-model-multiblade.md, T7, S4; criterion C2 of L9).

    scripts/aeroenv.sh python tools/l3xm_t7_report.py [--blade iea22] [--ns 15 20 30]

Reads, per N, the result files of the l3xm shell tools under ``logs/l3xm/<blade>/N<N>/`` (``mesh_quality``, ``mass``, ``modal_shell``, ``s2_shell``,
``s1_shell``, ``s7_shell``) and writes ``logs/l3xm/<blade>/convergence/{result.json,table.md}``: every quantity per N, the signed % change between
consecutive N, and the C2 verdict.  C2 (user L9): every shell quantity changes < 1 % between N20 and N30; modal quantities (parked / rated 1F 1E 2F 2E)
between N15 and N20 (N20 -> N30 is also shown for them when N30 exists).  The band is never widened; a quantity above it is reported as failing.

S-1 channels are the band means of shell/deck - 1 (``mean_signed_rel`` of the test's ``mid_errors``): the deck is fixed, so the change of
(1 + mean_signed_rel) between two N is the relative change of the shell's deck-weighted band mean.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import l3xm_blade as B

C2_LIMIT_PCT = 1.0
FAMILIES = ("1F", "1E", "2F", "2E")
S1_CHANNELS = (("edgewise_ei", "EI_edge"), ("flapwise_ei", "EI_flap"), ("gj", "GJ"), ("ea", "EA"), ("mass", "mass/length"))


def _load(run, channel):
    path = run.dir(channel) / "result.json"
    return json.loads(path.read_text()) if path.exists() else None


def collect(cfg, n, root):
    """``{quantity: (value, kind)}`` of one N (kind: 'modal' or 'static'), plus the mesh facts."""
    run = B.Run(cfg, n, root)
    q, facts = {}, {}
    mq = _load(run, "mesh_quality")
    if mq:
        facts = {"nodes": mq["nodes"], "elements": mq["n_elements"], "quad": mq["elements"]["quad_S8R"], "tri": mq["elements"]["tri_S6"],
                 "ar_max": mq["aspect_ratio"]["max"], "min_angle": mq["min_corner_angle_deg"], "max_quad_angle": mq["max_quad_corner_angle_deg"],
                 "gate": mq["gate_recomputed"]["passed"], "mesh": mq["mesh"]}
    ms = _load(run, "modal_shell")
    if ms:
        q["shell mass [kg]"] = (ms["mass_kg"], "static")
        for case in ("parked", "rated"):
            c = ms["cases"].get(case)
            for fam in FAMILIES:
                if c and c["families"].get(fam) is not None:
                    q[f"{case} {fam} [Hz]"] = (c["families"][fam], "modal")
    s2 = _load(run, "s2_shell")
    if s2:
        for lc, rec in s2["cases"].items():
            q[f"S-2 {lc} tip u{'xy'[rec['comp']]} [m]"] = (rec["test"]["ring"][rec["comp"]], "static")
    s1 = _load(run, "s1_shell")
    if s1:
        for ref in ("principal", "load_case"):
            for key, label in S1_CHANNELS:
                if ref == "load_case" and key in ("ea", "mass"):
                    continue  # identical to the principal channel
                q[f"S-1 {label} band mean shell/deck-1 [{ref}]"] = (s1["mid_errors"][ref][key]["mean_signed_rel"], "s1")
    s7 = _load(run, "s7_shell")
    if s7:
        q["S-7 ratio shell/deck"] = (s7["ratio_shell_over_beam"], "static")
    return q, facts


def change_pct(kind, a, b):
    """Signed % change from ``a`` (coarser N) to ``b`` (finer N); S-1 values are signed deck-relative errors, compared as (1 + s)."""
    if a is None or b is None:
        return None
    if kind == "s1":
        a, b = 1.0 + a, 1.0 + b
    return 100.0 * (b / a - 1.0)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--blade", choices=B.BLADES, default="iea22")
    ap.add_argument("--ns", type=int, nargs="+", default=[15, 20, 30])
    ap.add_argument("--out-root", default=None)
    a = ap.parse_args(argv)
    cfg = B.get_blade(a.blade)
    root = None if a.out_root is None else Path(a.out_root)
    ns = sorted(a.ns)
    data = {n: collect(cfg, n, root) for n in ns}
    names = []
    for n in ns:
        for k in data[n][0]:
            if k not in names:
                names.append(k)
    rows = []
    for k in names:
        vals = {n: data[n][0].get(k, (None, None))[0] for n in ns}
        kind = next(data[n][0][k][1] for n in ns if k in data[n][0])
        ch = {f"N{na}->N{nb}": change_pct(kind, vals[na], vals[nb]) for na, nb in zip(ns[:-1], ns[1:], strict=True)}
        # C2: modal quantities N15 -> N20, the others N20 -> N30
        key_c2 = "N15->N20" if kind == "modal" else "N20->N30"
        c = ch.get(key_c2)
        rows.append({"quantity": k, "kind": kind, "values": {f"N{n}": v for n, v in vals.items()}, "change_pct": ch, "c2_pair": key_c2,
                     "c2_change_pct": c, "c2_pass": None if c is None else bool(abs(c) < C2_LIMIT_PCT)})
    out = (B.DEFAULT_OUT_ROOT if root is None else root) / a.blade / "convergence"
    out.mkdir(parents=True, exist_ok=True)
    facts = {f"N{n}": data[n][1] for n in ns}
    (out / "result.json").write_text(json.dumps({"blade": a.blade, "ns": ns, "c2_limit_pct": C2_LIMIT_PCT, "mesh": facts, "rows": rows}, indent=1) + "\n")
    pairs = [f"N{na}->N{nb} [%]" for na, nb in zip(ns[:-1], ns[1:], strict=True)]
    lines = [f"# {cfg.label}: shell mesh convergence (C2: < {C2_LIMIT_PCT} % N20->N30, modal N15->N20)", "",
             "| N | nodes | elements (S8R / S6) | max AR | min angle | max quad angle | gate | mesh |", "|---|---|---|---|---|---|---|---|"]
    for n in ns:
        f = data[n][1]
        lines.append(f"| {n} | {f.get('nodes', '-')} | {f.get('quad', '-')} / {f.get('tri', '-')} | " + (f"{f['ar_max']:.2f} | {f['min_angle']:.1f} | {f['max_quad_angle']:.1f} | {'pass' if f['gate'] else 'FAIL'}" if f else "- | - | - | -") + f" | {f.get('mesh', '-')} |")
    lines += ["", "| quantity | " + " | ".join(f"N{n}" for n in ns) + " | " + " | ".join(pairs) + " | C2 pair | C2 |", "|" + "---|" * (len(ns) + len(pairs) + 3)]
    for r in rows:
        vals = " | ".join("-" if v is None else f"{v:.6g}" for v in r["values"].values())
        chs = " | ".join("-" if v is None else f"{v:+.3f}" for v in r["change_pct"].values())
        lines.append(f"| {r['quantity']} | {vals} | {chs} | {r['c2_pair']} | {'-' if r['c2_pass'] is None else ('pass' if r['c2_pass'] else 'FAIL')} |")
    if cfg.bd_static_nominal and cfg.s2_factors:  # shell tip deflection vs the BD deck response scaled to the same load (deck linear in the load, T7)
        lines += ["", "S-2 shell vs BD deck at the scaled loads (deck = bd_static_nominal x s2_factors; positive = shell deflects more):", "",
                  "| LC | load factor | BD deck [m] | " + " | ".join(f"shell N{n} vs BD [%]" for n in ns) + " |", "|" + "---|" * (len(ns) + 3)]
        for lc in B.LCS:
            bd = cfg.bd_static_nominal[lc] * cfg.s2_factors[lc]
            cells = []
            for n in ns:
                v = next((r["values"][f"N{n}"] for r in rows if r["quantity"].startswith(f"S-2 {lc} ")), None)
                cells.append("-" if v is None else f"{100.0 * (v / bd - 1.0):+.2f}")
            lines.append(f"| {lc} | {cfg.s2_factors[lc]:.6f} | {bd:+.4f} | " + " | ".join(cells) + " |")
    (out / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
