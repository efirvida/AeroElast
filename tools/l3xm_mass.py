"""Blade mass of every model of the cross-model table, for any configured blade (odd/tasks/l3-cross-model-multiblade.md, T6, S2/S3).

    scripts/aeroenv.sh python tools/l3xm_mass.py [--blade iea15 --chord-divisions 20] [--no-shell]

Rows: shell (x-x translation block of the assembled M on the chord-scaled N mesh, as the V-05 test reads it), BD deck (integral of M11 over the
reference-axis arc length, V-05), BD with SONATA variants (read from ``bd_prep/mass.json`` when ``l3xm_t2_run.py prep`` has run), ElastoDyn (integral of
BMassDen of the blade file over the blade length) and the blade's other official source (``xlsx_mass_kg``, printed cross-check only), each with its signed %
vs the BD deck.  Writes ``logs/l3xm/<blade>/N<N>/mass/result.json`` and ``table.md`` (every number read from the computed rows).
"""

from __future__ import annotations

import argparse
import json
import os

import l3xm_blade as B
import l3xm_t1_ed_eb_check as ed
import l3xm_t2_run as t2
import l3xm_t3_common as C
import l3xm_t3_shell as shell


def pct(a, b):
    return None if a is None or b is None else 100.0 * (a / b - 1.0)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--no-shell", action="store_true", help="skip the mesh and the assembled shell mass")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    rows, notes = {}, {}
    ident = None
    if a.no_shell:
        notes["shell"] = "skipped (--no-shell)"
    else:
        mesh, props, ident = C.build_mesh(run)
        rows["shell"] = shell.shell_mass(shell.make_assembler(mesh, props))
    deck_kg, axis_len = t2.mass_of(run, "deck")
    rows["bd_deck"] = deck_kg
    prep = run.dir("bd_prep") / "mass.json"
    for v in (blade.sonata or {}):
        if prep.exists() and v in json.loads(prep.read_text()):
            rows[f"bd_{v}"] = json.loads(prep.read_text())[v]["mass_kg"]
        else:
            notes[f"bd_{v}"] = "run `l3xm_t2_run.py prep` first"
    if not blade.sonata:
        notes["bd_sonata"] = blade.todo.get("sonata", "no SONATA variant configured")
    if blade.ed_blade is not None:
        rows["ed"] = ed.blade_mass(blade.ed_blade, blade.blade_length_m)["mass"]
    else:
        notes["ed"] = blade.todo.get("ed_blade", "no ElastoDyn blade file configured")
    if blade.xlsx_mass_kg is not None:
        rows["xlsx_printed_only"] = blade.xlsx_mass_kg
    else:
        notes["xlsx_printed_only"] = blade.todo.get("xlsx_mass_kg", "no other official source configured")
    doc = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "mass_kg": rows,
           "vs_bd_deck_pct": {k: pct(v, deck_kg) for k, v in rows.items() if k != "bd_deck"}, "bd_deck_axis_length_m": axis_len,
           "bd_deck_recorded_kg": blade.bd_mass_kg, "bd_deck_vs_recorded_pct": pct(deck_kg, blade.bd_mass_kg), "empty_cells": notes}
    out = run.make("mass")
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    lines = [f"# {blade.label}: blade mass (mesh: {ident or 'not built'})", "", "| model | mass [kg] | vs BD deck [%] |", "|---|---|---|"]
    for k, v in rows.items():
        lines.append(f"| {k} | {v:.1f} | {'-' if k == 'bd_deck' else f'{pct(v, deck_kg):+.2f}'} |")
    lines += [f"| {k} | empty | {why} |" for k, why in notes.items()]
    recorded = "n/a" if blade.bd_mass_kg is None else f"{blade.bd_mass_kg:.1f} kg ({pct(deck_kg, blade.bd_mass_kg):+.4f} % control)"
    lines += ["", f"BD deck integral over the {axis_len:.3f} m reference axis; recorded deck mass {recorded}."]
    (out / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    B.print_todos(blade)


if __name__ == "__main__":
    main()
