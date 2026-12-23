"""L5 two-way T110 (S14; item (d) of L230): the BeamDyn modal frequencies of the blade tables of the L5 OpenFAST decks against Zhou's Table 3.

Pre-set (never edited after its sha256 was taken): ``logs/l5_twoway/t110/README.md`` sections 2, 3 and 6; this tool implements them and nothing else.  The harness is the
recorded BeamDyn p20 linearisation of ``tools/of_bd_blade_modal.py`` (cases ``bp20_0`` parked and ``bp20_7.56`` rotating, one member, 20 elements, MBC3 on 12 azimuths when
rotating): its templates under ``tests/IEA15MW/of_bd_modal`` are copied with the paths re-pointed and ONLY the blade file swapped (the deck blade reproduces the recorded
``bd_blade.dat`` byte for byte; the tool and the test check it).  Tables: the official deck blade and SONATA style 2 / style 0 (adopted) / style 0R (``l5tw_t110_matched.TABLES``).

    scripts/aeroenv.sh python tools/l5tw_t110_modal.py build              # the eight cases under $SCRATCH/l5_twoway/t110/modal/<id>
    scripts/aeroenv.sh python tools/l5tw_t110_modal.py run --case s2_0     # one OpenFAST linearisation + MBC3 post (a SLURM task: scripts/slurm/l5_t110_modal.sbatch)
    scripts/aeroenv.sh python tools/l5tw_t110_modal.py compare             # modes of the eight cases against Table 3 -> logs/l5_twoway/t110/modal.json / modal.md

Case id = ``<table>_<rpm>`` ("deck_0" parked, "deck_7.56" rotating): ``of_bd_blade_modal.post`` expects one linearisation file for a name ending in ``_0`` and twelve otherwise.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
ROOT = SCRATCH / "l5_twoway/t110/modal"
OUT = REPO / "logs/l5_twoway/t110"
TEMPLATES = REPO / "tests/IEA15MW/of_bd_modal"
DECK_BLADE = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
TABLE_IDS = ("deck", "s2", "s0", "s0r")
RPM = {"parked": "0", "rot": "7.56"}
# Zhou et al. 2025, Table 3 (p8), "Present" column [Hz]; the table does not say parked or rotating
ZHOU_TABLE3 = {"1F": 0.523, "1E": 0.665, "2F": 1.475, "2E": 2.124, "1T": 4.072}
WITHIN_PCT = 1.0  # the threshold of T104 RESULT section 1 ("within 1 %"); README section 6


# ---------------------------------------------------------------------------------------------------------------
# identification and the pre-set statements
# ---------------------------------------------------------------------------------------------------------------
def identify(modes: list[tuple[float, str]]) -> dict[str, float]:
    """1F, 1E, 2F, 2E, 1T from (frequency, dominant state) in ascending frequency: flap = translational displacement in X, edge = in Y, torsion = rotational displacement in Z."""
    flap = [hz for hz, s in modes if "translational displacement in X" in s]
    edge = [hz for hz, s in modes if "translational displacement in Y" in s]
    tors = [hz for hz, s in modes if "rotational displacement in Z" in s]
    got = {"1F": flap[:1], "1E": edge[:1], "2F": flap[1:2], "2E": edge[1:2], "1T": tors[:1]}
    missing = [k for k, v in got.items() if not v]
    if missing:
        raise ValueError(f"mode(s) {missing} not found among the dominant states of {len(modes)} modes")
    return {k: v[0] for k, v in got.items()}


def rel_to_zhou(freqs: dict[str, float]) -> dict[str, float]:
    """Zhou / table - 1 in percent per mode (the convention of T104 `t104_arith.out` section 2)."""
    return {k: 100.0 * (ZHOU_TABLE3[k] / f - 1.0) for k, f in freqs.items()}


def within(pct: float) -> bool:
    return abs(pct) <= WITHIN_PCT


def n_within(rel: dict[str, float]) -> int:
    return sum(within(v) for v in rel.values())


def identity_statement(counts: dict[tuple[str, str], int]) -> dict:
    """README section 6.  ``counts`` maps (table, state) to the number of modes within 1 %.  SUPPORTED if one pair has n >= 4 and no other TABLE in that state has n >= n - 1;
    otherwise NOT ESTABLISHED (a case ``n >= 4`` without the gap is not named by the README and defaults here); ``tie`` if the best n is shared by two or more pairs;
    ``refuted`` lists the tables whose best n over both states is <= 1."""
    best = max(counts.values())
    winners = [k for k, n in counts.items() if n == best]
    out = {"status": "NOT ESTABLISHED", "tie": len(winners) >= 2, "best": best, "winners": [list(w) for w in winners]}
    for (table, state), n in sorted(counts.items(), key=lambda kv: -kv[1]):
        if n >= 4 and all(m <= n - 2 for (t2, s2), m in counts.items() if s2 == state and t2 != table):
            out.update({"status": "SUPPORTED", "table": table, "state": state, "n": n})
            break
    tables = list(dict.fromkeys(t for t, _ in counts))
    out["refuted"] = [t for t in tables if max(n for (t2, _), n in counts.items() if t2 == t) <= 1]
    return out


def twist_bound_deg(rel_pct: float, twist_deg: float) -> float:
    """[D] Change of a torque-driven twist if the torsional stiffness differs as the frequency does: f^2 ~ GJ at equal inertia, twist ~ 1 / GJ; ``rel_pct`` = Zhou / table - 1."""
    r = 1.0 + rel_pct / 100.0
    return abs(twist_deg * (1.0 / r**2 - 1.0))


# ---------------------------------------------------------------------------------------------------------------
# the cases
# ---------------------------------------------------------------------------------------------------------------
def case_ids() -> list[str]:
    return [f"{t}_{RPM[s]}" for t in TABLE_IDS for s in ("parked", "rot")]


def state_of(case_id: str) -> str:
    return "parked" if case_id.endswith("_0") else "rot"


def table_of(case_id: str) -> str:
    return case_id.rsplit("_", 1)[0]


def table_path(table: str) -> Path:
    if table == "deck":
        return DECK_BLADE
    import l5tw_t110_matched as M

    return M.TABLES[table]


def modal_blade_text(path: Path) -> str:
    """The recipe of ``tests/IEA15MW/of_bd_modal/bd_blade.dat`` (``l3xm_t2_run.modal_blade_text``): ``damp_type`` 0 and one unused modal-damping block, nothing else."""
    text = Path(path).read_text()
    if re.search(r"^-+\s*modal damping", text, flags=re.I | re.M):
        # a v5 table that already carries the block (the SONATA tables of the L5 decks write it as "Modal Damping"): ``l3xm_t2_run`` tests the upper-case spelling only and would
        # add a second block, which BeamDyn refuses to read (job 11797048); only ``damp_type`` changes
        from of_bd_blade_modal import replace

        return replace(text, "damp_type", 0)
    from l3xm_t2_run import modal_blade_text as recipe

    return recipe()(path)


def build_case(root: Path, case_id: str, table: Path) -> Path:
    """``root/<case_id>/{case.fst, bd.dat, ed.dat, bd_blade.dat}``: the recorded ``bp20_<rpm>`` template, its own file paths re-pointed, the blade file the modal text of ``table``."""
    if table_of(case_id) not in TABLE_IDS:
        raise KeyError(f"unknown table in case id {case_id!r}")
    tpl = TEMPLATES / f"bp20_{RPM[state_of(case_id)]}"
    case = root / case_id
    case.mkdir(parents=True, exist_ok=True)
    fst = re.sub(r'"[^"]*/of_bd_modal/bp20_[0-9.]+/', f'"{case}/', (tpl / "case.fst").read_text())
    bd = re.sub(r'"[^"]*/of_bd_modal/bd_blade\.dat"', f'"{case / "bd_blade.dat"}"', (tpl / "bd.dat").read_text())
    (case / "case.fst").write_text(fst)
    (case / "bd.dat").write_text(bd)
    (case / "ed.dat").write_text((tpl / "ed.dat").read_text())
    (case / "bd_blade.dat").write_text(modal_blade_text(table))
    return case


def cmd_build(a) -> int:
    for cid in a.only or case_ids():
        case = build_case(ROOT, cid, table_path(table_of(cid)))
        print(cid, case)
    return 0


def cmd_run(a) -> int:
    import of_bd_blade_modal as om

    case = ROOT / a.case
    with (case / "openfast.log").open("w") as log:
        subprocess.run([str(om.BINARY), str(case / "case.fst")], cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    om.LOGS = ROOT
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        om.post(a.case, 1)
    (case / "post.log").write_text(buf.getvalue())
    print(a.case, "post ok")
    return 0


def _modes_of(record: dict) -> list[tuple[float, str]]:
    return [(m["hz"], m["dominant"][0]["state"]) for m in record["modes"]]


def cmd_compare(a) -> int:
    res: dict = {"zhou_table3": ZHOU_TABLE3, "cases": {}}
    counts: dict[tuple[str, str], int] = {}
    for cid in case_ids():
        rec = json.loads((ROOT / cid / "modes.json").read_text())
        freqs = identify(_modes_of(rec))
        rel = rel_to_zhou(freqs)
        res["cases"][cid] = {"freqs_hz": freqs, "zhou_over_table_minus_1_pct": rel, "n_within_1pct": n_within(rel), "first8_hz": [m["hz"] for m in rec["modes"][:8]],
                             "blade_sha256": _sha(ROOT / cid / "bd_blade.dat")}
        counts[(table_of(cid), state_of(cid))] = n_within(rel)
    res["identity"] = identity_statement(counts)
    # G6: the deck blade reproduces the recorded harness file, and its modes the stored bp20 modes
    g6 = {"deck_blade_text_equals_recorded": modal_blade_text(DECK_BLADE) == (TEMPLATES / "bd_blade.dat").read_text()}
    for cid, stored in (("deck_0", "bp20_0"), ("deck_7.56", "bp20_7.56")):
        old = json.loads((REPO / "logs/check/of_bd" / stored / "modes.json").read_text())
        new = res["cases"][cid]["first8_hz"]
        g6[cid] = {"max_rel_vs_stored_first8": max(abs(n / o["hz"] - 1.0) for n, o in zip(new, old["modes"][:8], strict=True))}
    for cid, p in (("s2_0", "s2/iea15/N20/bd_adh/modal/adh_0"), ("s0_0", "s0/iea15/N20/bd_adh/modal/adh_0")):
        old = json.loads((REPO / "logs/sonata_style0/t6/bd" / p / "result.json").read_text())
        g6[cid + "_vs_T6_adh"] = {"max_rel_first8": max(abs(n / o - 1.0) for n, o in zip(res["cases"][cid]["first8_hz"], old["modes_hz"][:8], strict=True))}
    res["G6"] = g6
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "modal.json").write_text(json.dumps(res, indent=1))
    (OUT / "modal.md").write_text(render(res))
    print((OUT / "modal.md").read_text())
    return 0


def _sha(p: Path) -> str:
    import hashlib

    return hashlib.sha256(p.read_bytes()).hexdigest()


def render(res: dict) -> str:
    L = ["# T110 modal comparison (machine-written by `tools/l5tw_t110_modal.py compare`)", "", "Zhou / table - 1 [%] (Table 3 'Present' p8: " + ", ".join(f"{k} {v}" for k, v in ZHOU_TABLE3.items()) + " Hz); n = modes within 1 %", ""]
    L += ["| case | 1F Hz | 1E | 2F | 2E | 1T | 1F % | 1E % | 2F % | 2E % | 1T % | n |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for cid, c in res["cases"].items():
        f, r = c["freqs_hz"], c["zhou_over_table_minus_1_pct"]
        L.append(f"| {cid} | " + " | ".join(f"{f[k]:.4f}" for k in ZHOU_TABLE3) + " | " + " | ".join(f"{r[k]:+.2f}" for k in ZHOU_TABLE3) + f" | {c['n_within_1pct']} |")
    L += ["", f"Identity statement (README section 6): {json.dumps(res['identity'])}", "", f"G6: {json.dumps(res['G6'])}"]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--only", nargs="*", choices=case_ids())
    b.set_defaults(fn=cmd_build)
    r = sub.add_parser("run")
    r.add_argument("--case", required=True, choices=case_ids())
    r.set_defaults(fn=cmd_run)
    sub.add_parser("compare").set_defaults(fn=cmd_compare)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    sys.exit(main())
