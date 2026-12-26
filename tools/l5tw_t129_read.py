"""L5 T129 reading (odd/tasks/l5-two-way.md T129, L285): the pre-set ``logs/l5_twoway/t129/README.md`` as code, written before any number of the follower runs exists.

    B=logs/l5_twoway/t129                                             (order; the compute steps are scripts/slurm/l5_t129_read.sbatch)
    scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n20      # login: the gates of README 5 -> B/fol_n20/gates.json (exit 6 = not readable)
    scripts/aeroenv.sh python tools/l5tw_t129_read.py health --case fol_n30
    #   STEP=rigid, STEP=read, STEP=nodal of scripts/slurm/l5_t129_read.sbatch (each refuses a case that ``ready`` refuses)
    scripts/aeroenv.sh python tools/l5tw_t129_read.py table                      # login: B/result.json, B/table.md

No row definition, reference, band or class is defined here.  The follower column is built by ``l5tw_t128_read.load_case`` (the rows and the product checks of T128) and classed by
``l5tw_t107_read.reread`` (``l5tw_t92_pred.row_class``); the mesh statement is ``l5tw_t69_mesh.s6``; the dead-load column is read from T128's own ``result.json`` (``cut_n20`` /
``cut_n30``), never recomputed; the twin difference is ``l5tw_t128_read.twin_difference``.  The only numbers of this file are the pre-set's predicted shifts (README 4).

WRAPPED, not edited (both tools hard-code the four T126 runs):
* ``l5tw_t128_read.load_case`` reads ``BASE`` and ``T126`` module globals and compares its W rows with T126's ``result.json``.  Here it is called with the two globals pointed at this
  task's folders (restored afterwards) and with the W values of ``l5tw_t5_report.run_means`` of the follower run against this task's twin, which is what T126's ``gates`` step stored.
  That check is therefore re-named ``W rows of the long read = run_means with this task's twin``.
* ``l5tw_t128_read.cmd_table`` cannot take another case list (``cut_n20`` ... are literals): its assembly of value / rel / gap / class / d_mesh is repeated in ``column`` and
  ``mesh_statement`` and proved equal to T128's by ``--stand-in`` (below), where every difference must be zero.
* ``l5tw_t126_read.cmd_gates`` carries T126's names, log folder, case table and the pre-fix twin: ``health`` calls the same functions it calls, with this task's names.

Two readings of README 5 made here, both on the strict side: the case diff is the job's own line ending in ``True`` AND the same check repeated on the run's ``case/``; the fallback
strips must equal the list T126 recorded for the partner run (``logs/l5_twoway/t126/<partner>/gates.json``), whatever the README's parenthesis says of it.
``health`` reads nothing of a run whose job, log, proof or case gate fails (a run in flight is not opened).

``--stand-in`` (DRY VALIDATION ONLY, products under ``B/read_chain_check/``, never beside the results): the finished dead-load partner runs of T126 stand in for the follower runs,
with T126's names in the gates.  The table must then equal T128's on every row (follower minus dead = 0 to 1e-9 relative, ``l5tw_t107_read.IDENTITY_RTOL``, a rebuilt twin being free to differ in the last
bit), with no class change and a zero twin difference; anything else exits 7.

Exit codes: 0; 3 a pre-set hash moved; 6 a health gate, a nodal gate or a product check failed (no table is written; ``refused.json`` says why); 7 stand-in identity broken.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
BASE = REPO / "logs/l5_twoway/t129"
T126 = REPO / "logs/l5_twoway/t126"
T128 = REPO / "logs/l5_twoway/t128"
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
CASES = ("fol_n20", "fol_n30")
PARTNER = {"fol_n20": "cut_n20", "fol_n30": "cut_n30"}
RUNS = {
    "fol_n20": SCRATCH / "l5_twoway/t129/fol_n20-11800866",
    "fol_n30": SCRATCH / "l5_twoway/t129/fol_n30-11800867",
}
WINDOWS = 6000
FOLLOWER_KEYS = ("deformed_load_direction", "deformed_moment_axis")
#: README 4: the predicted follower minus dead of the nodal D rows, pp, at N20 and at N30
PREDICTED_SHIFT_PP = {"D1": 1.63, "D2": 1.63, "D3": 0.89}
EXIT_PRESET, EXIT_REFUSED, EXIT_STAND_IN = 3, 6, 7
_DIFF_LINE = re.compile(
    r"^case differs from the production case by exactly the lines of \S+: True$", re.M
)
W_CHECK_T128 = "W rows = T126 result.json"
W_CHECK = "W rows of the long read = run_means with this task's twin"


@dataclass(frozen=True)
class Mode:
    """Where a reading looks: the task itself, or the dry validation on the dead-load partners."""

    stand_in: bool

    @property
    def base(self) -> Path:
        return BASE / "read_chain_check" if self.stand_in else BASE

    @property
    def task(self) -> str:
        return "T126" if self.stand_in else "T129"

    @property
    def logs(self) -> Path:
        return T126 if self.stand_in else BASE

    def name(self, case: str) -> str:
        """The case name the job printed."""
        return PARTNER[case] if self.stand_in else case

    def run(self, case: str) -> Path:
        if not self.stand_in:
            return RUNS[case]
        return Path(json.loads((T128 / "result.json").read_text())["runs"][PARTNER[case]])


def load(path: Path):
    return json.loads(Path(path).read_text())


def write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------- pure
def log_gates(slurm: str, proof: str, same_case: bool, name: str, task: str) -> list[dict]:
    """README 5, the part read from the job's own log, its ``proof.out`` and its case copy."""
    lines = slurm.splitlines()
    return [
        {
            "name": "SLURM log: both participants exit 0, COMPLETE",
            "pass": any(ln.startswith("fluid exit 0, solid exit 0") for ln in lines)
            and f"{task} {name} COMPLETE" in lines,
        },
        {"name": f"in-job proof {task} PROOF OK", "pass": f"{task} PROOF OK" in proof.splitlines()},
        {
            "name": "case = production case + exactly the recorded lines",
            "pass": bool(same_case) and _DIFF_LINE.search(slurm) is not None,
            "job_line_true": _DIFF_LINE.search(slurm) is not None,
            "repeated_check": bool(same_case),
        },
    ]


def fallback_gate(gate: dict, partner: dict) -> dict:
    """README 5: the ``flat_cut`` line with the same fallback strips as the partner run."""
    same = gate["fallback_strips"] == partner["fallback_strips"]
    return gate | {
        "name": "flat_cut line of fluid.log, fallback strips = the partner run's",
        "pass": bool(gate["pass"] and same and not gate["blocked_rows"]),
        "partner_fallback_strips": partner["fallback_strips"],
    }


def hit(row_id: str, diagnostic: bool, shift: float, limit: float) -> dict | None:
    """README 4: HIT iff the measured follower minus dead is within ``limit`` (the 0.2 pp resolution of S5) of the predicted shift; nodal D rows only."""
    if diagnostic or row_id not in PREDICTED_SHIFT_PP:
        return None
    pred = PREDICTED_SHIFT_PP[row_id]
    dev = shift - pred
    return {
        "predicted_shift_pp": pred,
        "measured_minus_predicted_pp": dev,
        "limit_pp": limit,
        "verdict": "HIT" if abs(dev) <= limit else "MISS",
    }


def mesh_statement(row_id: str, v20: float, v30: float, q0: float) -> dict:
    """T128's mesh statement of one row (``cmd_table``): ``d_mesh``, S6 and the share of the row's band."""
    import l5tw_t69_mesh as T69
    import l5tw_t92_pred as P92

    change, unit, inside = T69.s6(row_id, v20, v30)
    m = {"d_mesh": abs(v30 - v20), "s6_change": change, "s6_unit": unit, "s6_inside": inside}
    if row_id.startswith("D"):
        return m | {"fraction_of_0p2pp": abs(v30 - v20) / P92.D_RESOLUTION_PP}
    return m | {"fraction_of_5pct_band": abs(100.0 * (v30 - v20) / q0) / P92.BAND_PCT}


def column(reread_row: dict, dead_class: str) -> dict:
    """One follower cell from a row of ``l5tw_t107_read.reread``; a row T128 does not class (W3, L274) keeps T128's wording."""
    z = reread_row["reads"]["style0R"]
    cls = dead_class if dead_class.startswith("NOT CLASSED") else z["class"]
    return {"value": reread_row["ours"], "rel_pct": z["rel"], "gap": z["gap"], "class": cls}


def build_table(follower: dict, dead_rows: list[dict], limit_pp: float) -> list[dict]:
    """The table of README 3.  ``follower``: ``{case: {(id, diagnostic): reread row}}``; ``dead_rows``: the rows of T128's ``result.json``."""
    out = []
    for d in dead_rows:
        key = (d["id"], bool(d["diagnostic"]))
        e = {k: d[k] for k in ("id", "definition", "diagnostic", "unit", "q0_0R")}
        for case in CASES:
            p = PARTNER[case]
            dead = {
                "value": d["values"][p],
                "rel_pct": d["rel_pct"][p],
                "gap": d["gap"][p],
                "class": d["class"][p],
            }
            fol = column(follower[case][key], dead["class"])
            shift = fol["value"] - dead["value"]
            e["N" + case[-2:]] = {
                "follower": fol,
                "dead": dead,
                "follower_minus_dead": shift,
                "class_changed": fol["class"] != dead["class"],
                "prediction": hit(d["id"], key[1], shift, limit_pp),
            }
        v20, v30 = (e[n]["follower"]["value"] for n in ("N20", "N30"))
        e["mesh"] = {
            "follower": mesh_statement(d["id"], v20, v30, d["q0_0R"]),
            "dead": d["mesh"]["cut"],
        }
        out.append(e)
    return out


def summary(rows: list[dict]) -> dict:
    """What README 4 asks to be said: the HIT / MISS of every predicted cell and the rows whose class changed."""
    pred = {
        f"{r['id']} nodal {n}": r[n]["prediction"]
        for r in rows
        for n in ("N20", "N30")
        if r[n]["prediction"] is not None
    }
    changed = [
        f"{r['id']}{' diag' if r['diagnostic'] else ''} {n}: {r[n]['dead']['class']} -> {r[n]['follower']['class']}"
        for r in rows
        for n in ("N20", "N30")
        if r[n]["class_changed"]
    ]
    return {
        "prediction": pred,
        "all_hit": bool(pred) and all(p["verdict"] == "HIT" for p in pred.values()),
        "class_changes": changed,
        "class_changes_outside_D_rows": [c for c in changed if not c.startswith("D")],
    }


def stand_in_identity(rows: list[dict], twins: dict, rtol: float) -> dict:
    """Dry validation: with the dead-load partners standing in, everything must equal T128's own table (``rtol`` relative, classes and S6 exactly)."""
    bad, worst = [], 0.0

    def far(x: float, y: float) -> bool:
        nonlocal worst
        d = abs(x - y) / max(abs(y), 1e-300) if x != y else 0.0
        worst = max(worst, d)
        return d > rtol

    for r in rows:
        tag = f"{r['id']}{' diag' if r['diagnostic'] else ''}"
        for n in ("N20", "N30"):
            f, x = r[n]["follower"], r[n]["dead"]
            far_cells = [
                far(f[k], x[k]) for k in ("value", "rel_pct", "gap")
            ]  # all three, for ``worst``
            if any(far_cells):
                bad.append(f"{tag} {n}: follower column differs from T128's")
            if f["class"] != x["class"] or r[n]["class_changed"]:
                bad.append(f"{tag} {n}: class differs from T128's")
        mf, md = r["mesh"]["follower"], r["mesh"]["dead"]
        if (
            set(mf) != set(md)
            or mf["s6_inside"] != md["s6_inside"]
            or mf["s6_unit"] != md["s6_unit"]
        ):
            bad.append(f"{tag}: mesh statement differs from T128's")
        elif abs(mf["d_mesh"] - md["d_mesh"]) > rtol * max(
            abs(r[n]["dead"]["value"]) for n in ("N20", "N30")
        ):
            bad.append(f"{tag}: d_mesh differs from T128's")
    for n, t in twins.items():
        d = t["difference"]
        rel = [abs(v) for k in ("ccblade_rel", "nodal_rel") for v in d[k].values()]
        worst = max([worst, *rel])
        zero = d["r_m_max_abs"] <= rtol and d["twist_ref_deg_max_abs"] <= rtol and max(rel) <= rtol
        if not zero or t["bem_cfg_keys_that_differ"]:
            bad.append(f"twin {n}: differs from T128's")
    return {"broken": bad, "max_relative_difference": worst, "rtol": rtol}


def _g(x: float, spec: str = "+.5g") -> str:
    return format(x, spec)


def render(doc: dict) -> str:
    rows = doc["rows"]
    L = [f"# {doc['title']}", ""]
    if doc["stand_in"]:
        L += [
            "**DRY VALIDATION: the dead-load partner runs of T126 stand in for the follower runs. No number here is a T129 result.**",
            "",
        ]
    L += [
        "Rows, references (OpenFAST BeamDyn style 0R), bands and classes: T128's, unchanged. Dead column: `logs/l5_twoway/t128/result.json`. Two meshes are a difference, not a convergence proof.",
        "",
        "## Runs and health gates (checked before any row)",
        "",
        "| case | run | dead-load partner | failed gates | fallback strips (partner) | root-search failures |",
        "|---|---|---|---|---|---|",
    ]
    for c, h in doc["health"].items():
        L.append(
            f"| {c} | {h['run']} | {h['partner_run']} | {'; '.join(h['failed']) or 'none'} | {h['fallback_strips']} ({h['partner_fallback_strips']}) | {h['root_failures']} |"
        )
    for n in ("N20", "N30"):
        L += [
            "",
            f"## {n}",
            "",
            "| row (unit) | 0R | follower | gap | class | dead (T128) | gap | class | follower - dead | class changed |",
            "|" + "---|" * 10,
        ]
        for r in rows:
            c, d = r[n], r["id"].startswith("D")
            tag = " diag, CCBlade" if r["diagnostic"] else " nodal" if d else ""
            f, x = c["follower"], c["dead"]
            L.append(
                f"| {r['id']}{tag} ({r['unit']}) | {_g(r['q0_0R'])} | {_g(f['value'])} | {_g(f['gap'], '+.4g')} | {f['class']} | {_g(x['value'])} | {_g(x['gap'], '+.4g')} | {x['class']} | "
                f"{_g(c['follower_minus_dead'], '+.4g')} | {'YES' if c['class_changed'] else 'no'} |"
            )
    L += [
        "",
        "## Mesh statement (as T128: d_mesh = abs(N30 - N20); S6 = 1 % on values, 0.2 pp on deltas)",
        "",
        "| row | follower d_mesh (share) | S6 | dead d_mesh (share) | S6 |",
        "|---|---|---|---|---|",
    ]
    for r in rows:
        cells = []
        for m in (r["mesh"]["follower"], r["mesh"]["dead"]):
            share = (
                f"{m['fraction_of_0p2pp']:.2f} of 0.2 pp"
                if "fraction_of_0p2pp" in m
                else f"{100 * m['fraction_of_5pct_band']:.2g} % of band"
            )
            cells += [f"{m['d_mesh']:.2g} ({share})", "inside" if m["s6_inside"] else "OUTSIDE"]
        L.append(f"| {r['id']}{' diag' if r['diagnostic'] else ''} | " + " | ".join(cells) + " |")
    s = doc["summary"]
    L += [
        "",
        "## Prediction of the pre-set (section 4): follower minus dead, nodal D rows, HIT within 0.2 pp",
        "",
        "| row, mesh | predicted (pp) | measured (pp) | measured - predicted | verdict |",
        "|---|---|---|---|---|",
    ]
    for k, p in s["prediction"].items():
        meas = p["predicted_shift_pp"] + p["measured_minus_predicted_pp"]
        L.append(
            f"| {k} | {p['predicted_shift_pp']:+.2f} | {meas:+.4f} | {p['measured_minus_predicted_pp']:+.4f} | {p['verdict']} |"
        )
    L += [
        "",
        "Class changes against the dead-load partner on the same mesh: "
        + ("; ".join(s["class_changes"]) or "none")
        + ". A MISS has its cause NOT SHOWN unless a measurement shows it.",
        "",
        "## Rigid twins: this task's (the run's own `case/fluid.yaml`) beside T128's dead-load twins",
        "",
        "| mesh | quantity | this task | T128 dead | relative difference |",
        "|---|---|---|---|---|",
    ]
    for n, t in doc["twins"].items():
        for k, (a, b, rel) in t["values"].items():
            L.append(f"| {n} | {k} | {a:.9g} | {b:.9g} | {rel:+.3e} |")
        L.append(
            f"| {n} | bem keys that differ | {t['bem_cfg_keys_that_differ'] or 'none'} | | r max abs {t['difference']['r_m_max_abs']:.3g} m, reference twist max abs {t['difference']['twist_ref_deg_max_abs']:.3g} deg |"
        )
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------------------- steps
def presets_ok() -> list[str]:
    """The pre-sets whose hash moved (this task's rev1 line; T128's, whose table is the dead column)."""
    import l5tw_t126_read as R126
    import l5tw_t128_read as R128

    bad = [] if R126.preset_ok(BASE) else ["logs/l5_twoway/t129/README.md (rev1)"]
    return bad + ([] if R128.preset_ok() else ["logs/l5_twoway/t128/README.md"])


def cmd_health(a) -> int:
    import l5tw_t5f_core as F5
    import l5tw_t61_health as H61
    import l5tw_t107_read as T107
    import l5tw_t126_cases as C126
    import l5tw_t126_read as R126
    import l5tw_t129_cases as C129

    mode = Mode(a.stand_in)
    cases_mod = C126 if mode.stand_in else C129
    run, out, name = mode.run(a.case).resolve(), mode.base / a.case, mode.name(a.case)
    partner = load(T126 / PARTNER[a.case] / "gates.json")
    text = lambda p: p.read_text(errors="replace") if p.exists() else ""  # noqa: E731
    logs = sorted(mode.logs.glob(f"run-*-{run.name.rsplit('-', 1)[-1]}.out"))
    expected = mode.logs / f"expected_case_diff_{name}.txt"
    try:
        same_case = cases_mod.check(cases_mod.REF_CASE, run / "case", expected.read_text())
    except OSError:
        same_case = False
    slurm = text(logs[0]) if len(logs) == 1 else ""
    gates = [T107.job_state(run)]
    gates += log_gates(slurm, text(run / "proof.out"), same_case, name, mode.task)
    doc = {
        "case": a.case,
        "stand_in": mode.stand_in,
        "task": mode.task,
        "run": str(run),
        "partner": PARTNER[a.case],
        "partner_run": partner["run"],
        "ref": str(R126.REF_RUN),
        "log": [str(p) for p in logs],
        "preset_rev1_sha256": sha(BASE / "README.md"),
    }
    opened = all(g["pass"] for g in gates)
    if opened:  # nothing of a run in flight, or of one that did not complete, is opened
        out.mkdir(parents=True, exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()):
            H61.main(
                ["--run", str(run), "--ref", str(R126.REF_RUN), "--windows", str(WINDOWS)]
                + ["--out", str(out / "health_t61.json")]
            )
        cmd = [sys.executable, "-I", str(REPO / "logs/l5_twoway/t22/health.py")]
        cmd += [f"ref={R126.REF_RUN}", f"head={run}", "--json", str(out / "health_t22.json")]
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        h61, h22 = load(out / "health_t61.json"), load(out / "health_t22.json")["head"]
        root = T107.root_failure_status(run)
        health = T107.health_verdict(h61, h22, root)
        health["name"] = "health (T61 verdict and drift)"
        health["pass"] = bool(health["pass"] and abs(h61["new"]["t_end"] - 60.0) < 1e-6)
        fluid = text(run / "fluid.log")
        gates += [
            health,
            {
                "name": "root-search failures recorded and observable",
                "pass": not root["unknown"],
                "status": root["status"],
            },
            fallback_gate(R126.estimator_gate(fluid, "flat_cut", partner["strip_r_m"]), partner),
        ]
        try:
            mesh = list(F5.coupling_mesh(fluid))
        except ValueError:
            mesh = None
        doc |= {
            "coupling_mesh": mesh,
            "fallback_strips": gates[-1]["fallback_strips"],
            "partner_fallback_strips": partner["fallback_strips"],
            "root_failures": root["status"],
        }
    failed = [g["name"] for g in gates if not g["pass"]]
    write(out / "gates.json", doc | {"opened": opened, "gates": gates, "failed": failed})
    for g in gates:
        print(
            ("PASS " if g["pass"] else "FAIL ")
            + g["name"]
            + (f" [{g['state']}]" if "state" in g else "")
        )
    if not opened:
        print(f"{a.case}: the run was NOT opened (job, log, proof or case gate failed)")
    print(
        f"{a.case} ({mode.task} names): "
        + ("READABLE" if not failed else "NOT READABLE, none of its rows is read")
    )
    return EXIT_REFUSED if failed else 0


def health_of(case: str, mode: Mode) -> tuple[dict | None, list[str]]:
    """``(gates.json, reasons it may not be read)`` of one case; the only door to a run's products."""
    path = mode.base / case / "gates.json"
    if not path.exists():
        return None, [f"{case}: no health read ({path})"]
    g = load(path)
    why = [f"{case}: health gate failed: {x}" for x in g["failed"]]
    if bool(g.get("stand_in")) != mode.stand_in or Path(g["run"]) != mode.run(case).resolve():
        why.append(f"{case}: the health read is of {g['run']} (stand-in {g.get('stand_in')})")
    if not g.get("opened"):
        why.append(f"{case}: the run was not opened by the health read")
    if g.get("preset_rev1_sha256") != sha(BASE / "README.md"):
        why.append(f"{case}: the health read was made under another pre-set")
    return g, why


def cmd_ready(a) -> int:
    mode = Mode(a.stand_in)
    why = [f"pre-set hash moved: {p}" for p in presets_ok()]
    for c in a.case:
        why += health_of(c, mode)[1]
    print("\n".join(why) if why else f"READY ({mode.task} names): " + " ".join(a.case))
    return (EXIT_PRESET if why[0].startswith("pre-set") else EXIT_REFUSED) if why else 0


@contextlib.contextmanager
def _t128_reads(base: Path, gates_root: Path):
    """``l5tw_t128_read.load_case`` reading this task's folders (its two module globals, restored on exit)."""
    import l5tw_t128_read as R128

    old = R128.BASE, R128.T126
    R128.BASE, R128.T126 = base, gates_root
    try:
        yield R128
    finally:
        R128.BASE, R128.T126 = old


def load_follower(case: str, gates: dict, mode: Mode) -> tuple[list[dict], dict, dict]:
    """``(rows, checks, twin)`` of one follower run through T128's own loader."""
    import l5tw_t5_report as R5
    import l5tw_t126_read as R126

    base = mode.base
    twin = load(base / f"rigid_n{case[-2:]}.json")
    tw = R5.run_means(Path(gates["run"]), twin)["twist"]
    w = {x: tw["at_rR"][s] for x, s in R126.ROWS.items()}
    write(
        base / "table_inputs" / case / "gates.json",
        gates | {"strip_r_m": tw["r_ref_m"], "twist": w},
    )
    w_ref = {
        f"{e}/{x}": {"values_deg": {case: v}} for e in ("ring", "flat_cut") for x, v in w.items()
    }
    with _t128_reads(base, base / "table_inputs") as R128:
        rows, checks = R128.load_case(case, w_ref)
    checks[W_CHECK] = checks.pop(W_CHECK_T128)
    keys = [bool(twin["bem_cfg"].get(k, False)) for k in FOLLOWER_KEYS]
    checks["twin built from the run's own case/fluid.yaml"] = (
        Path(twin["yaml"]).resolve() == (Path(gates["run"]) / "case/fluid.yaml").resolve()
    )
    checks["twin carries the load keys of the run"] = keys == [not mode.stand_in] * 2
    return rows, checks, twin


def twin_beside(twin: dict, dead: dict) -> dict:
    import l5tw_t128_read as R128

    diff = R128.twin_difference(twin, dead, dead["nodal_rotor"])
    vals = {f"CCBlade {k}": (twin[k], dead[k], diff["ccblade_rel"][k]) for k in diff["ccblade_rel"]}
    vals |= {
        f"nodal {k}": (twin["nodal_rotor"][k], dead["nodal_rotor"][k], diff["nodal_rel"][k])
        for k in diff["nodal_rel"]
    }
    a, b = twin["bem_cfg"], dead["bem_cfg"]
    keys = {k: [a.get(k), b.get(k)] for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)}
    return {"difference": diff, "values": vals, "bem_cfg_keys_that_differ": keys}


def cmd_table(a) -> int:
    import l5tw_t92_pred as P92
    import l5tw_t107_read as T107

    mode = Mode(a.stand_in)
    base = mode.base
    moved = presets_ok()
    if moved:
        print("pre-set hash moved, not reading: " + "; ".join(moved))
        return EXIT_PRESET
    health, why = {}, []
    for c in CASES:
        health[c], w = health_of(c, mode)
        why += w
    dead_doc = load(T128 / "result.json")
    if dead_doc["failed_checks"] or dead_doc["preset_sha256"] != sha(T128 / "README.md"):
        why.append("T128's result.json carries failed checks or another pre-set")
    if any(
        Path(dead_doc["runs"][PARTNER[c]]).name
        != Path(load(T126 / PARTNER[c] / "gates.json")["run"]).name
        for c in CASES
    ):
        why.append("T128's result.json is not of the partner runs")
    follower, checks, twins = {}, {}, {}
    if not why:
        closing = load(CLOSING)
        for c in CASES:
            rows, checks[c], twin = load_follower(c, health[c], mode)
            follower[c] = {(r["id"], r["diagnostic"]): r for r in T107.reread(rows, closing)}
            twins["N" + c[-2:]] = twin_beside(twin, load(T128 / f"rigid_n{c[-2:]}.json"))
        why += [
            f"{c}: check failed: {k}" for c, d in checks.items() for k, ok in d.items() if not ok
        ]
    if why:
        write(base / "refused.json", {"refused": why, "checks": checks})
        print("NOT READ, no table is written:\n" + "\n".join(why))
        return EXIT_REFUSED
    (base / "refused.json").unlink(missing_ok=True)
    rows = build_table(follower, dead_doc["rows"], P92.D_RESOLUTION_PP)
    title = "L5 T129: follower load beside the accepted dead-load table (T128), N20 and N30"
    doc = {
        "title": ("DRY VALIDATION, NOT T129 RESULTS. " if mode.stand_in else "") + title,
        "stand_in": mode.stand_in,
        "preset_rev1_sha256": sha(BASE / "README.md"),
        "dead_table": {
            "file": "logs/l5_twoway/t128/result.json",
            "sha256": sha(T128 / "result.json"),
        },
        "runs": {c: health[c]["run"] for c in CASES},
        "partners": {c: dead_doc["runs"][PARTNER[c]] for c in CASES},
        "health": {
            c: {
                k: h[k]
                for k in (
                    "run",
                    "partner_run",
                    "failed",
                    "fallback_strips",
                    "partner_fallback_strips",
                    "root_failures",
                )
            }
            for c, h in health.items()
        },
        "checks": checks,
        "rows": rows,
        "summary": summary(rows),
        "twins": twins,
    }
    ident = stand_in_identity(rows, twins, T107.IDENTITY_RTOL) if mode.stand_in else None
    doc["stand_in_identity"] = ident
    broken = ident["broken"] if ident else []
    write(base / "result.json", doc)
    text = render(doc)
    (base / "table.md").write_text(text)
    print(text)
    if ident:
        print(
            f"stand-in identity: max relative difference from T128's table {ident['max_relative_difference']:.3g} (limit {ident['rtol']:g})"
        )
    if broken:
        print("STAND-IN IDENTITY BROKEN:\n" + "\n".join(broken))
    return EXIT_STAND_IN if broken else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("health", cmd_health), ("ready", cmd_ready), ("table", cmd_table)):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument(
            "--stand-in",
            action="store_true",
            help="dry validation on the dead-load partner runs; products under read_chain_check/",
        )
        if name == "health":
            p.add_argument("--case", choices=CASES, required=True)
        elif name == "ready":
            p.add_argument("--case", choices=CASES, nargs="+", default=list(CASES))
    a = ap.parse_args(argv)
    if a.cmd == "health" and presets_ok():
        print("pre-set hash moved, not reading: " + "; ".join(presets_ok()))
        return EXIT_PRESET
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
