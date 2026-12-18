"""L5 T70 (odd/tasks/l5-two-way.md S5 S6 S11; README logs/l5_twoway/t70/README.md section 2.3): the three-mesh reading N15 / N20 / N30 of every S5 row.

    scripts/aeroenv.sh python -I tools/l5tw_t70_mesh3.py [--n15-rebase logs/l5_twoway/t70/long/rebase/table.json] [--n15-nodal logs/l5_twoway/t70/nodal/table.json] [--n15-health logs/l5_twoway/t70/health.json]
        [--n15-rigid logs/l5_twoway/t70/rigid_cone_N15_t70.json] [--n20-rebase logs/l5_twoway/t64/long/rebase/table.json] [--n20-nodal logs/l5_twoway/t65/table.json] [--n20-health logs/l5_twoway/t64/health60.json] [--n20-rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json]
        [--n30-rebase logs/l5_twoway/t69/long/rebase/table.json] [--n30-nodal logs/l5_twoway/t69/nodal/table.json] [--n30-health logs/l5_twoway/t69/health.json]
        [--n30-rigid logs/l5_twoway/t69/rigid_cone_N30_t69.json] [--out logs/l5_twoway/t70]
        -> OUT/mesh3_table.md and OUT/mesh3_table.json (both rendered before either is written)

Nothing is measured here.  The rows, their pairing by (id, definition), the reference tolerance, the S6 band, the direction convention and the guards of the tables are those of ``tools/l5tw_t69_mesh.py`` (imported, not copied; where that
tool names the N30 side in a constant or a message the same check is written for a side given by name).  PRE-SET READING (README 2.3, fixed before any N15 number): meshes N = 15, 20, 30, ``h = 1/N``;
``d1 = q20 - q15``, ``d2 = q30 - q20``; class OSCILLATING (d1 d2 < 0), CONVERGING (d1 d2 > 0, |d2| < |d1|), DIVERGING (d1 d2 > 0, |d2| >= |d1|), ZERO STEP (d1 d2 = 0).  CONVERGING rows: the observed order ``p`` solves
``g(p) = (h1^p - h2^p) / (h2^p - h3^p) = d1 / d2`` (bisection on [0.5, 4]; the residual is asserted), ``q_inf = q30 + d2 / (1.5^p - 1)``, ``u = 1.25 |d2| / (1.5^p - 1)``; GUARD: the extrapolation is NOT SHOWN unless
``g(0.5) <= d1 / d2 <= g(4) = 35 / 13`` (tested on the ratio, exactly for the upper bound), then ``u = max(|d1|, |d2|)``, as for every non-converging class.  A row RED against q0 at N20 in the reported definition (the T69 set; D1-D3 nodal,
F1, E1, W1-W3 in the stored tables) gets ``G = q30 - q0`` and "RESOLVED AGAINST MESH" iff ``|G| > 2 u`` (strict), else "NOT RESOLVED AGAINST MESH"; the other rows (PASS rows, the CCBlade diagnostic rows) get the arithmetic and no statement.
D1-D3 (S5 as rewritten by L185 (1)): the gap to q0 in pp at each mesh with whether it is above the 0.2 pp resolution, no PASS / RED verdict; the 5 % relative colour appears only in the column labelled diagnostic.
AMENDMENT README 2.3-A (before any N15 / N30 number was read; review finding F1: with equal steps in 1/N, ``g(1) = 1`` and an order <= 1 is classed DIVERGING with u = |d2| smaller than the true error): a DIVERGING or ZERO STEP row
gets NO "RESOLVED / NOT RESOLVED" statement but ``NOT_SHOWN``; its u is printed as a step size, not an error bound; the 2.3 statement is kept only in the json (``statement_2_3_superseded``), never rendered.  OSCILLATING keeps
u = max(|d1|, |d2|) and the test (half-range bound argument); CONVERGING is unchanged; every RESOLVED statement carries ``CAVEAT``.
N15 is a convergence point only, never a reported value.  T69's rho rule is unchanged and is reported by ``tools/l5tw_t69_mesh.py``.

Gates (T69's, applied to EACH side; a gate that fails is reported as failed and the numbers it guards are not read; nothing is written, an earlier OUT/mesh3_table.* is removed at the start):
the health files of N15, N20 and N30 are read FIRST (each the 6000-window file, HEALTHY, with ``new.run`` and ``ref.run``; README 2.3-A iv); then the long read and the nodal table of each side must record the same run, the health runs must be the tables' (``new.run``
the side's; for N15 and N30 ``ref.run`` the N20 run; the N20 file's ``ref.run`` is another run, recorded, not compared), the three runs must be pairwise distinct and the three pairs of table files pairwise different; then the mesh count of each side (N15 19803 / 19843, N20 33091 / 33138, N30 70681 / 70756), the CCBlade column of
each nodal table against its long read, every nodal gate of each side (a table recording no ``gates`` fails).  The strip identity and the omega consistency values of each side are reported, not judged.
Exit codes: 0 read, tables written; 3 an N15, N20 or N30 run NOT HEALTHY, its health file absent / unreadable / not the 6000-window one, or its runs missing or not the tables' (no row of any side enters the reading); 4 a gate failed (mesh count, CCBlade
column, nodal gate), two inputs are the same run or the same file, a long read / nodal table of a side records no run or two runs, a table or rigid file is absent or unreadable, or the row sets are refused (a row, or a (id, definition) pair, in only some of the
three tables, a duplicate row, a reference that differs between the tables by more than the T69 ``REF_TOL``).  A non-finite value in a table raises ValueError (no class for a non-measurement); an unreadable health file is exit 3.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_coupled as K  # noqa: E402
import l5tw_t68_inventory as INV  # noqa: E402
import l5tw_t69_mesh as M  # noqa: E402

MESHES = (15, 20, 30)  # README 2.3: N = 15, 20, 30, ordered by refinement
H = tuple(1.0 / n for n in MESHES)  # h = 1/N
H_EXACT = tuple(Fraction(1, n) for n in MESHES)  # the same, exact, for the upper guard
R_FINE = MESHES[2] / MESHES[1]  # r2 = 30 / 20 = 1.5, the base of the extrapolation
SAFETY = 1.25  # three-mesh GCI safety factor (Roache 1994; Celik et al. 2008)
P_RANGE = (0.5, 4.0)  # README 2.3 step 3: bisection interval and guard of the observed order
RESOLVED_FACTOR = 2.0  # README 2.3 step 5: RESOLVED AGAINST MESH iff |G| > 2 u
RESOLUTION_PP = C5.MESH_BAND_PP  # S5 / L185 (1): a D gap of at most this (0.2 pp) is not resolved
BISECTION_STEPS = 200
RESIDUAL_TOL = 1e-12  # relative residual of g(p) = d1 / d2 asserted after the bisection
D_IDS = M.D_IDS
SIDES = ("n15", "n20", "n30")
COUNTS = {"n15": (19803, 19843), "n20": (33091, 33138), "n30": M.N30_COUNTS}  # nodes, elements of the fluid coupling subset (README 1.1)
OUT_NAMES = ("mesh3_table.md", "mesh3_table.json")
# README 2.3-A (amendment of the pre-set reading, written before any N15 / N30 number was read; review finding F1): the texts
NOT_SHOWN = "NOT SHOWN: the three meshes do not bound the discretisation error (non-converging by README 2.3, or order <= 1 with equal steps in 1/N)"
CAVEAT = "three meshes, asymptotic range not proven, time-averaging noise of the 54-60 s means not in u"
STEP_LABEL = "step size, not an error bound"
OSCILLATING_LABEL = "max step: half-range bound argument (alternating sequence assumed, not shown)"
GCI_LABEL = "fine-grid GCI, Fs = 1.25 (Celik et al. 2008; Roache 1994)"
NO_EXTRAPOLATION_LABEL = "max step (extrapolation NOT SHOWN), not the GCI"
NOT_BOUNDED = ("DIVERGING", "ZERO STEP")  # README 2.3-A (i): same sign with |d2| >= |d1|, or a zero step: no statement against the mesh


class RowSetRefusal(ValueError):
    """The three tables do not hold the same rows, a row is duplicated, or a reference differs between them (README 2.2: exit 4)."""


class InputUnreadable(Exception):
    """A table file of a side is absent or not JSON (exit 4)."""


def g(p, h=H):
    """``g(p) = (h1^p - h2^p) / (h2^p - h3^p)``: the ratio d1 / d2 of ``q(h) = q_inf + C h^p`` on the three meshes (exact when ``h`` is :data:`H_EXACT` and ``p`` an int)."""
    return (h[0] ** p - h[1] ** p) / (h[1] ** p - h[2] ** p)


G_LOWER = g(P_RANGE[0])
G_UPPER = g(int(P_RANGE[1]), H_EXACT)  # exactly 35 / 13


def observed_order(ratio: float) -> float:
    """The root of ``g(p) = ratio`` on :data:`P_RANGE` by bisection (``g`` is strictly increasing); the residual is asserted."""
    lo, hi = P_RANGE
    for _ in range(BISECTION_STEPS):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g(mid) < ratio else (lo, mid)
    p = 0.5 * (lo + hi)
    residual = abs(g(p) - ratio)
    if not residual <= RESIDUAL_TOL * abs(ratio):
        raise RuntimeError(f"bisection residual |g({p}) - {ratio}| = {residual:.3e} exceeds {RESIDUAL_TOL:g} relative: the ratio is not bracketed by {P_RANGE}")
    return p


def step_class(d1: float, d2: float) -> str:
    """README 2.3 step 2, a function of the signs and moduli of d1, d2 only."""
    if d1 == 0.0 or d2 == 0.0:
        return "ZERO STEP"
    if (d1 > 0.0) != (d2 > 0.0):
        return "OSCILLATING"
    return "CONVERGING" if abs(d2) < abs(d1) else "DIVERGING"


def three_mesh(q15: float, q20: float, q30: float) -> dict:
    """README 2.3 steps 1-4 on one row: differences, class, and for CONVERGING rows with the ratio inside the guard ``p``, ``q_inf`` and ``u``; every other row has ``u = max(|d1|, |d2|)`` and no ``p`` / ``q_inf``."""
    K._finite(q15=q15, q20=q20, q30=q30)
    d1, d2 = q20 - q15, q30 - q20
    cls = step_class(d1, d2)
    out = {"d1": d1, "d2": d2, "d1_over_d2": None if d2 == 0.0 else d1 / d2, "class": cls, "p": None, "q_inf": None, "extrapolation": f"NOT SHOWN: no observed order for a {cls} row",
           "u": max(abs(d1), abs(d2))}
    if cls != "CONVERGING":
        return out
    ratio = Fraction(d1) / Fraction(d2)
    if not G_LOWER <= ratio <= G_UPPER:
        out["extrapolation"] = f"NOT SHOWN: d1 / d2 = {float(ratio):.4g} is outside [g({P_RANGE[0]:g}), g({P_RANGE[1]:g})] = [{G_LOWER:.4g}, {float(G_UPPER):.4g}]"
        return out
    p = observed_order(float(ratio))
    span = R_FINE**p - 1.0
    return out | {"p": p, "q_inf": q30 + d2 / span, "extrapolation": "SHOWN", "u": SAFETY * abs(d2) / span}


def u_label(e: dict) -> str:
    """What ``u`` is for the class of the row (README 2.3-A): a step size for DIVERGING / ZERO STEP, the half-range bound for OSCILLATING, the fine-grid GCI for CONVERGING with the extrapolation shown."""
    if e["class"] in NOT_BOUNDED:
        return STEP_LABEL
    if e["class"] == "OSCILLATING":
        return OSCILLATING_LABEL
    return GCI_LABEL if e["p"] is not None else NO_EXTRAPOLATION_LABEL


def _key(r: dict) -> tuple[str, str]:
    return M._key(r)


def build(rows15: list[dict], rows20: list[dict], rows30: list[dict]) -> list[dict]:
    """One entry per row of the N20 table, in its order: the three values, README 2.3 steps 1-4 and, for a row RED against q0 at N20 in its reported definition, step 5 (G, RESOLVED / NOT RESOLVED AGAINST MESH, sub-flags)."""
    tables = {"n15": rows15, "n20": rows20, "n30": rows30}
    for side, rows in tables.items():
        keys = [_key(r) for r in rows]
        dup = sorted({k for k in keys if keys.count(k) > 1})
        if dup:
            raise RowSetRefusal(f"duplicate (id, definition) rows in the {side.upper()} table: {dup}")
    sets = {side: {_key(r) for r in rows} for side, rows in tables.items()}
    if not sets["n15"] == sets["n20"] == sets["n30"]:
        missing = sorted((sets["n15"] | sets["n20"] | sets["n30"]) - (sets["n15"] & sets["n20"] & sets["n30"]))
        raise RowSetRefusal(f"the N15, N20 and N30 tables hold different rows: {missing} (row {missing[0][0]}); a row is never filled")
    by = {side: {_key(r): r for r in rows} for side, rows in tables.items()}
    out = []
    for a in rows20:
        rows = {side: by[side][_key(a)] for side in SIDES}
        for side, r in rows.items():
            K._finite(**{f"{side}_{k}": r[k] for k in ("ours", *INV.SETS)})
        for s in INV.SETS:
            for x, y in (("n15", "n20"), ("n20", "n30"), ("n15", "n30")):
                if abs(rows[x][s] - rows[y][s]) > M.REF_TOL * max(abs(rows[x][s]), 1.0):
                    raise RowSetRefusal(f"row {a['id']} ({a['definition']}): the {s} reference differs between the {x.upper()} and {y.upper()} tables ({rows[x][s]} against {rows[y][s]})")
        q15, q20, q30 = (rows[side]["ours"] for side in SIDES)
        e = three_mesh(q15, q20, q30)
        red = a["definition"] != INV.DEF_DIAG and a["verdict_q0"] == "RED"
        q0 = a["q0"]
        row = {"id": a["id"], "name": a["name"], "unit": a["unit"], "definition": a["definition"], "q15": q15, "q20": q20, "q30": q30, **e, "refs": {s: a[s] for s in INV.SETS},
               "colour_q0_n20_diagnostic": a["verdict_q0"], "rel_q0_n20": a["rel_q0"], "u_label": u_label(e), "in_red_set": red, "statement": None, "statement_2_3_superseded": None, "d_gaps": None}
        if a["id"] in D_IDS:
            gaps = {side: rows[side]["ours"] - q0 for side in SIDES}
            row["d_gaps"] = {"unit": "pp", "resolution_pp": RESOLUTION_PP, "gap": gaps, "above_resolution": {side: abs(v) > RESOLUTION_PP for side, v in gaps.items()}}
        if red:
            G = q30 - q0
            s6_change, s6_unit, s6_inside = M.s6(a["id"], q20, q30)
            resolved = abs(G) > RESOLVED_FACTOR * e["u"]
            stmt = {"G": G, "sign": "+" if G > 0 else ("-" if G < 0 else "0"), "two_u": RESOLVED_FACTOR * e["u"], "resolved": resolved,
                    "text": "RESOLVED AGAINST MESH" if resolved else "NOT RESOLVED AGAINST MESH", "caveat": CAVEAT if resolved else None,
                    "q30_vs_q20": M.classify(q20 - q0, e["d2"])["direction"] if q20 != q0 else None,
                    "s6_n20_n30": {"change": s6_change, "unit": s6_unit, "inside": s6_inside}}
            if e["class"] in NOT_BOUNDED:  # README 2.3-A (i): the step-5 statement of 2.3 is kept in the record as superseded and is never rendered
                row["statement_2_3_superseded"] = {k: stmt[k] for k in ("two_u", "resolved", "text")} | {"note": "superseded by README 2.3-A (i); not a statement"}
                stmt = stmt | {"two_u": None, "resolved": None, "text": NOT_SHOWN, "caveat": None}
            row["statement"] = stmt
        out.append(row)
    return out


def require_healthy_side(path: Path, side: str) -> dict:
    """T69's health check (6000-window file, HEALTHY) for the run of ``side``; a file that cannot be read is NOT HEALTHY too (no verdict can be shown)."""
    S = side.upper()
    tail = f"the {S} rows are not used for the three-mesh reading"
    try:
        return M.require_healthy(path)
    except M.NotHealthy as e:
        raise M.NotHealthy(f"{S}: " + str(e).replace("the N30 rows are not used for the mesh reading", tail)) from None
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise M.NotHealthy(f"{S}: NOT HEALTHY ({path}): the health file cannot be read ({type(e).__name__}: {e}); {tail}") from None


def input_runs(health: dict[str, Path], nodal: dict[str, dict], rebase: dict[str, Path]) -> dict:
    """The run recorded by each input (None where absent): the two health files' ``new.run`` / ``ref.run``, each nodal table's ``run``, each long read's run."""
    runs = {}
    for side, path in health.items():
        runs[f"health_{side}_new"], runs[f"health_{side}_ref"] = M.health_runs(path)
    for side in SIDES:
        runs[f"{side}_nodal"], runs[f"{side}_long"] = nodal[side].get("run"), M.long_read_run(rebase[side])
    return runs


def require_table_runs(runs: dict) -> None:
    """Long read and nodal table of each side record a run and the same one (:class:`M.RunMismatch`)."""
    for side in SIDES:
        nod, lng = runs[f"{side}_nodal"], runs[f"{side}_long"]
        if nod is None or lng is None:
            raise M.RunMismatch(f"{side.upper()}: the {'nodal table' if nod is None else 'long read (report.json base.runs.n20.run_dir)'} records no run (nodal table run {nod}, long read {lng})")
        if not M._same(nod, lng):
            raise M.RunMismatch(f"{side.upper()}: the nodal table (run) is of run {nod}, the long read (report.json base.runs.n20.run_dir) of run {lng}")


def require_health_runs(runs: dict) -> None:
    """The health files' ``new.run`` are their tables' run; the ``ref.run`` of N15 and N30 is the N20 tables' (the N20 file's own ``ref.run`` is another run, recorded not compared; README 2.3-A iv) (:class:`M.NotHealthy`);
    the tables agree among themselves when this is called."""
    for side in SIDES:
        checks = [(f"health_{side}_new", f"{side}_nodal", "new.run")]
        if side != "n20":
            checks.append((f"health_{side}_ref", "n20_nodal", "ref.run"))
        for key, table, what in checks:
            if runs[key] is None:
                raise M.NotHealthy(f"{side.upper()}: NOT HEALTHY: the health file records no {what}: it cannot be shown to belong to the {table[:3].upper()} tables")
            if not M._same(runs[key], runs[table]):
                raise M.NotHealthy(f"{side.upper()}: NOT HEALTHY: the health file's {what} is {runs[key]}, the {table[:3].upper()} tables are of run {runs[table]}; the health verdict is not that of the run read")


def require_distinct(runs: dict, files: dict[str, tuple[Path, Path]]) -> None:
    """The three runs are pairwise distinct and no two sides read the same table file (:class:`M.NotDistinct`)."""
    pairs = [("n15", "n20"), ("n15", "n30"), ("n20", "n30")]
    for x, y in pairs:
        if M._same(runs[f"{x}_nodal"], runs[f"{y}_nodal"]):
            raise M.NotDistinct(f"the {x.upper()} and {y.upper()} tables record the same run {runs[f'{x}_nodal']}: they are not two meshes")
        same = [str(b) for a, b in zip(files[x], files[y], strict=True) if M._same(str(a), str(b))]
        if same:
            raise M.NotDistinct(f"the {y.upper()} table file is the {x.upper()} table file: {same}")


def mesh_gate(rigid_json: Path, expected: tuple[int, int]) -> dict:
    """G-M of one side: the rigid twin prints the node / element count of the side's fluid coupling subset (README 1.1); an unreadable twin fails the gate."""
    try:
        d = json.loads(Path(rigid_json).read_text())
        got = (d["nodes"], d["elements"])
    except (OSError, ValueError, KeyError, TypeError) as e:
        return {"nodes": None, "elements": None, "expected": list(expected), "pass": False, "error": f"{type(e).__name__}: {e}"}
    return {"nodes": got[0], "elements": got[1], "expected": list(expected), "pass": got == expected}


def _load(path: Path, what: str) -> dict:
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError) as e:
        raise InputUnreadable(f"{what} {path} cannot be read ({type(e).__name__}: {e})") from None


def render_runs(runs: dict) -> list[str]:
    L = []
    for side in ("n15", "n30"):
        L.append(f"{side.upper()}: health new.run {runs[f'health_{side}_new']}; health ref.run {runs[f'health_{side}_ref']} (the N20 run); nodal table {runs[f'{side}_nodal']}; long read {runs[f'{side}_long']}.")
    L.append(f"N20: health new.run {runs['health_n20_new']}; health ref.run {runs['health_n20_ref']} (the reference of the N20 health file, not the one of the N15 / N30 files, whose reference is the N20 run); "
             f"nodal table {runs['n20_nodal']}; long read {runs['n20_long']}.")
    return L


def render_reported(reported: dict) -> list[str]:
    """Header lines of the reported gates of each side (T69's wording)."""
    L = []
    f = lambda v: "not recorded" if v is None else f"{v:.3e}"  # noqa: E731
    for side in SIDES:
        r = reported[side]
        g_ = r[K.LEVER_SPLIT_GATE]
        L.append(f"Strip identity of the {side.upper()} nodal table (lever split guard, reported, not a refusal): " + ("not recorded" if g_ is None else K.strip_identity_text(g_)) + ".")
        L.append(f"Consistency values of the {side.upper()} nodal table (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = {f(r['omega_rigid'])}; flexible power / (omega x blades x torque) - 1 = "
                 f"{f(r['flex_power_over_omega_blades_torque'])}.")
    return L


def _n(x: float) -> str:
    return f"{x:+.4g}"


def _result(st: dict) -> str:
    """The statement of a RED row as printed: RESOLVED carries its caveat (README 2.3-A iii)."""
    return f"{st['text']} ({st['caveat']})" if st["caveat"] else st["text"]


def render(rows: list[dict], runs: dict, reported: dict) -> str:
    L = ["# L5 T70: three meshes N15 / N20 / N30, S5 rows (README logs/l5_twoway/t70/README.md section 2.3)", "",
         ("Three meshes, h = 1/N (N = 15, 20, 30).  The asymptotic range is NOT proven: a CONVERGING class with p in [0.5, 4] is necessary, not sufficient.  N15 is a convergence point only, never a reported value: no N15 number or colour is a verdict.  "
          "T69's rho rule (X = 0.25) is unchanged and is reported by tools/l5tw_t69_mesh.py (N20-N30); neither reading replaces the other."), "",
         f"Constants (README 2.3): safety factor {SAFETY}, observed order searched on [{P_RANGE[0]:g}, {P_RANGE[1]:g}] (guard g({P_RANGE[0]:g}) <= d1/d2 <= g({P_RANGE[1]:g}) = 35/13), RESOLVED AGAINST MESH iff |G| > {RESOLVED_FACTOR:g} u, G = q30 - q0.", "",
         (f"README 2.3-A (amendment, before any N15 / N30 number was read): a DIVERGING or ZERO STEP row gets no RESOLVED / NOT RESOLVED statement ({NOT_SHOWN}) and its u is a {STEP_LABEL}; "
          "an OSCILLATING row keeps u = max(|d1|, |d2|) and the test (half-range bound argument); a CONVERGING row is unchanged (fine-grid GCI); every RESOLVED statement carries the caveat: " + CAVEAT + "."), "",
         "Runs (as recorded):", *[f"* {x}" for x in render_runs(runs)], "",
         "Reported gates, not judged (G-N): the strip identity and the omega consistency values of each side.", "", *render_reported(reported), "",
         (f"D1-D3 (S5, user decision L185 (1)): judged by attribution, no PASS / RED verdict: the gap to q0 in pp at each mesh, a gap of at most {RESOLUTION_PP:g} pp is not resolved.  "
          "The 5 % relative colour is printed only in the column labelled diagnostic."), "",
         "## Arithmetic, every row (row unit; D rows pp; 4 significant digits)", "",
         "| id | definition | q15 (point only) | q20 | q30 | d1 | d2 | d1/d2 | class | p | q_inf | u | u is | N20 5 % colour vs q0 (diagnostic) |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        ratio = "-" if r["d1_over_d2"] is None else f"{r['d1_over_d2']:.4g}"
        p, qi = ("-", "-") if r["p"] is None else (f"{r['p']:.4g}", _n(r["q_inf"]))
        L.append(f"| {r['id']} | {r['definition']} | {_n(r['q15'])} | {_n(r['q20'])} | {_n(r['q30'])} | {_n(r['d1'])} | {_n(r['d2'])} | {ratio} | {r['class']} | {p} | {qi} | {r['u']:.4g} | {r['u_label']} | {r['colour_q0_n20_diagnostic']} |")
    L += ["", "p and q_inf are printed only where the extrapolation is SHOWN; otherwise: " + "; ".join(f"{r['id']} ({r['definition']}) {r['extrapolation']}" for r in rows if r["p"] is None), "",
          "## Rows RED against q0 at N20 in the reported definition (the T69 set): the gap against the mesh uncertainty", "",
          "| id | definition | G = q30 - q0 | sign | 2u | result | q30 vs q20 (toward / away from q0) | S6 N20 -> N30 |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        s = r["statement"]
        if s is not None:
            s6 = s["s6_n20_n30"]
            L.append(f"| {r['id']} | {r['definition']} | {_n(s['G'])} | {s['sign']} | {'-' if s['two_u'] is None else format(s['two_u'], '.4g')} | {_result(s)} | {s['q30_vs_q20']} | {s6['change']:+.3f} {s6['unit']} {'inside' if s6['inside'] else 'OUTSIDE'} |")
    L += ["", f"## D1-D3: the gap to q0 in pp at each mesh and whether it is above the {RESOLUTION_PP:g} pp resolution (S5)", "",
          "| id | definition | q15 - q0 | q20 - q0 | q30 - q0 | above resolution at N15 / N20 / N30 | README 2.3 result |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        d = r["d_gaps"]
        if d is not None:
            ab = " / ".join("yes" if d["above_resolution"][s] else "no" for s in SIDES)
            L.append(f"| {r['id']} | {r['definition']} | {_n(d['gap']['n15'])} pp | {_n(d['gap']['n20'])} pp | {_n(d['gap']['n30'])} pp | {ab} | {_result(r['statement']) if r['statement'] else '-'} |")
    return "\n".join(L) + "\n"


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    L5 = REPO / "logs/l5_twoway"
    defaults = {"n15_rebase": L5 / "t70/long/rebase/table.json", "n15_nodal": L5 / "t70/nodal/table.json", "n15_health": L5 / "t70/health.json", "n15_rigid": L5 / "t70/rigid_cone_N15_t70.json",
                "n20_rebase": L5 / "t64/long/rebase/table.json", "n20_nodal": L5 / "t65/table.json", "n20_health": L5 / "t64/health60.json", "n20_rigid": L5 / "t23/rigid_cone_N20_t23.json",
                "n30_rebase": L5 / "t69/long/rebase/table.json", "n30_nodal": L5 / "t69/nodal/table.json", "n30_health": L5 / "t69/health.json", "n30_rigid": L5 / "t69/rigid_cone_N30_t69.json"}
    for k, v in defaults.items():
        ap.add_argument("--" + k.replace("_", "-"), type=Path, default=v)
    ap.add_argument("--out", type=Path, default=L5 / "t70")
    return ap


def main(argv=None) -> int:
    a = parser().parse_args(argv)
    for name in OUT_NAMES:  # a refusal (or any failure) leaves no table of an earlier invocation behind
        if (a.out / name).exists():
            print(f"removing the earlier {a.out / name}", file=sys.stderr)
            (a.out / name).unlink()
    health = {"n15": a.n15_health, "n20": a.n20_health, "n30": a.n30_health}
    healthy = {}
    try:  # first: an unhealthy run has no tables to read
        for side, path in health.items():
            healthy[side] = require_healthy_side(path, side)
            for what, run in zip(("new.run", "ref.run"), M.health_runs(path), strict=True):
                if run is None:
                    raise M.NotHealthy(f"{side.upper()}: NOT HEALTHY ({path}): the health file records no {what}: it cannot be shown to be the run of the tables")
    except M.NotHealthy as e:
        print(e, file=sys.stderr)
        return 3
    rebase_path = {s: getattr(a, f"{s}_rebase") for s in SIDES}
    nodal_path = {s: getattr(a, f"{s}_nodal") for s in SIDES}
    try:
        rb = {s: _load(rebase_path[s], f"the {s.upper()} re-based table") for s in SIDES}
        nd = {s: _load(nodal_path[s], f"the {s.upper()} nodal table") for s in SIDES}
    except InputUnreadable as e:
        print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
        return 4
    reported = {s: M.reported_gates(nd[s]) for s in SIDES}
    runs = input_runs(health, nd, rebase_path)
    try:
        require_table_runs(runs)
    except M.RunMismatch as e:
        print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
        return 4
    try:
        require_health_runs(runs)
    except M.NotHealthy as e:
        print(e, file=sys.stderr)
        return 3
    try:
        require_distinct(runs, {s: (rebase_path[s], nodal_path[s]) for s in SIDES})
    except M.NotDistinct as e:
        print(f"gate failed: {e}; the numbers it guards are not read", file=sys.stderr)
        return 4
    ccb = {s: K.ccblade_gate(rb[s]["rows"], nd[s]) for s in SIDES}
    gates = {"health": healthy, "mesh": {s: mesh_gate(getattr(a, f"{s}_rigid"), COUNTS[s]) for s in SIDES}, "ccblade_column_vs_long_read": ccb, "ccblade_column_limit": K.CCB_GATE_LIMIT,
             "nodal_failed_gates": {s: M.nodal_failed_gates(nd[s]) for s in SIDES}}
    if not all(m["pass"] for m in gates["mesh"].values()) or any(v > K.CCB_GATE_LIMIT for v in ccb.values()) or any(gates["nodal_failed_gates"].values()):
        print(f"gate failed: {json.dumps({k: gates[k] for k in ('mesh', 'ccblade_column_vs_long_read', 'nodal_failed_gates')}, default=str)}; the numbers it guards are not read", file=sys.stderr)
        return 4
    try:
        rows = build(*(INV.build(rb[s]["rows"], nd[s]) for s in SIDES))
    except RowSetRefusal as e:
        print(f"row sets refused: {e}", file=sys.stderr)
        return 4
    rule = {"meshes": list(MESHES), "h": "1/N", "safety": SAFETY, "p_range": list(P_RANGE), "resolved_factor": RESOLVED_FACTOR, "resolution_pp": RESOLUTION_PP, "ref_tol": M.REF_TOL, "n15": "convergence point only"}
    md = render(rows, runs, reported)  # both documents are produced before either is written: a failure here leaves no file
    js = json.dumps({"rule": rule, "rows": rows, "gates": gates, "runs": runs, "reported_gates": reported}, indent=1, default=str)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "mesh3_table.json").write_text(js)
    (a.out / "mesh3_table.md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
