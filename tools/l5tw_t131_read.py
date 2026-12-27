"""L5 T131 reading (odd/tasks/l5-two-way.md T131, L287 / L288): the pre-set ``logs/l5_twoway/t131/README.md`` as code, written before any number of the two Zhou-configuration runs exists.

    B=logs/l5_twoway/t131                                                 (order; the compute steps are scripts/slurm/l5_t131_read.sbatch)
    scripts/aeroenv.sh python tools/l5tw_t131_read.py health --case zhou_n20     # the gates of README 4 -> B/zhou_n20/gates.json (exit 6 = not readable)
    #   STEP=rigid (core + rigid twin + ring read), STEP=read (report + T71's zhou_read.py) of the sbatch; each refuses a case ``ready`` refuses
    scripts/aeroenv.sh python tools/l5tw_t131_read.py table                      # login: B/result.json, B/table.md (one mesh or both)

No row, reference, band or class is defined here.  The rows Z1 - Z9 are the ``rows`` of ``logs/l5_twoway/t71/zhou_read.py`` (T71's script, run unedited on this task's run, twin and
folder); ``ROW_LABEL`` only names which of its rows is which Z id.  The class of a row is the ``verdict`` and the ``reading`` that script wrote (``l5tw_t5_core.verdict``, 5 %; the
spread of Zhou's two codes; resolved / not resolved at 0.2 pp for Z5 / Z6).  The S6 statement is ``l5tw_t5_core.mesh_band`` (1 %) / ``delta_band`` (0.2 pp).  The rigid twin is
``l5tw_t5_rigid.rigid_record`` (T71's rigid step) of the run's own ``case/fluid.yaml``; the gates are the functions T126 / T129 call (``l5tw_t107_read``, ``l5tw_t61_health``,
``l5tw_t126_read.estimator_gate``, ``l5tw_t129_read.log_gates``).  The only numbers of this file are the pre-set's (README 3): the classes known from T71 and the predicted gaps.

WHY NOT T71's chain as it is: ``scripts/slurm/l5_t71_read.sbatch`` and ``l5_t71_rigid.sbatch`` default SNAP to the T69 snapshot (pre-fix mesher), write into ``logs/l5_twoway/t71``,
and the rigid step's gate G-M and case comparison are N20 / run 11792251 only.  ``zhou_read.py`` itself takes the run, the output folder and the twin (``T71_RIGID``) and imports
``aeroelast`` from ``PYTHONPATH``: it is run as it is.  Its texts say "N20 (33091 ...)" and "T71" whatever it reads: ``table.md`` of this tool is the product, its ``zhou.md`` is not.

Readings of README 4 made here, on the strict side, before any number: (1) the pre-set names ``tools/l5tw_t61_health.py --windows 6000`` without its reference run; T126's is run
11790528 (coned), T71's the T32 run (same configuration): the health verdict must hold against BOTH.  (2) the case diff is the job's own line ending in ``True`` AND the check
repeated on the run's ``case/``.  (3) the fallback strips of the ``flat_cut`` line are listed; the Z9a label says whether the tip strip is one of them (then the BEM was fed the
ring there).  Strips that bracket 0.6 R / 0.8 R are T126's W rows, not Z rows: listed, not a gate here.

Z9a: the value is T71's read (per-window csv, last revolution: what the estimator of the run fed the BEM).  Beside it, labelled, the ring read and the ``flat_cut`` re-read of the
mean field of the snapshots 54 - 60 s (``means.npz``, the field Z7 / Z8 / Z9b / Z9c are read on), on the participant the twin was built with (one build).

``--stand-in`` (DRY VALIDATION ONLY, products under ``B/read_chain_check/``): T71's finished run 11792251 stands in for ``zhou_n20`` with T71's log names; there is no stand-in for
``zhou_n30``.  The rows must equal ``logs/l5_twoway/t71/zhou.json`` (1e-9 relative, exit 7 otherwise).  That run's ``fields.vtu`` were deleted on 2026-12-26: the stand-in copies
T71's stored ``means.npz`` instead of running the core step and feeds it to ``zhou_read.py``'s snapshot-spread block (an information column, zero by construction then).

T142 (L300, L320 b3; what this file adds to T71's rows since 2026-12-27, none of it a value or a class).  (1) SIGN: T71's stated rule is (ours - Zhou) / |Zhou|; the reader's
``pct`` (``l5tw_t5d_core.pct``, 100 (x / ref - 1)) has the opposite sign for a negative reference (Z5, Z6, Z8, Z8d, Z9a, Z9b, Z9c).  ``rule_rel_pct`` keeps the reader's magnitude
and takes the sign of ``ours - zhou``; the reader's own value stays in ``rel_pct_t71_reader``.  The reader and its products (``zhou.md`` / ``zhou.json`` of T71 and of each case
folder here) are not edited: they keep their historical sign.  (2) HEADER: the value compared is the paper's "Present" method; the ALM-GEBT value is the one in brackets.
(3) STATIONS: the reader drops slabs with fewer than 24 nodes, so the last slab of two meshes may be two stations (N20 z 116.792, N30 z 117.003).  Z9b / Z9c print the station of
each read (``main_reads.z_last`` of the reader's product) and, when the two differ by more than ``STATION_TOL_M``, no S6 statement is issued for them.

Exit codes: 0; 2 usage; 3 the pre-set hash moved; 5 aeroelast not imported from the snapshot; 6 a health gate or a product check failed, or no column is readable (no table is
written; ``refused.json`` says why); 7 stand-in identity broken, or the twin is not the corrected mesher's at the run's N.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import re
import runpy
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
BASE = REPO / "logs/l5_twoway/t131"
T71 = REPO / "logs/l5_twoway/t71"
T126 = REPO / "logs/l5_twoway/t126"
T128 = REPO / "logs/l5_twoway/t128"
ZHOU_READ = T71 / "zhou_read.py"
CASES = {"zhou_n20": 20, "zhou_n30": 30}
RUNS = {
    "zhou_n20": SCRATCH / "l5_twoway/t131/zhou_n20-11800873",
    "zhou_n30": SCRATCH / "l5_twoway/t131/zhou_n30-11800874",
}
STAND_IN_RUNS = {"zhou_n20": SCRATCH / "l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251"}
REF_T126 = SCRATCH / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528"  # T126 README 4 (2)
REF_T32 = SCRATCH / "l5_twoway/t32/n20_zhou00_grav_kgu_false-11782182"  # T71 README 5, G-H
REFS = {"t126_ref_11790528": REF_T126, "t71_ref_t32_11782182": REF_T32}
WINDOWS = 6000
#: which row of ``zhou_read.py`` is which Z id of T71 README 2 ("d" = the csv tip node, the diagnostic beside the axis read)
ROW_LABEL = {
    "Z1": "thrust MN, rigid twin (T71)",
    "Z2": "power MW, rigid twin",
    "Z3": "thrust MN, flexible (last-revolution mean)",
    "Z4": "power MW, flexible",
    "Z5": "flex-minus-rigid thrust % of rigid",
    "Z6": "flex-minus-rigid power % of rigid",
    "Z7": "tip flap m, BeamDyn-like axis read z 117",
    "Z7d": "tip flap m, tip node (csv Tip Disp Y)",
    "Z8": "tip edge m, axis read z 117 (BD frame)",
    "Z8d": "tip edge m, tip node (csv Tip Disp X, sign flipped)",
    "Z9a": "tip torsion deg, production tip strip (r 120.97)",
    "Z9b": "tip torsion deg, rigid-slab, extrapolated to z 117",
    "Z9c": "tip torsion deg, rigid-slab, last slab (no extrapolation)",
}
DELTA_ROWS = ("Z5", "Z6")
#: T71's stated rule for the relative difference of a row (T142; the reader's ``pct`` prints the opposite sign for a negative reference)
RULE = "(ours - Zhou) / |Zhou|"
REFERENCE_HEAD = "Zhou Present (ALM-GEBT in brackets)"
#: the rows read on the last rigid slab (or continued from the last two): their station is the reader's ``main_reads.z_last``
STATION_ROWS = ("Z9b", "Z9c")
#: two last slabs further apart than a tenth of the reader's 0.5 m slab are two stations (the same slab on two meshes: about 1 mm)
STATION_TOL_M = 0.05
#: README 3: the classes known from T71 that the prediction carries, and the predicted gaps [pp]
PREDICTED_CLASS = {
    "Z1": "PASS",
    "Z2": "PASS",
    "Z3": "PASS",
    "Z4": "PASS",
    "Z7": "PASS",
    "Z8": "RED",
}
PREDICTED_GAP_PP = {"Z5": 1.9, "Z6": 1.7}
PREDICTION_WITHIN_PP = 0.2
IDENTITY_RTOL = 1e-9  # stand-in rows against T71's stored rows (l5tw_t107_read.IDENTITY_RTOL)
NODE_TOL_M = (
    1e-5  # l5tw_t126_read post: the field's reference points against the participant's nodes
)
EXIT_PRESET, EXIT_IMPORT, EXIT_REFUSED, EXIT_IDENTITY = 3, 5, 6, 7
NOT_FINISHED = "run not finished"
_T71_DIFF = re.compile(r"^case diff OK: ", re.M)


@dataclass(frozen=True)
class Mode:
    """Where a reading looks: the task itself, or the dry validation on T71's run."""

    stand_in: bool

    @property
    def base(self) -> Path:
        return BASE / "read_chain_check" if self.stand_in else BASE

    @property
    def task(self) -> str:
        return "T71" if self.stand_in else "T131"

    @property
    def logs(self) -> Path:
        return T71 if self.stand_in else BASE

    @property
    def estimator(self) -> str:
        return "ring" if self.stand_in else "flat_cut"

    def run(self, case: str) -> Path | None:
        return (STAND_IN_RUNS if self.stand_in else RUNS).get(case)


def load(path: Path):
    return json.loads(Path(path).read_text())


def write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------- pure
def t71_log_gates(slurm: str, same_case: bool) -> list[dict]:
    """Stand-in only: T71 README 5 G-C as its job printed it (``T71 PROOF OK``, ``case diff OK``)."""
    lines = slurm.splitlines()
    return [
        {
            "name": "SLURM log: both participants exit 0",
            "pass": any(ln.startswith("fluid exit 0, solid exit 0") for ln in lines),
        },
        {"name": "in-job proof T71 PROOF OK", "pass": "T71 PROOF OK" in lines},
        {
            "name": "case = the dry look's case (cmp) and the job's case diff OK line",
            "pass": bool(same_case) and _T71_DIFF.search(slurm) is not None,
        },
    ]


def health_both(verdicts: dict[str, dict], t_end: dict[str, float]) -> dict:
    """README 4 as read here: the T61 verdict and the drift must hold against every reference run, with t_end 60 s."""
    ok = {k: bool(v["pass"] and abs(t_end[k] - 60.0) < 1e-6) for k, v in verdicts.items()}
    return {
        "name": "health (T61 verdict and drift) against the T126 reference AND the T71 reference",
        "pass": bool(ok) and all(ok.values()),
        "per_reference": ok,
        "verdicts": verdicts,
    }


def estimator_listing(gate: dict, n_strips: int, estimator: str) -> dict:
    """README 4: the ``flat_cut`` line and its fallback strips, listed; what the tip strip (Z9a) was fed with."""
    fallback = list(gate["fallback_strips"])
    tip = n_strips - 1
    fed = (
        "ring"
        if estimator == "ring"
        else "ring (fallback strip)"
        if tip in fallback
        else "flat_cut"
    )
    return gate | {
        "name": f"{estimator} line of fluid.log, fallback strips listed",
        "tip_strip": tip,
        "tip_strip_fed_by": fed,
        "w_rows_bracketed_by_fallback_not_a_gate_here": gate["blocked_rows"],
    }


def rows_by_id(zhou: dict) -> dict[str, dict]:
    """The rows of ``zhou_read.py`` under their Z ids; every label must be there exactly once."""
    out = {}
    for zid, label in ROW_LABEL.items():
        hit = [r for r in zhou["rows"] if r["q"] == label]
        if len(hit) != 1:
            raise ValueError(f"{zid}: {len(hit)} rows labelled {label!r} in the Zhou read")
        out[zid] = hit[0]
    return out


def row_class(row: dict) -> str:
    """T71's own class of a row: the verdict its script wrote and, for a Table 4 row, its spread reading."""
    return row["verdict"] + (f"; {row['reading']}" if row.get("reading") else "")


def rule_rel_pct(row: dict) -> float:
    """The relative difference of a row under T71's stated rule, ``RULE``: the reader's magnitude, the sign of ``ours - zhou``."""
    return math.copysign(abs(row["rel_pct"]), row["ours"] - row["zhou"])


def station_of(zhou: dict) -> float | None:
    """z [m] of the last slab the reader kept on that mesh (``None``: a product that does not say)."""
    z = (zhou.get("main_reads") or {}).get("z_last")
    return None if z is None else float(z)


def station_statement(zid: str, mesh: dict, stations: dict[str, float | None] | None) -> dict:
    """``mesh`` as it is, or without its S6 statement when a ``STATION_ROWS`` row was read at two different stations."""
    z = [(stations or {}).get(c) for c in CASES]
    if zid not in STATION_ROWS or None in z or abs(z[1] - z[0]) <= STATION_TOL_M:
        return mesh
    return mesh | {
        "s6": None,
        "s6_inside": None,
        "different_stations": True,
        "stations_z_m": z,
        "difference_of_the_two_reads": mesh["s6"],
        "note": "two stations, not a mesh sensitivity: no S6 statement (L300)",
    }


def mesh_statement(zid: str, v20: float, v30: float) -> dict:
    """N30 minus N20 and the S6 statement: 0.2 pp on the deltas (Z5, Z6), 1 % of the N30 value on the others."""
    import l5tw_t5_core as C5

    if zid in DELTA_ROWS:
        d, word = C5.delta_band(v20, v30)
        return {
            "n30_minus_n20": v30 - v20,
            "s6": abs(d),
            "s6_unit": "pp",
            "s6_limit": C5.MESH_BAND_PP,
            "s6_inside": word == "CONVERGED",
        }
    d, word = C5.mesh_band(v20, v30)
    return {
        "n30_minus_n20": v30 - v20,
        "s6": abs(d),
        "s6_unit": "%",
        "s6_limit": C5.MESH_BAND_PCT,
        "s6_inside": word == "CONVERGED",
    }


def prediction(col: dict[str, dict]) -> dict:
    """README 3: HIT = the class known from T71 for Z1 - Z4, Z7, Z8 and the Z5 / Z6 gaps within 0.2 pp of the predicted; MISS otherwise, with its size."""
    items = []
    for zid, want in PREDICTED_CLASS.items():
        r = col[zid]
        items.append(
            {
                "row": zid,
                "predicted": want,
                "measured": r["verdict"],
                "rel_pct": rule_rel_pct(r),
                "hit": r["verdict"] == want,
            }
        )
    for zid, want in PREDICTED_GAP_PP.items():
        miss = col[zid]["pp"] - want
        items.append(
            {
                "row": zid,
                "predicted": want,
                "measured": col[zid]["pp"],
                "miss_pp": miss,
                "hit": abs(miss) <= PREDICTION_WITHIN_PP + 1e-12,
            }
        )
    return {
        "hit": all(i["hit"] for i in items),
        "word": "HIT" if all(i["hit"] for i in items) else "MISS",
        "items": items,
        "misses": [i["row"] for i in items if not i["hit"]],
    }


def column_state(
    requested: bool, gates: dict | None, why: list[str], job: dict
) -> tuple[str, list[str]]:
    """``(state, reasons to refuse the whole table)`` of one mesh column.  A requested run that is finished must be readable."""
    if not job[
        "pass"
    ]:  # whatever an early health read left behind: a run in flight is not a failed run
        return f"{NOT_FINISHED} (job {job['job']}: {job['state']})", []
    if gates is None:
        return (
            ("not read", [f"job {job['job']} is COMPLETED 0:0 but has no health read"])
            if requested
            else ("not requested", [])
        )
    if why:
        return "health gate failed: none of its rows is read", (why if requested else [])
    return ("read" if requested else "not requested"), []


def product_checks(
    run: Path,
    gates: dict,
    rigid: dict,
    report: dict,
    zhou: dict,
    stamp: dict,
    files: dict[str, str],
    n: int,
) -> dict:
    """That every product is of that run, that case, that mesh and the twin built by the rigid step."""
    twin = zhou["rigid_t71"]
    line = gates.get("estimator_line") or ""
    m = re.search(r"of (\d+) strips", line)
    return {
        "long read is of the run": Path(report["base"]["runs"]["n20"]["run_dir"]).resolve() == run,
        "read stamp is of the run": Path(stamp["run"]).resolve() == run,
        "products unchanged since the read step": all(
            stamp["sha256"].get(k) == v for k, v in files.items()
        ),
        "twin is of the run's own case/fluid.yaml": Path(rigid["yaml"]).resolve()
        == (run / "case/fluid.yaml").resolve(),
        "twin of the Zhou read = this twin": all(
            twin[k] == rigid[k] for k in ("nodes", "elements", "thrust_N", "torque_Nm", "power_W")
        ),
        "mesh of the run = mesh of the twin": gates.get("coupling_mesh")
        == [rigid["nodes"], rigid["elements"]],
        "twin built at the run's N on the frozen snapshot, corrected mesher": bool(
            rigid["chord_divisions"] == [n, n] and not rigid["failed_checks"]
        ),
        "strips of the estimator line = strips of the twin": m is None
        or int(m.group(1)) == len(rigid["r_m"]),
    }


def zhou_config_problems(fluid: dict, solid: dict) -> list[str]:
    """The Zhou configuration of T71 / README 2: tilt 0, precone 0, no ``cone_structure``, gravity on, no follower key."""
    bem = fluid["bem"]
    bad = [f"{k} = {bem.get(k)!r}" for k in ("tilt", "precone") if bem.get(k) != 0.0]
    bad += ["cone_structure present"] if "cone_structure" in bem else []
    bad += [f"{k} set" for k in ("deformed_load_direction", "deformed_moment_axis") if bem.get(k)]
    g = solid["solver"]["rotor"].get("gravity")
    return bad + ([] if g and g[2] == -9.81 else [f"gravity = {g!r}"])


def mesher_checks(rec: dict, t128_twin: dict, src_root: Path) -> dict:
    """The twin's mesh is the corrected mesher's at this N: frozen-snapshot imports, the mesher file of T128's twin (corrected, f7f18809) and its mesh size."""
    inside = all(
        Path(f).resolve().is_relative_to(Path(src_root).resolve()) for f in rec["imports"].values()
    )
    return {
        "every module imported from the snapshot": inside,
        "gmsh_skin.py = the file of T128's corrected-mesher twin": rec["gmsh_skin_sha256"]
        == t128_twin["gmsh_skin_sha256"],
        "nodes / elements = T128's corrected-mesher twin at this N": [rec["nodes"], rec["elements"]]
        == [t128_twin["nodes"], t128_twin["elements"]],
    }


def ring_beside(part, X, U, tol: float = NODE_TOL_M) -> dict:
    """The ring read and the ``flat_cut`` read of every strip on one field (``l5tw_t126_read`` post: the participant's own functions)."""
    import numpy as np
    from scipy.spatial import cKDTree

    dist, j = cKDTree(np.asarray(X, float)).query(np.asarray(part._ref_coords, float))
    ok = bool(dist.max() <= tol and len(np.unique(j)) == len(j))
    out = {
        "nodes": {"pass": ok, "max_distance_m": float(dist.max()), "tolerance_m": tol, "n": len(j)}
    }
    if not ok:
        return out | {"pass": False}
    Um = np.asarray(U, float)[j]
    table = part._section_kinematics_table(Um)
    deg = lambda v: None if v is None else float(np.degrees(v))  # noqa: E731
    ks = range(len(part._ref_r))
    ring = [
        deg(part._section_rotation(Um, np.asarray(part._strip_ring_indices[k]), table)) for k in ks
    ]
    cut = [deg(part._strip_rotation(Um, k, table)) for k in ks]
    return out | {
        "pass": True,
        "strip_ring_deg": ring,
        "strip_flat_cut_deg": cut,
        "flat_cut_fallback_strips": [int(k) for k in part.flat_cut_fallback_strips],
        "tip_ring_deg": ring[-1],
        "tip_flat_cut_deg": cut[-1],
    }


def z9a_beside(gates: dict, ring: dict | None, value: float) -> dict:
    """The label of Z9a and the two re-reads of the snapshot field beside it."""
    out = {
        "fed_by": gates["tip_strip_fed_by"],
        "value_definition": "per-window csv, last whole revolution: the twist the run's estimator fed the BEM at the outermost strip",
    }
    if not ring or not ring.get("pass"):
        return out | {
            "ring_read_deg": None,
            "ring_read": "not read: " + (ring or {}).get("why", "no ring product of this field"),
        }
    return out | {
        "ring_read_deg": ring["tip_ring_deg"],
        "flat_cut_reread_deg": ring["tip_flat_cut_deg"],
        "ring_minus_flat_cut_deg": ring["tip_ring_deg"] - ring["tip_flat_cut_deg"],
        "csv_minus_reread_of_the_feeding_estimator_deg": value
        - (ring["tip_flat_cut_deg"] if out["fed_by"] == "flat_cut" else ring["tip_ring_deg"]),
        "field": "mean of the snapshots 54 / 56 / 58 / 60 s (means.npz); information, no class",
    }


def build_rows(
    cols: dict[str, dict[str, dict]],
    stored: dict[str, dict],
    stations: dict[str, float | None] | None = None,
) -> list[dict]:
    """One entry per Z row: T71's stored value and class, each read column, the change against T71, N30 minus N20 when both are read.

    ``rel_pct`` follows ``RULE``; ``stations`` (case, or ``"t71"`` -> z of the last slab) is printed on the ``STATION_ROWS``."""
    stations = stations or {}
    out = []
    for zid in ROW_LABEL:
        s = stored[zid]
        e = {
            "id": zid,
            "row": s["q"],
            "zhou": s["zhou"],
            "zhou_alm_gebt": s.get("alm"),
            "diagnostic": zid.endswith("d"),
            "t71": {
                "ours": s["ours"],
                "rel_pct": rule_rel_pct(s),
                "rel_pct_t71_reader": s["rel_pct"],
                "pp": s.get("pp"),
                "class": row_class(s),
            },
            "columns": {},
        }
        for case, col in cols.items():
            r = col[zid]
            if abs(r["zhou"] - s["zhou"]) > 1e-12:
                raise ValueError(
                    f"{zid}: the reference moved ({r['zhou']} against T71's {s['zhou']})"
                )
            e["columns"][case] = {
                "ours": r["ours"],
                "rel_pct": rule_rel_pct(r),
                "rel_pct_t71_reader": r["rel_pct"],
                "pp": r.get("pp"),
                "class": row_class(r),
                "minus_t71": r["ours"] - s["ours"],
                "class_differs_from_t71": row_class(r) != row_class(s),
            }
            if zid in STATION_ROWS and stations.get(case) is not None:
                e["columns"][case]["station_z_m"] = stations[case]
        if zid in STATION_ROWS and stations.get("t71") is not None:
            e["t71"]["station_z_m"] = stations["t71"]
        if len(cols) == len(CASES):
            v20, v30 = (e["columns"][c]["ours"] for c in CASES)
            e["mesh"] = station_statement(zid, mesh_statement(zid, v20, v30), stations) | {
                "class_differs_between_meshes": e["columns"]["zhou_n20"]["class"]
                != e["columns"]["zhou_n30"]["class"]
            }
        out.append(e)
    return out


def identity(rows: list[dict], case: str) -> dict:
    """Stand-in: the largest relative difference of a row against T71's stored row."""
    rel = {e["id"]: abs(e["columns"][case]["minus_t71"]) / abs(e["t71"]["ours"]) for e in rows}
    worst = max(rel, key=rel.get)
    same_class = not any(e["columns"][case]["class_differs_from_t71"] for e in rows)
    return {
        "largest_relative_difference": rel[worst],
        "row": worst,
        "rtol": IDENTITY_RTOL,
        "classes_equal": same_class,
        "pass": bool(rel[worst] <= IDENTITY_RTOL and same_class),
        "per_row": rel,
    }


def _g(x, spec: str = "+.4f") -> str:
    return "" if x is None else format(x, spec)


def _at(x: dict) -> str:
    """The station of a ``STATION_ROWS`` read, beside its value."""
    return f" (last slab z {x['station_z_m']:.3f})" if x.get("station_z_m") is not None else ""


def _s6(m: dict) -> str:
    differs = "; CLASS DIFFERS between meshes" if m["class_differs_between_meshes"] else ""
    if m.get("different_stations"):
        z20, z30 = m["stations_z_m"]
        return (
            f"DIFFERENT STATIONS (N20 z {z20:.3f}, N30 z {z30:.3f}): no S6 statement; the two reads are"
            f" {m['difference_of_the_two_reads']:.3g} {m['s6_unit']} apart, not a mesh sensitivity (L300)"
            + differs
        )
    word = "inside" if m["s6_inside"] else "OUTSIDE"
    return f"{m['s6']:.3g} {m['s6_unit']} (limit {m['s6_limit']:g}): {word}" + differs


def render(doc: dict) -> str:
    cases = list(CASES)
    read = [c for c in cases if doc["columns"][c]["state"] == "read"]
    L = [
        f"# L5 T131: Zhou et al. 2025 rows Z1 - Z9 (T71 README 2, unchanged) on the corrected mesher, {doc['estimator']} read"
        + (
            " [STAND-IN: T71's run 11792251, dry validation, NOT a T131 result]"
            if doc["stand_in"]
            else ""
        ),
        "",
    ]
    L += [
        f"Pre-set `logs/l5_twoway/t131/README.md` rev1 {doc['preset_sha256'][:16]}. Z1 - Z6 in CCBlade's integral (T71's definition, not the nodal one). Class = T71's own rule: 5 % (S5) and the spread of Zhou's two codes for Z1 - Z4, Z7 - Z9; Z5 / Z6 by gap in pp, resolved above 0.2 pp, no PASS / RED. Two meshes are a difference, not a convergence proof (README 2).",
        "",
    ]
    L += [
        f"Relative difference = {doc['relative_difference_rule']}",
        "",
    ]
    for c in cases:
        s = doc["columns"][c]
        L.append(
            f"- {c} (N{CASES[c]}): {s['state']}"
            + (
                f"; run `{s['run']}`; mesh {s['coupling_mesh']}; health PASS against {', '.join(s['health_references'])}; root-search failures: {s['root_failures']}; estimator line: {s['estimator_line']}; fallback strips {s['fallback_strips']}; tip strip fed by {s['tip_strip_fed_by']}"
                if s["state"] == "read"
                else ""
            )
        )
    head = ["row", REFERENCE_HEAD, "T71 stored (rel %, class)"]
    for c in cases:
        head += [
            f"N{CASES[c]}",
            f"N{CASES[c]} vs Zhou % / gap pp",
            f"N{CASES[c]} class",
            f"N{CASES[c]} - T71",
        ]
    head += ["N30 - N20", "S6"]
    L += ["", "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for e in doc["rows"]:
        t = e["t71"]
        cell = [
            f"{e['id']}{' (diag)' if e['diagnostic'] else ''} {e['row']}",
            _g(e["zhou"])
            + (f" ({_g(e['zhou_alm_gebt'], '+.2f')})" if e["zhou_alm_gebt"] is not None else ""),
            f"{_g(t['ours'])}{_at(t)} ({_g(t['pp'], '+.3f') + ' pp' if t['pp'] is not None else _g(t['rel_pct'], '+.2f')}, {t['class']})",
        ]
        for c in cases:
            x = e["columns"].get(c)
            cell += (
                [doc["columns"][c]["state"].split(" (")[0]] * 4
                if x is None
                else [
                    _g(x["ours"]) + _at(x),
                    (_g(x["pp"], "+.3f") + " pp")
                    if x["pp"] is not None
                    else _g(x["rel_pct"], "+.2f"),
                    x["class"] + (" [differs from T71]" if x["class_differs_from_t71"] else ""),
                    _g(x["minus_t71"]),
                ]
            )
        m = e.get("mesh")
        cell += ["", "needs both meshes"] if m is None else [_g(m["n30_minus_n20"]), _s6(m)]
        L.append("| " + " | ".join(cell) + " |")
    L += ["", "## Prediction of the pre-set (README 3)", ""]
    for c in read:
        p = doc["prediction"][c]
        L.append(
            f"- {c}: **{p['word']}**"
            + "; ".join(
                [""]
                + [
                    f"{i['row']} predicted {i['predicted']}, measured {i['measured'] if isinstance(i['measured'], str) else _g(i['measured'], '+.3f') + ' pp'}"
                    + (
                        f" (rel {_g(i['rel_pct'], '+.2f')} %)"
                        if "rel_pct" in i
                        else f" (miss {_g(i['miss_pp'], '+.3f')} pp)"
                    )
                    + ("" if i["hit"] else " MISS")
                    for i in p["items"]
                ]
            )
        )
    L += [
        "",
        "## Z9a: the estimator that fed the BEM, and the ring read of the same field beside it (information, no class)",
        "",
    ]
    for c in read:
        z = doc["z9a"][c]
        v = next(e for e in doc["rows"] if e["id"] == "Z9a")["columns"][c]["ours"]
        tail = (
            z["ring_read"]
            if z["ring_read_deg"] is None
            else f"ring read of the 54 - 60 s snapshot-mean field {_g(z['ring_read_deg'])} deg; flat_cut re-read of that field {_g(z['flat_cut_reread_deg'])} deg; ring - flat_cut {_g(z['ring_minus_flat_cut_deg'])} deg; csv minus the re-read of the feeding estimator {_g(z['csv_minus_reread_of_the_feeding_estimator_deg'])} deg"
        )
        L.append(
            f"- {c}: Z9a {_g(v)} deg, fed by **{z['fed_by']}** (per-window csv, last revolution); {tail}"
        )
    if doc.get("stand_in_identity"):
        i = doc["stand_in_identity"]
        L += [
            "",
            f"Stand-in identity against `logs/l5_twoway/t71/zhou.json`: largest relative difference {i['largest_relative_difference']:.3g} (row {i['row']}), classes equal {i['classes_equal']}: {'PASS' if i['pass'] else 'FAIL'} at {i['rtol']:g}.",
        ]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------- commands
def preset_moved() -> bool:
    import l5tw_t126_read as R126

    return not R126.preset_ok(BASE)


def _case_run(case: str, mode: Mode) -> Path:
    run = mode.run(case)
    if run is None:
        raise SystemExit(f"{case}: no {'stand-in ' if mode.stand_in else ''}run")
    return run.resolve()


def cmd_health(a) -> int:
    import l5tw_t5f_core as F5
    import l5tw_t61_health as H61
    import l5tw_t107_read as T107
    import l5tw_t126_read as R126
    import l5tw_t129_read as R129
    import l5tw_t131_cases as C131

    if preset_moved():
        print("README.md is not the hashed rev1 pre-set: nothing is opened")
        return EXIT_PRESET
    mode = Mode(a.stand_in)
    run, out, n = _case_run(a.case, mode), mode.base / a.case, CASES[a.case]
    text = lambda p: p.read_text(errors="replace") if p.exists() else ""  # noqa: E731
    logs = sorted(mode.logs.glob(f"run-*-{run.name.rsplit('-', 1)[-1]}.out"))
    slurm = text(logs[0]) if len(logs) == 1 else ""
    gates = [T107.job_state(run)]
    if gates[0]["pass"]:  # the case copy of a run in flight is not opened either
        try:
            if mode.stand_in:
                same = all(
                    (run / "case" / f).read_bytes() == (T71 / "dry_case" / f).read_bytes()
                    for f in C131.FILES
                )
            else:
                same = C131.check(
                    C131.REF_CASE,
                    run / "case",
                    (BASE / f"expected_case_diff_{a.case}.txt").read_text(),
                )
        except OSError:
            same = False
        gates += (
            t71_log_gates(slurm, same)
            if mode.stand_in
            else R129.log_gates(slurm, text(run / "proof.out"), same, a.case, "T131")
        )
    doc = {
        "case": a.case,
        "n": n,
        "stand_in": mode.stand_in,
        "task": mode.task,
        "run": str(run),
        "refs": {k: str(v) for k, v in REFS.items()},
        "log": [str(p) for p in logs],
        "preset_rev1_sha256": sha(BASE / "README.md"),
    }
    opened = all(g["pass"] for g in gates) and len(gates) > 1
    if opened:
        out.mkdir(parents=True, exist_ok=True)
        root = T107.root_failure_status(run)
        verdicts, t_end = {}, {}
        for key, ref in REFS.items():
            with contextlib.redirect_stdout(io.StringIO()):
                H61.main(
                    [
                        "--run",
                        str(run),
                        "--ref",
                        str(ref),
                        "--windows",
                        str(WINDOWS),
                        "--out",
                        str(out / f"health_t61_{key}.json"),
                    ]
                )
            cmd = [
                sys.executable,
                "-I",
                str(REPO / "logs/l5_twoway/t22/health.py"),
                f"ref={ref}",
                f"head={run}",
                "--json",
                str(out / f"health_t22_{key}.json"),
            ]
            subprocess.run(cmd, capture_output=True, text=True, check=True)
            h61 = load(out / f"health_t61_{key}.json")
            verdicts[key] = T107.health_verdict(
                h61, load(out / f"health_t22_{key}.json")["head"], root
            )
            t_end[key] = h61["new"]["t_end"]
        fluid = text(run / "fluid.log")
        strips = load(T126 / f"cut_n{n}" / "gates.json")["strip_r_m"]
        est = estimator_listing(
            R126.estimator_gate(fluid, mode.estimator, strips), len(strips), mode.estimator
        )
        gates += [
            health_both(verdicts, t_end),
            {
                "name": "bem_root_failures.csv present and observable",
                "pass": not root["unknown"],
                "status": root["status"],
            },
            est,
        ]
        try:
            mesh = list(F5.coupling_mesh(fluid))
        except ValueError:
            mesh = None
        doc |= {
            "coupling_mesh": mesh,
            "estimator": mode.estimator,
            "estimator_line": est["line"],
            "fallback_strips": est["fallback_strips"],
            "tip_strip_fed_by": est["tip_strip_fed_by"],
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
    if not path.exists() or mode.run(case) is None:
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


def ready(cases, mode: Mode) -> tuple[int, list[str]]:
    if preset_moved():
        return EXIT_PRESET, ["pre-set hash moved: logs/l5_twoway/t131/README.md (rev1)"]
    why = [w for c in cases for w in health_of(c, mode)[1]]
    return (EXIT_REFUSED if why else 0), why


def cmd_ready(a) -> int:
    rc, why = ready(a.case, Mode(a.stand_in))
    print("\n".join(why) if why else f"READY ({Mode(a.stand_in).task} names): " + " ".join(a.case))
    return rc


def _guard(case: str, mode: Mode) -> int:
    rc, why = ready([case], mode)
    if rc:
        print("\n".join(why))
    return rc


def cmd_core(a) -> int:
    """means.npz of the run (``l5tw_t5f_core.py``); the stand-in's fields are deleted: T71's stored means.npz is copied and said so."""
    mode = Mode(a.stand_in)
    if rc := _guard(a.case, mode):
        return rc
    run, out = _case_run(a.case, mode), mode.base / a.case
    if mode.stand_in:
        shutil.copyfile(T71 / "means.npz", out / "means.npz")
        note = "NOT RUN: fields.vtu of run 11792251 were deleted on 2026-12-26; logs/l5_twoway/t71/means.npz copied"
    else:
        subprocess.run(
            [
                sys.executable,
                "-u",
                str(REPO / "tools/l5tw_t5f_core.py"),
                str(run),
                str(out / "means.npz"),
            ],
            check=True,
        )
        note = "tools/l5tw_t5f_core.py"
    write(
        out / "core.json", {"run": str(run), "core": note, "means_sha256": sha(out / "means.npz")}
    )
    print(f"{a.case}: core: {note}")
    return 0


def cmd_twin(a) -> int:
    """The rigid twin of the run's own ``case/fluid.yaml`` (T71's rigid step, ``l5tw_t5_rigid.rigid_record``) and, on the same participant, the ring read beside Z9a."""
    mode = Mode(a.stand_in)
    if a.run is None and (rc := _guard(a.case, mode)):
        return rc
    import _aeroelast
    import aeroelast
    import numpy as np
    import yaml
    from aeroelast.core.mesh import gmsh_blade
    from aeroelast.models.blade.numad.mesh_gen import gmsh_skin
    from aeroelast.solvers.bem import force_projection, section_contour
    from aeroelast.solvers.bem import fsi_participant as fp

    mods = {
        m.__name__: m.__file__
        for m in (
            aeroelast,
            _aeroelast,
            gmsh_blade,
            gmsh_skin,
            force_projection,
            fp,
            section_contour,
        )
    }
    print("IMPORT PROOF", *mods.values(), flush=True)
    if not all(Path(f).resolve().is_relative_to(a.src_root.resolve()) for f in mods.values()):
        print(f"aeroelast is not imported from {a.src_root}: not measuring")
        return EXIT_IMPORT
    import l5tw_t5_rigid as T5

    n = CASES[a.case]
    run = a.run.resolve() if a.run else _case_run(a.case, mode)
    out = a.out if a.out else mode.base
    means = a.means if a.means else out / a.case / "means.npz"
    cfg = {w: yaml.safe_load((run / "case" / f"{w}.yaml").read_text()) for w in ("fluid", "solid")}
    desc, chord = {}, []
    for w in ("fluid", "solid"):
        p = cfg[w]["mesh"]["generator"]["params"]
        desc[w] = gmsh_blade.gmsh_blade_from_config(
            p["yaml_file"], p, default_skin="oml"
        ).describe()
        chord.append(p["chord_divisions"])
        print(f"MESHER {w}: {desc[w]}", flush=True)
    print(
        "env overrides that reach the mesher:",
        sorted(k for k in os.environ if re.match(r"V2_BLADE|GMSH|MESH", k)),
    )
    problems = [] if a.run else zhou_config_problems(cfg["fluid"], cfg["solid"])
    kept, build = {}, fp.build_from_config

    def keep(*args, **kwargs):
        kept["p"] = build(*args, **kwargs)
        return kept["p"]

    fp.build_from_config = keep  # rigid_record imports it at call time: the participant it builds is kept for the ring read
    try:
        rec = T5.rigid_record(run / "case/fluid.yaml")
    finally:
        fp.build_from_config = build
    rec |= {
        "case": a.case,
        "run": str(run),
        "imports": mods,
        "gmsh_skin_sha256": sha(gmsh_skin.__file__),
        "mesher": desc,
        "chord_divisions": chord,
        "zhou_configuration_problems": problems,
    }
    checks = mesher_checks(rec, load(T128 / f"rigid_n{n}.json"), a.src_root)
    checks |= {f"chord_divisions {n} in both yamls": chord == [n, n]}
    if (
        not a.run
    ):  # the step check on another run is not a Zhou case: the configuration is not judged there
        zhou_cfg = "Zhou configuration (tilt 0, precone 0, straight, gravity, dead load)"
        checks |= {zhou_cfg: not problems}
    rec |= {"checks": checks, "failed_checks": [k for k, ok in checks.items() if not ok]}
    for k, ok in checks.items():
        print(("PASS " if ok else "FAIL ") + k)
    if not a.run:
        write(out / f"rigid_n{n}.json", rec)
        print(
            f"rigid N{n}: thrust {rec['thrust_N'] / 1e6:.6f} MN, power {rec['power_W'] / 1e6:.6f} MW, {rec['nodes']} nodes / {rec['elements']} elements"
        )
    part = kept["p"]
    ring = {
        "case": a.case,
        "run": str(run),
        "means": str(means),
        "participant_yaml": str(run / "case/fluid.yaml"),
    }
    if not means.exists():
        ring |= {"pass": False, "why": "no means.npz of this run (core step not run)"}
    else:
        z = np.load(means)
        same = max(
            float(np.abs(np.asarray(part._ref_r) - np.asarray(rec["r_m"])).max()),
            float(np.abs(np.degrees(part._ref_twist) - np.asarray(rec["twist_ref_deg"])).max()),
        )
        ring |= ring_beside(part, z["X"], z["U"]) | {
            "means_sha256": sha(means),
            "times": z["times"].tolist(),
            "strip_r_m": rec["r_m"],
            "participant_minus_twin_max": same,
        }
        if ring["pass"] and same > 1e-9:
            ring |= {
                "pass": False,
                "why": f"the participant's strips differ from the twin's by {same:.3g}",
            }
        elif not ring["pass"]:
            ring["why"] = (
                f"the field's nodes are not the participant's (max distance {ring['nodes']['max_distance_m']:.3g} m)"
            )
    write(a.ring_out if a.ring_out else out / a.case / "ring.json", ring)
    print(
        "ring read beside Z9a:",
        {
            k: ring.get(k)
            for k in ("pass", "why", "tip_ring_deg", "tip_flat_cut_deg", "flat_cut_fallback_strips")
        },
    )
    return EXIT_IDENTITY if rec["failed_checks"] else 0


def cmd_rows(a) -> int:
    """The report (``l5tw_t5f_report.py``, cone 0, this run's twin) and T71's ``zhou_read.py``, unedited, on this run."""
    mode = Mode(a.stand_in)
    if rc := _guard(a.case, mode):
        return rc
    run, out, n = _case_run(a.case, mode), mode.base / a.case, CASES[a.case]
    rigid = mode.base / f"rigid_n{n}.json"
    env = os.environ | {"T71_RIGID": str(rigid)}
    subprocess.run(
        [
            sys.executable,
            "-u",
            str(REPO / "tools/l5tw_t5f_report.py"),
            "--out",
            str(out / "report"),
            "--run",
            f"n20={run}",
            "--means",
            f"n20={out / 'means.npz'}",
            "--rigid",
            str(rigid),
            "--cone-deg",
            "0",
        ],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
    )
    zhou = (
        [
            sys.executable,
            "-u",
            str(Path(__file__).resolve()),
            "zhou-stored-fields",
            str(run),
            str(out),
        ]
        if mode.stand_in
        else [sys.executable, "-u", str(ZHOU_READ), str(run), str(out), str(REF_T32)]
    )
    subprocess.run(zhou, check=True, env=env, stdout=subprocess.DEVNULL)
    files = {k: sha(out / k) for k in ("means.npz", "report.json", "zhou.json")}
    write(
        out / "read.json",
        {
            "case": a.case,
            "run": str(run),
            "rigid": str(rigid),
            "rigid_sha256": sha(rigid),
            "sha256": files,
            "zhou_read": str(ZHOU_READ),
            "zhou_read_sha256": sha(ZHOU_READ),
            "snapshot_spread_block": "T71's stored means.npz for every group (stand-in)"
            if mode.stand_in
            else "the run's snapshots",
        },
    )
    print(f"{a.case}: report and Zhou read written to {out}")
    return 0


def cmd_zhou_stored(a) -> int:
    """Stand-in only: ``zhou_read.py`` unedited, its snapshot-spread block fed the stored mean field (the stand-in's snapshots are deleted)."""
    import l5tw_t5f_core as F
    import numpy as np

    z = np.load(a.out / "means.npz")
    F.snapshot_mean_fields = lambda run, times: {k: z[k] for k in ("X", "U", "F")}
    sys.argv = [str(ZHOU_READ), str(a.run), str(a.out), str(REF_T32)]
    runpy.run_path(str(ZHOU_READ), run_name="__main__")
    return 0


def refuse(base: Path, rc: int, why: list[str]) -> int:
    for f in ("result.json", "table.md"):
        (base / f).unlink(missing_ok=True)
    write(base / "refused.json", {"exit": rc, "why": why})
    print("REFUSED, no table is written:\n" + "\n".join(why))
    return rc


def cmd_table(a, job_state=None) -> int:
    import l5tw_t107_read as T107

    mode = Mode(a.stand_in)
    if preset_moved():
        return refuse(
            mode.base, EXIT_PRESET, ["pre-set hash moved: logs/l5_twoway/t131/README.md (rev1)"]
        )
    job_state = job_state or T107.job_state
    requested = a.case or list(CASES)
    columns, cols, why, checks, z9a, pred, stations = {}, {}, [], {}, {}, {}, {}
    for c, n in CASES.items():
        g, bad = health_of(c, mode)
        job = (
            {"pass": False, "job": "none", "state": "no stand-in run"}
            if mode.run(c) is None
            else job_state(mode.run(c))
        )
        state, refusal = column_state(c in requested, g, bad, job)
        columns[c] = {"state": state}
        why += refusal
        if state != "read":
            continue
        run, d = Path(g["run"]), mode.base / c
        need = [mode.base / f"rigid_n{n}.json"] + [
            d / f for f in ("report.json", "zhou.json", "read.json", "means.npz")
        ]
        if missing := [str(p) for p in need if not p.exists()]:
            why.append(f"{c}: products absent: {missing}")
            continue
        rigid, zhou = load(need[0]), load(d / "zhou.json")
        checks[c] = product_checks(
            run,
            g,
            rigid,
            load(d / "report.json"),
            zhou,
            load(d / "read.json"),
            {k: sha(d / k) for k in ("means.npz", "report.json", "zhou.json")},
            n,
        )
        why += [f"{c}: product check failed: {k}" for k, ok in checks[c].items() if not ok]
        cols[c] = rows_by_id(zhou)
        stations[c] = station_of(zhou)
        ring = load(d / "ring.json") if (d / "ring.json").exists() else None
        if ring and ring.get("means_sha256") != sha(d / "means.npz"):
            ring = {"pass": False, "why": "the ring product is of another field"}
        z9a[c] = z9a_beside(g, ring, cols[c]["Z9a"]["ours"])
        pred[c] = prediction(cols[c])
        columns[c] |= {
            "run": g["run"],
            "coupling_mesh": g["coupling_mesh"],
            "health_references": list(g["refs"]),
            "root_failures": g["root_failures"],
            "estimator_line": g["estimator_line"],
            "fallback_strips": g["fallback_strips"],
            "tip_strip_fed_by": g["tip_strip_fed_by"],
        }
    if not why and not cols:
        why.append(
            "no column is readable: " + "; ".join(f"{c}: {s['state']}" for c, s in columns.items())
        )
    if why:
        return refuse(mode.base, EXIT_REFUSED, why)
    stored = load(T71 / "zhou.json")
    rows = build_rows(cols, rows_by_id(stored), stations | {"t71": station_of(stored)})
    doc = {
        "stand_in": mode.stand_in,
        "estimator": mode.estimator,
        "preset_sha256": sha(BASE / "README.md"),
        "definition": "Z1 - Z6 CCBlade's integral; rows, references, bands and classes of logs/l5_twoway/t71/README.md section 2",
        "relative_difference_rule": RULE
        + " (T71's stated rule; T142). The reader's products (`zhou.md` / `zhou.json` of T71 and of each case folder) keep their historical sign,"
        " which is the opposite one for the rows with a negative reference (Z8, Z8d, Z9a, Z9b, Z9c; Z5 / Z6 are judged by their gap in pp):"
        ' `rel_pct_t71_reader` of `result.json`. The reference compared is the paper\'s "Present" method; the ALM-GEBT value is the one in brackets.',
        "columns": columns,
        "checks": checks,
        "rows": rows,
        "prediction": pred,
        "z9a": z9a,
    }
    if mode.stand_in:
        doc["stand_in_identity"] = identity(rows, "zhou_n20")
    (mode.base / "refused.json").unlink(missing_ok=True)
    write(mode.base / "result.json", doc)
    (mode.base / "table.md").write_text(render(doc))
    print(render(doc))
    return EXIT_IDENTITY if mode.stand_in and not doc["stand_in_identity"]["pass"] else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (
        ("health", cmd_health),
        ("core", cmd_core),
        ("twin", cmd_twin),
        ("rows", cmd_rows),
    ):
        p = sub.add_parser(name)
        p.add_argument("--case", choices=list(CASES), required=True)
        p.add_argument("--stand-in", action="store_true")
        p.set_defaults(fn=fn)
        if name == "twin":
            p.add_argument("--src-root", type=Path, required=True)
            p.add_argument(
                "--run",
                type=Path,
                default=None,
                help="step check only: another finished run (no Zhou check, no rigid json written)",
            )
            p.add_argument("--means", type=Path, default=None)
            p.add_argument("--out", type=Path, default=None)
            p.add_argument("--ring-out", type=Path, default=None)
    for name, fn in (("ready", cmd_ready), ("table", cmd_table)):
        p = sub.add_parser(name)
        p.add_argument(
            "--case",
            choices=list(CASES),
            nargs="+",
            default=None if name == "table" else list(CASES),
        )
        p.add_argument("--stand-in", action="store_true")
        p.set_defaults(fn=fn)
    p = sub.add_parser("zhou-stored-fields")
    p.add_argument("run", type=Path)
    p.add_argument("out", type=Path)
    p.set_defaults(fn=cmd_zhou_stored)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
