"""L5 T65 (odd/tasks/l5-two-way.md S5 S11; user decision L169 b "Nodal, igual que OpenFAST"): D1-D3 (RtAeroPwr, RtAeroMxh, RtAeroFxh; flexible minus rigid, % of rigid) as the NODAL resultants at the deformed positions,
flexible and rigid twin in the same definition, CCBlade's integral kept as a diagnostic column; both OpenFAST reference sets (stored DT 0.01 run, artefact-free q0 of T44), bands and tolerances unchanged.

    # on the node of the run's own src snapshot (import proof printed), see scripts/slurm/l5_t65_nodal.sbatch (STEP = measure | flex | table | all):
    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t64/snap60/src IEA15_DECK_DIR=<deck> python tools/l5tw_t65_nodal.py measure --run $SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528 --out logs/l5_twoway/t65/measure.json
    scripts/aeroenv.sh env PYTHONPATH=<snap>/src python tools/l5tw_t65_nodal.py flex --run <run> --out logs/l5_twoway/t65/flex.json
    scripts/aeroenv.sh python tools/l5tw_t65_nodal.py table --run <run> --measure logs/l5_twoway/t65/measure.json --flex logs/l5_twoway/t65/flex.json --out logs/l5_twoway/t65

* ``measure``: the production participant of the run's own ``case/fluid.yaml`` (same mesh, same configuration, the corrected projector of the run's snapshot), (1) the rigid twin (zero displacement, 24 azimuths, rotor = 3 x the single-blade
  mean, the T63 method) in the nodal definition and CCBlade's, through ``l5tw_t64_ladder.rigid_ladder``; (2) the nodal-lever offset of the run's four mean-state snapshots (54 / 56 / 58 / 60 s): ``Qt`` at ``X + U`` against CCBlade's
  strip torque, split per strip into three named terms (:func:`lever_split`).
* ``flex``: the gate G1' of T63 on this run (the torque / thrust of the stored nodal forces at ``X + U`` against the run's own ``Aero Torque`` / ``Aero Thrust``).
* ``table``: D1-D3 in both definitions against both reference sets, the CCBlade column checked against the existing table (``l5tw_t47_rebase.build_rows`` of the run's ``report.json``), the lever-offset effect on D1 / D2.

A gate that fails is evidence and stays on record (README T69 3: "a gate that fails is reported as failed and the numbers it guards are not read as results; no limit is changed after a number is seen"): every subcommand still writes
its product, which carries ``failed_gates`` (names); ``table.md`` opens with a banner naming them; the exit code says it.  ``table`` refuses (nothing written) a ``--measure`` or ``--flex`` file that records another run than ``--run``;
``--allow-foreign-measure`` (T68's use of T65's rigid twin) lets a foreign MEASURE through and is printed in the banner and recorded in ``table.json``.  The averaged window (``averaging_window``) is written to ``flex.json`` and ``table.json``.

The STRIP IDENTITY (``GATE_STRIP_NAME``) is reported, not a refusal (README T69 3, G-N: pre-set 1e-9, KNOWN to fail at about 1e-6, "reported as FAILED against the pre-set 1e-9 whatever its value, the post-hoc 1e-6 printed beside it as
recorded, not pre-set, it guards the split of the lever terms, not the D1-D3 values"): ``table.json["lever_split_guard"]`` and a line of ``table.md``; it is not in ``failed_gates`` and does not set exit 6.  The omega consistency values have no
limit: printed as "recorded, no pre-set limit".

Exit codes: 0 all gates (G1', R, N, the CCBlade column) pass; 6 a gate failed (product written, its numbers are not results); 7 ``--measure`` / ``--flex`` of another run (nothing written); 5 is the sbatch's import proof; 2 argparse.

Measurement only; nothing in ``src/`` is touched.  The helpers at the top are pure (``tools/tests/test_l5tw_t65_nodal.py``)."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5f_core as F5  # noqa: E402
import l5tw_t63_rigid as R63  # noqa: E402
import l5tw_t63_torque as T63  # noqa: E402
import l5tw_t64_ladder as T64  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
CENTER = T64.CENTER
BLADES = 3
BAND_PCT = C5.BAND_PCT  # S5, not an input
T_REV = F5.T_REV  # the revolution of the existing table tools (60 / 7.56 s)
TIMES = T64.TIMES  # the four snapshots 54 / 56 / 58 / 60 s of the T51 read
GATE_FLEX_TORQUE, GATE_FLEX_THRUST = T63.TOL_GATE_A_TORQUE, T63.TOL_GATE_A_THRUST  # T63 G1' (pre-set there)
GATE_RIGID_STORED, GATE_RIGID_NODAL = R63.GATE_RIGID_STORED, R63.GATE_NODAL_RIGID  # T63 gates R and N
GATE_CCB_TABLE = 1e-9  # the CCBlade column against the existing table (same arithmetic, same files)
GATE_STRIP_TORQUE_PRESET = 1e-9  # sum_k w_k z_az_k against CCBlade's Q on the rebuilt rotor, as written before the first run (T64 got 5.6e-16 on re-projected loads)
GATE_STRIP_TORQUE = 1e-6  # = T64.GATE_SNAPSHOT.  The preset 1e-9 did not hold (measured 7.7e-7); replaced AFTER the first run, README "A2".  Candidate cause (not isolated): the stored F_AERO is rotated back by the csv ``Angle``, printed to 4 decimals (5e-5 deg = 8.7e-7 rad)
GATE_STRIP_NAME = "strip_torque_nodal_weights"
T_END = 60.0  # end of the averaged revolution (s): the existing tables' window; a run that does not end here is refused (:func:`window_info`)
EXIT_GATE_FAILED, EXIT_FOREIGN_INPUT = 6, 7
EXIT_CODES_HELP = "exit codes: 0 all gates pass (the strip identity is reported, not a gate); 6 a gate failed (the product is written and lists failed_gates; its numbers are not results); 7 --measure / --flex records another run than --run (nothing written); 2 argparse error"
CHANNELS = (("D1", "power", "delta_power"), ("D2", "torque", "delta_torque"), ("D3", "thrust", "delta_thrust"))


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def nodal_resultants(X, U, F, center=CENTER) -> dict:
    """Torque about the rotor axis and axial force of the nodal forces ``F`` at the DEFORMED positions ``X + U`` (OpenFAST's definition, L168): ``torque = sum z' F_x - sum x' F_z`` (``Qt`` the tangential force
    times its radius, ``Qr`` the radial force times its tangential offset), ``thrust = sum F_y``; ``z'``, ``x'`` from the rotor centre (``l5tw_t64_ladder.nodal_terms``, the run's own ``_compute_axis_torque`` content)."""
    n = T64.nodal_terms(X, U, F, center)
    return {"torque": n["Q"], "thrust": n["T"], "Qt": n["Qt"], "Qr": n["Qr"]}


def rotor_values(torque_blade: float, thrust_blade: float, omega: float, blades: int = BLADES) -> dict:
    """Rotor value of single-blade quantities: ``blades`` times each; the power is the torque times the same ``omega`` (RtAeroPwr = omega RtAeroMxh)."""
    q = blades * float(torque_blade)
    return {"torque": q, "thrust": blades * float(thrust_blade), "power": float(omega) * q}


def deltas_pp(flex: dict, rigid: dict) -> dict:
    """D1 (power), D2 (torque), D3 (thrust): flexible minus rigid in percent of the rigid value of the same channel, both in the SAME definition."""
    return {d: R63.delta_pp(flex[ch], rigid[ch]) for d, ch, _ in CHANNELS}


def definition_rows(flex: dict, rigid: dict, ref: dict) -> dict:
    """One definition's D1-D3 rows against the stored, the artefact-free (q0) and the loose-coupled references (``R63.verdict_row``: error ``100 (ours / ref - 1)``, gap in pp, ``l5tw_t5_core.verdict`` colour at the S5 band),
    with the margin to the band in pp of error (``BAND - |error|``, negative when RED)."""
    d = deltas_pp(flex, rigid)
    rows = {}
    for k, _, _ in CHANNELS:
        r = R63.verdict_row(d[k], ref[k]["stored"], ref[k]["q0"], ref[k]["loose"])
        r["margin_stored_pp"] = BAND_PCT - abs(r["rel_stored"])
        r["margin_q0_pp"] = BAND_PCT - abs(r["rel_q0"])
        rows[k] = r
    return rows


def reference_sets(report: dict, refs: dict) -> dict:
    """Stored (T3 flex / rigid at DT 0.01, the T5f report), artefact-free (``q0_last`` of the Richardson sequence) and loose-coupled values of the OpenFAST deltas D1-D3."""
    of = report["base"]["vs"]["n20"]["sonata"]["delta_vs_of"]
    stored = {"D1": of["power_MW"]["of_pp"], "D2": of["torque_MNm"]["of_pp"], "D3": of["thrust_MN"]["of_pp"]}
    return {k: {"stored": stored[k], "q0": refs["table"][rk]["richardson"]["q0_last"], "loose": refs["table"][rk]["loose_values"][0]} for k, _, rk in CHANNELS}


def flexible_values(perf: dict, bem: dict, t_end: float, t_rev: float = T_REV) -> dict:
    """Last-revolution means of the flexible run in both definitions: ``nodal`` = the run's own ``rotor_performance.csv`` (``Aero Torque`` / ``Aero Thrust`` per blade, the nodal resultants at the deformed positions, x blades;
    ``Aero Power Rotor Equivalent``), ``ccb`` = ``bem_report.csv`` rotor values (CCBlade's integral); the window of ``l5tw_t5_core.rev_mean`` (the existing table's)."""
    blades = np.asarray(perf["Blade Count [-]"], float)
    if not np.all(blades == BLADES):
        raise ValueError(f"blade count {np.unique(blades)} is not {BLADES}: the rotor value is {BLADES} x the single blade")
    t = perf["Time [s]"]

    def rm(tt, y):
        return C5.rev_mean(tt, y, t_end, t_rev)

    return {"nodal": {"torque": BLADES * rm(t, perf["Aero Torque [Nm]"]), "thrust": BLADES * rm(t, perf["Aero Thrust [N]"]), "power": rm(t, perf["Aero Power Rotor Equivalent [W]"])},
            "ccb": {"torque": rm(bem["Time [s]"], bem["Torque [N.m]"]), "thrust": rm(bem["Time [s]"], bem["Thrust [N]"]), "power": rm(bem["Time [s]"], bem["Power [W]"])}}


def rigid_ccblade(rec: dict) -> dict:
    """CCBlade's rigid twin values (the stored T23 record: the existing table's rigid side)."""
    return {"power": float(rec["power_W"]), "torque": float(rec["torque_Nm"]), "thrust": float(rec["thrust_N"])}


def flexible_gate(q_def, q_csv, thrust, thrust_csv) -> dict:
    """G1' of T63: the torque (limit 5e-4) and thrust (1e-6) of the stored nodal forces at ``X + U`` equal the run's own ``Aero Torque`` / ``Aero Thrust`` at every snapshot."""
    return T63.gate_a(q_def, q_csv, thrust, thrust_csv)


def lever_split(node_strip, z_ref, uz, fx, z_az_ref, z_az_def) -> dict:
    """Split of the offset of the nodal tangential lever against CCBlade's, per strip ``k`` (weights ``w_k = sum_i fx_i`` of the nodes of the strip):

    ``lever_ref_k`` / ``lever_def_k`` = force-weighted ``z'`` of its nodes at ``X`` / ``X + U``; ``Ubar_k`` = plain mean of ``U_z``; ``z_az_*`` CCBlade's lever on the reference / deformed arrays.  Then exactly
    ``lever_def_k - z_az_def_k = T1 + T2 + T3`` with
    ``T1 = lever_ref_k - z_az_ref_k`` (where the nodes of a strip sit against CCBlade's station lever, undeformed),
    ``T2 = (lever_def_k - lever_ref_k) - Ubar_k`` (the force-weighted displacement of the nodes against their plain mean),
    ``T3 = Ubar_k - (z_az_def_k - z_az_ref_k)`` (the mean displacement of the nodes against the shift of CCBlade's lever: the geometry the BEM is handed).
    ``T1 .. T3`` are returned as ``sum_k w_k T`` (N m); ``Qt`` = ``sum_i fx_i z'_i`` over ALL nodes, ``offset = Qt - sum_k w_k z_az_def_k`` and ``outside`` = the part of ``Qt`` carried by nodes outside every strip (``offset = T1 + T2 + T3 + outside``)."""
    node_strip, z_ref, uz, fx = (np.asarray(v) for v in (node_strip, z_ref, uz, fx))
    z_ref, uz, fx = (np.asarray(v, float) for v in (z_ref, uz, fx))
    n = len(z_az_def)
    w = np.zeros(n)
    t1, t2, t3 = np.zeros(n), np.zeros(n), np.zeros(n)
    for k in range(n):
        m = node_strip == k
        if not m.any() or fx[m].sum() == 0.0:
            continue
        w[k] = fx[m].sum()
        lever_ref = float((fx[m] * z_ref[m]).sum() / w[k])
        lever_def = float((fx[m] * (z_ref[m] + uz[m])).sum() / w[k])
        ubar = float(uz[m].mean())
        t1[k] = lever_ref - z_az_ref[k]
        t2[k] = (lever_def - lever_ref) - ubar
        t3[k] = ubar - (z_az_def[k] - z_az_ref[k])
    qt = float((fx * (z_ref + uz)).sum())
    outside = float((fx[node_strip < 0] * (z_ref[node_strip < 0] + uz[node_strip < 0])).sum())
    return {"w": w.tolist(), "T1": float((w * t1).sum()), "T2": float((w * t2).sum()), "T3": float((w * t3).sum()), "Qt": qt, "offset": qt - float((w * np.asarray(z_az_def, float)).sum()),
            "outside": outside, "per_strip": {"T1": (w * t1).tolist(), "T2": (w * t2).tolist(), "T3": (w * t3).tolist()}}


def lever_effect(q_nodal_flex: float, q_nodal_rigid: float, q_ccb_flex: float, q_ccb_rigid: float, eps_flex: float, eps_rigid: float) -> dict:
    """What the nodal-lever offset does to D1 / D2: the delta with the nodal torques as they are, minus the delta with ``eps * (CCBlade's torque)`` taken off each (``eps = Qt / Q_ccb - 1`` of that run), in pp."""
    d_with = R63.delta_pp(q_nodal_flex, q_nodal_rigid)
    d_without = R63.delta_pp(q_nodal_flex - eps_flex * q_ccb_flex, q_nodal_rigid - eps_rigid * q_ccb_rigid)
    return {"D_with": d_with, "D_without": d_without, "effect_pp": d_with - d_without}


def shortening_part(w, sh, precone: float) -> float:
    """``sum_k w_k sh_k cos(precone)``: the part of T3 that is the second-order span shortening ``sh_k`` (``fsi_participant._span_shortening``: what the linear solve cannot produce) which the BEM's radius carries and the
    linear nodal positions do not; ``dz_az / dr = cos(precone)`` (``z_az = r cos(precone) + precurve sin(precone)`` in CCBlade's frame)."""
    return float((np.asarray(w, float) * np.asarray(sh, float)).sum() * np.cos(precone))


def term_effects(q_nodal_flex: float, q_nodal_rigid: float, q_ccb_flex: float, q_ccb_rigid: float, terms_flex: dict, terms_rigid: dict) -> dict:
    """:func:`lever_effect` for each named term (fractions of CCBlade's torque of that run) taken off alone; a run without the term contributes zero."""
    return {k: lever_effect(q_nodal_flex, q_nodal_rigid, q_ccb_flex, q_ccb_rigid, terms_flex.get(k, 0.0), terms_rigid.get(k, 0.0))["effect_pp"] for k in sorted(set(terms_flex) | set(terms_rigid))}


class ForeignInput(Exception):
    """A ``--measure`` / ``--flex`` file that does not belong to ``--run`` (or records no run)."""


def failed_gates(gates: dict, ccb_column: dict) -> list[str]:
    """Names of the gates of a table that did not pass: each dict of ``gates`` without ``pass: true`` except the strip identity (reported, :func:`lever_split_guard`; the float entries are consistency numbers, not gates), then the CCBlade column against the existing table."""
    out = [k for k, g in gates.items() if k != GATE_STRIP_NAME and isinstance(g, dict) and not g.get("pass", False)]
    return out + (["ccblade_column_vs_existing_table"] if not ccb_column["pass"] else [])


def measure_failed_gates(doc: dict) -> list[str]:
    """Gates R and N of a ``measure`` product (the strip identity is reported by :func:`lever_split_guard`, not a refusal)."""
    rg = doc["rigid"]
    return [n for n, g in (("R_rigid_ccblade_vs_stored_twin", rg["gate_R_stored_twin"]), ("N_rigid_nodal_vs_ccblade", rg["gate_N_nodal_vs_ccblade"])) if not g["pass"]]


def lever_split_guard(max_rel: float) -> dict:
    """The strip identity as reported (README T69 3, G-N): against the pre-set 1e-9 and against the recorded post-hoc 1e-6; it guards the split of the lever terms, not the D1-D3 values."""
    return {"gate": GATE_STRIP_NAME, "max_rel": float(max_rel), "preset_limit": GATE_STRIP_TORQUE_PRESET, "preset_pass": bool(max_rel <= GATE_STRIP_TORQUE_PRESET), "recorded_limit": GATE_STRIP_TORQUE, "recorded_pass": bool(max_rel <= GATE_STRIP_TORQUE),
            "role": "guards the split of the lever terms, not the D1-D3 values; reported, not a refusal"}


def _lim(x: float) -> str:
    return f"{x:.0e}".replace("e-0", "e-")


def render_reported(doc: dict) -> str:
    """Two lines under the banner of ``table.md``: the strip identity (FAILED against the pre-set, the recorded limit beside it as not pre-set, the lever block not a result above it) and the omega consistency values (no limit)."""
    g = doc["lever_split_guard"]
    strip = (f"**Strip identity (lever split guard): max relative {g['max_rel']:.3e} = {'PASSED' if g['preset_pass'] else 'FAILED'} against the pre-set {_lim(g['preset_limit'])}; recorded {_lim(g['recorded_limit'])} (recorded, not pre-set): "
             f"{'PASS' if g['recorded_pass'] else 'FAILED'}; reported only, not a refusal: it guards the lever split, not D1-D3"
             + ("" if g["recorded_pass"] else f"; the lever block is NOT to be read as a result (exceeds the recorded {_lim(g['recorded_limit'])})") + ".**")
    om = (f"Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = {doc['gates']['omega_rigid']:.3e}; flexible power / (omega x blades x torque) - 1 = "
          f"{doc['gates']['flex_power_over_omega_blades_torque']:.3e}.")
    return strip + "\n\n" + om + "\n\n"


def flex_failed_gates(doc: dict) -> list[str]:
    """Gate G1' of a ``flex`` product."""
    return [] if doc["gate_G1prime"]["pass"] else ["G1prime_flexible"]


def require_same_run(run: Path, product: dict, label: str, allow_foreign: bool = False) -> str | None:
    """The run recorded in a measure / flex product (``config.run``) must be ``run`` (resolved paths).  Returns the recorded run when ``allow_foreign`` let a foreign one through, else None; raises :class:`ForeignInput`."""
    rec = product.get("config", {}).get("run")
    if rec is None:
        raise ForeignInput(f"{label} file records no run (config.run): it cannot be shown to belong to {run}")
    if Path(rec).resolve() == Path(run).resolve():
        return None
    if allow_foreign:
        return str(rec)
    raise ForeignInput(f"{label} file is of run {rec}, not of --run {run}: its rigid twin / gates / lever block are not this run's (T68 tables carried T65's lever block that way, L181 g); nothing written"
                       + ("; --allow-foreign-measure admits a foreign MEASURE (printed in the banner)" if label == "measure" else ""))


def window_info(t, t_end: float = T_END, t_rev: float = T_REV) -> dict:
    """The samples ``l5tw_t5_core.rev_mean`` averages for ``t_end``: first / last time and count.  The series must end at ``t_end`` (the constant is the existing tables' 60 s; a shorter or longer run would average another window)."""
    t = np.asarray(t, float)
    if abs(t[-1] - t_end) > 1e-6:
        raise ValueError(f"the run ends at t = {t[-1]} s, not at the averaging end time {t_end} s: the table averages the last revolution to {t_end} s")
    m = C5.rev_mask(t, t_end, t_rev)
    return {"t_end_requested": t_end, "t_rev_s": t_rev, "t_start": float(t[m][0]), "t_end": float(t[m][-1]), "n_windows": int(m.sum())}


def render_banner(failed: list[str], foreign_measure: str | None, run: Path) -> str:
    """Top lines of ``table.md``: failed gates and a foreign MEASURE, one line each; empty when neither."""
    L = []
    if failed:
        L.append(f"**GATE FAILED: {', '.join(failed)}. The numbers these gates guard are NOT read as results (README T69 3); exit code {EXIT_GATE_FAILED}.**")
    if foreign_measure:
        L.append(f"**--allow-foreign-measure USED: the rigid twin, gates R / N and the lever block are of run {foreign_measure}, not of run {run}.**")
    return "\n".join(L + [""]) + "\n" if L else ""


def render_rows(nodal: dict, ccb: dict) -> str:
    """Markdown rows D1-D3: the nodal definition (reported) and CCBlade's integral (diagnostic), each against the stored and the artefact-free references with value, error, verdict and the margin to the band."""
    L = ["| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |", "|" + "---|" * 11]
    for k, _, _ in CHANNELS:
        for tag, rows in (("nodal at X+U (reported)", nodal), ("CCBlade integral (diagnostic)", ccb)):
            r = rows[k]
            L.append(f"| {k} | {tag} | {r['ours']:+.4f} | {r['stored']:+.4f} | {r['rel_stored']:+.3f} % | {r['verdict_stored']} | {r['q0']:+.4f} | {r['rel_q0']:+.3f} % | {r['verdict_q0']} | "
                     f"{r['margin_q0_pp']:+.3f} pp | {r['rel_loose']:+.3f} % {r['verdict_loose']} |")
    return "\n".join(L)


# ------------------------------------------------------------------------------------------------------------
# the runs
# ------------------------------------------------------------------------------------------------------------
def _stamper():
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    return stamp


def import_proof(stamp) -> dict:
    import _aeroelast
    import aeroelast
    import aeroelast.solvers.bem.force_projection as fpm

    stamp(f"IMPORT PROOF aeroelast {aeroelast.__file__} | _aeroelast {_aeroelast.__file__} | force_projection {fpm.__file__}")
    return {"aeroelast": str(aeroelast.__file__), "_aeroelast": str(_aeroelast.__file__), "force_projection": str(fpm.__file__)}


def reference_rotor(rotor):
    """A frozen copy of the arrays CCBlade's rotor holds (what ``T64.ccblade_terms`` reads), so that a later rebuild of the participant's solver cannot move the reference."""
    from types import SimpleNamespace

    b = T64.rotor_arrays(rotor)
    return SimpleNamespace(r=np.array(b["r"]), precurve=np.array(b["precurve"]), presweep=np.array(b["presweep"]), precone=b["precone"], Rhub=b["rhub"], Rtip=b["rtip"], precurveTip=b["precurvetip"], presweepTip=b["presweeptip"])


def lever_run(run: Path, part, ref_rotor, times, stamp) -> dict:
    """Per snapshot of the run: the nodal ``Qt`` at ``X + U`` against CCBlade's strip torque (the T64 ladder's ``Qt_nodal``) and its three-term split; ``Qr`` and the total against CCBlade's ``Q``."""
    import l5tw_t58_axial as T58

    t_hat = np.asarray(part._projector._rotor_tangential_dir, float)
    if not np.allclose(t_hat, (1.0, 0.0, 0.0), atol=1e-12):
        raise SystemExit(f"rotor tangential direction {t_hat} is not +x: the nodal lever uses F_x")
    xp = np.asarray(part._ref_coords, float)
    node_strip = np.full(len(xp), -1, dtype=int)
    for k, s in enumerate(part._projector._strips):
        node_strip[np.asarray(s.node_indices, int)] = k
    snaps, idx = [], None
    for t in times:
        s = F5.snapshot_mean_fields(run, [t])
        X, U, F = s["X"], s["U"], s["F"]
        if idx is None:
            idx = T58.match_nodes(xp, X)
        up, fp = U[idx], F[idx]
        sect = T63.read_sectional(run, t, C5)
        r_csv, np_, tp_ = (np.asarray(sect[k], float) for k in ("r", "Np", "Tp"))
        _r_def, twist_def = part._compute_deformed_geometry(up)
        kw = {}
        pre, swp = part._compute_deformed_prebend(up), part._compute_deformed_presweep(up)
        if pre is not None:
            kw["prebend"] = pre
        if swp is not None:
            kw["presweep"] = swp
        solver, _ = part._rebuild_bem_solver(r_csv, twist_def, **kw)
        u_mean = np.array([up[np.asarray(ix, int)].mean(axis=0) if len(ix) else np.zeros(3) for ix in part._strip_node_indices])
        sh = np.asarray(part._span_shortening(u_mean), float)  # the participant's own second-order shortening (what r_def subtracts)
        c_def = T64.ccblade_terms(solver.rotor, np_, tp_)
        c_ref = T64.ccblade_terms(ref_rotor, np_, tp_)
        nod = nodal_resultants(xp, up, fp)
        split = lever_split(node_strip, xp[:, 2] - float(CENTER[2]), up[:, 2], fp[:, 0], c_ref["z_az"], c_def["z_az"])
        q_strip = float((np.asarray(split["w"]) * np.asarray(c_def["z_az"], float)).sum())
        a_def, a_ref = T64.rotor_arrays(solver.rotor), T64.rotor_arrays(ref_rotor)
        # the hand-off arrays the BEM was given against the node displacements of each strip (plain means over the strip's nodes), span / normal components of the coned frame
        from aeroelast.core.mesh.cone import cone_directions

        span, normal = (np.asarray(v, float) for v in cone_directions(T63.PRECONE_DEG))
        d_r = np.asarray(a_def["r"]) - np.asarray(a_ref["r"])
        d_pc = np.asarray(a_def["precurve"]) - np.asarray(a_ref["precurve"])
        u_s = np.array([float((up[node_strip == k] @ span).mean()) if (node_strip == k).any() else 0.0 for k in range(len(d_r))])
        u_n = np.array([float((up[node_strip == k] @ normal).mean()) if (node_strip == k).any() else 0.0 for k in range(len(d_r))])
        t3a = shortening_part(split["w"], sh, ref_rotor.precone)
        rec = {"t": t, "shortening": sh.tolist(), "T3a_shortening": t3a, "Q_nodal": nod["torque"], "Qt": nod["Qt"], "Qr": nod["Qr"], "thrust_nodal": nod["thrust"], "Q_ccb": c_def["Q"], "Q_strip_from_nodal_weights": q_strip,
               "gate_strip_torque_rel": abs(q_strip / c_def["Q"] - 1.0), "eps_Qt": nod["Qt"] / c_def["Q"] - 1.0, "qr_over_Qccb": nod["Qr"] / c_def["Q"], "rho_nodal_over_ccb": nod["torque"] / c_def["Q"],
               "split": {k: split[k] for k in ("T1", "T2", "T3", "Qt", "offset", "outside")}, "per_strip": split["per_strip"], "r_ccb": np.asarray(a_def["r"]).tolist(),
               "handoff": {"d_r": d_r.tolist(), "u_span": u_s.tolist(), "d_precurve": d_pc.tolist(), "u_normal": u_n.tolist()}}
        snaps.append(rec)
        stamp(f"{run.name} t={t}: Qt/Q_ccb - 1 {rec['eps_Qt']:+.3e} = T1 {split['T1'] / c_def['Q']:+.3e} + T2 {split['T2'] / c_def['Q']:+.3e} + T3 {split['T3'] / c_def['Q']:+.3e} (outside {split['outside'] / c_def['Q']:+.1e}); "
              f"T3a (span shortening x cos precone) {t3a / c_def['Q']:+.3e}; Qr/Q {rec['qr_over_Qccb']:+.3e}; gate strip torque {rec['gate_strip_torque_rel']:.1e}")
    mean = {k: float(np.mean([s[k] for s in snaps])) for k in ("Q_nodal", "Qt", "Qr", "Q_ccb", "eps_Qt", "qr_over_Qccb", "rho_nodal_over_ccb")}
    mean["split_over_Qccb"] = {k: float(np.mean([s["split"][k] / s["Q_ccb"] for s in snaps])) for k in ("T1", "T2", "T3", "offset", "outside")}
    mean["split_over_Qccb"]["T3a"] = float(np.mean([s["T3a_shortening"] / s["Q_ccb"] for s in snaps]))
    mean["split_over_Qccb"]["T3b"] = mean["split_over_Qccb"]["T3"] - mean["split_over_Qccb"]["T3a"]
    mean["shortening_m"] = np.mean([np.asarray(s["shortening"]) for s in snaps], axis=0).tolist()
    mean["per_strip_over_Qccb"] = {k: np.mean([np.asarray(s["per_strip"][k]) / s["Q_ccb"] for s in snaps], axis=0).tolist() for k in ("T1", "T2", "T3")}
    mean["handoff"] = {k: np.mean([np.asarray(s["handoff"][k]) for s in snaps], axis=0).tolist() for k in ("d_r", "u_span", "d_precurve", "u_normal")}
    mean["r_ccb"] = np.mean([np.asarray(s["r_ccb"]) for s in snaps], axis=0).tolist()
    mean["gate_strip_torque_max_rel"] = float(max(s["gate_strip_torque_rel"] for s in snaps))
    mean["gate_strip_torque_pass"] = bool(mean["gate_strip_torque_max_rel"] <= GATE_STRIP_TORQUE)
    mean["gate_strip_torque_preset_pass"] = bool(mean["gate_strip_torque_max_rel"] <= GATE_STRIP_TORQUE_PRESET)
    return {"snapshots": snaps, "mean": mean}


def measure(a, stamp) -> dict:
    import l5tw_t136_pin as PIN
    import l5tw_t58_axial as T58

    proof = import_proof(stamp)
    part, _cfg = PIN.build_participant(a.run, T58.build_participant)  # T136: a stored case without the key read the ring
    ref_rotor = reference_rotor(part._bem_solver.rotor)  # the reference arrays, copied before any rebuild
    stored = json.loads(a.stored_rigid.read_text())
    omega = float(stored["omega_rad_s"])
    azs = np.arange(0.0, 360.0, 15.0)
    rig = T64.rigid_ladder(part, azs, stamp)
    rr = rig["rotor_result_last_azimuth"]  # CCBlade's own rotor integral of the rigid twin (what the existing table's R rows use)
    gate_r = {"thrust_rel": rr["thrust"] / stored["thrust_N"] - 1.0, "torque_rel": rr["torque"] / stored["torque_Nm"] - 1.0}
    gate_r["pass"] = bool(max(abs(gate_r["thrust_rel"]), abs(gate_r["torque_rel"])) <= GATE_RIGID_STORED)
    nodal_rigid = rotor_values(rig["nodal_mean_single_blade"]["Q"], rig["nodal_mean_single_blade"]["T"], omega)
    gate_n = {"thrust_rel": nodal_rigid["thrust"] / rr["thrust"] - 1.0, "torque_rel": nodal_rigid["torque"] / rr["torque"] - 1.0}
    gate_n["pass"] = bool(max(abs(gate_n["thrust_rel"]), abs(gate_n["torque_rel"])) <= GATE_RIGID_NODAL)
    gate_omega = abs(stored["power_W"] / stored["torque_Nm"] / omega - 1.0)
    stamp(f"rigid twin: nodal rotor T {nodal_rigid['thrust']:.6f} Q {nodal_rigid['torque']:.6f}; CCBlade (stored twin equal) T {rr['thrust']:.6f} Q {rr['torque']:.6f}; gate R {gate_r}; gate N {gate_n}; omega gate {gate_omega:.1e}")
    lev = lever_run(a.run, part, ref_rotor, TIMES, stamp)
    doc = {"config": {"run": str(a.run), "src": proof, "snapshot_commit": _read_commit(proof["aeroelast"]), "azimuths_deg": azs.tolist(), "stored_rigid": str(a.stored_rigid), "omega_rad_s": omega, "times_s": TIMES},
            "rigid": {"nodal_rotor": nodal_rigid, "ccblade_rotor": {"torque": rr["torque"], "thrust": rr["thrust"], "power": rr["power"]}, "gate_R_stored_twin": gate_r, "gate_N_nodal_vs_ccblade": gate_n, "gate_omega": gate_omega,
                      "ladder": rig["ladder"], "ladder_met_t64_bound": rig["met"], "nodal_mean_single_blade": rig["nodal_mean_single_blade"], "ccblade_mean_single_blade": rig["ccblade_mean_single_blade"],
                      "eps_Qt": rig["ladder"]["Qt_nodal"], "qr_over_Qccb": rig["nodal_mean_single_blade"]["Qr"] / rig["ccblade_mean_single_blade"]["Q"]},
           "lever": lev}
    doc["failed_gates"] = measure_failed_gates(doc)
    return doc


def _read_commit(aeroelast_file: str) -> str:
    p = Path(aeroelast_file).resolve().parents[2] / "COMMIT"
    return p.read_text().strip() if p.exists() else "no COMMIT file next to the imported src (working tree)"


def flex(a, stamp) -> dict:
    proof = import_proof(stamp)
    perf = C5.read_csv_columns(a.run / "results" / "rotor_performance.csv")
    snaps = []
    for t in TIMES:
        s = F5.snapshot_mean_fields(a.run, [t])
        n = nodal_resultants(s["X"], s["U"], s["F"])
        i = int(np.argmin(np.abs(perf["Time [s]"] - t)))
        snaps.append({"t": t, "torque_nodal": n["torque"], "thrust_nodal": n["thrust"], "Qt": n["Qt"], "Qr": n["Qr"], "csv_torque": float(perf["Aero Torque [Nm]"][i]), "csv_thrust": float(perf["Aero Thrust [N]"][i])})
        stamp(f"t={t}: nodal torque {n['torque']:.6e} csv {snaps[-1]['csv_torque']:.6e}; thrust {n['thrust']:.6f} csv {snaps[-1]['csv_thrust']:.6f}")
    gate = flexible_gate([s["torque_nodal"] for s in snaps], [s["csv_torque"] for s in snaps], [s["thrust_nodal"] for s in snaps], [s["csv_thrust"] for s in snaps])
    t = perf["Time [s]"]
    window = window_info(t)
    rev_q, rev_t = C5.rev_mean(t, perf["Aero Torque [Nm]"], T_END, T_REV), C5.rev_mean(t, perf["Aero Thrust [N]"], T_END, T_REV)
    snap_q, snap_t = float(np.mean([s["csv_torque"] for s in snaps])), float(np.mean([s["csv_thrust"] for s in snaps]))
    omega_ratio = C5.rev_mean(t, perf["Aero Power Rotor Equivalent [W]"], T_END, T_REV) / (BLADES * rev_q)
    stamp(f"gate G1': {gate}")
    doc = {"config": {"run": str(a.run), "src": proof, "times_s": TIMES}, "snapshots": snaps, "gate_G1prime": gate, "averaging_window": window,
           "sampling": {"csv_torque_snapshot_mean_over_revolution_mean": snap_q / rev_q - 1.0, "csv_thrust_snapshot_mean_over_revolution_mean": snap_t / rev_t - 1.0},
           "power_over_blades_torque_rev_mean": omega_ratio}
    doc["failed_gates"] = flex_failed_gates(doc)
    return doc


def _git(*args) -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "git unavailable"


def table(a, stamp) -> dict:
    import l5tw_t47_rebase as T47

    report = json.loads(a.report.read_text())
    refs = json.loads(a.refs.read_text())
    ref = reference_sets(report, refs)
    meas, fl = json.loads(a.measure.read_text()), json.loads(a.flex.read_text())
    foreign_measure = require_same_run(a.run, meas, "measure", a.allow_foreign_measure)
    require_same_run(a.run, fl, "flex")
    perf = C5.read_csv_columns(a.run / "results" / "rotor_performance.csv")
    bem = C5.read_csv_columns(a.run / "bem_fsi_results" / "bem_report.csv")
    windows = {"nodal": window_info(perf["Time [s]"]), "ccb": window_info(bem["Time [s]"])}
    flexv = flexible_values(perf, bem, t_end=T_END)
    stored = json.loads(a.stored_rigid.read_text())
    rigid = {"ccb": rigid_ccblade(stored), "nodal": meas["rigid"]["nodal_rotor"]}
    rows = {"nodal": definition_rows(flexv["nodal"], rigid["nodal"], ref), "ccb": definition_rows(flexv["ccb"], rigid["ccb"], ref)}
    # gate: the CCBlade column IS the existing table (the T47 rows of the run's report), value, errors and colours
    t47 = {r["id"]: r for r in T47.build_rows(report, refs)}
    gate_tab = {}
    for k, _, _ in CHANNELS:
        r, e = rows["ccb"][k], t47[k]
        gate_tab[k] = {"ours_rel": abs(r["ours"] / e["ours"] - 1.0), "rel_stored_diff": abs(r["rel_stored"] - e["rel_stored"]), "rel_q0_diff": abs(r["rel_q0"] - e["rel_q0"]),
                       "verdicts_equal": [r["verdict_stored"], r["verdict_q0"], r["verdict_loose"]] == [e["verdict_stored"], e["verdict_q0"], e["verdict_loose"]]}
    gate_tab["pass"] = bool(all(g["ours_rel"] <= GATE_CCB_TABLE and g["verdicts_equal"] and g["rel_q0_diff"] <= 1e-6 and g["rel_stored_diff"] <= 1e-6 for g in (gate_tab[k] for k, _, _ in CHANNELS)))
    # the lever offset on D1 / D2 (revolution means of the two definitions; offsets from the four snapshots / 24 azimuths)
    lv, rg = meas["lever"]["mean"], meas["rigid"]
    eff = lever_effect(flexv["nodal"]["torque"], rigid["nodal"]["torque"], flexv["ccb"]["torque"], rigid["ccb"]["torque"], lv["eps_Qt"], rg["eps_Qt"])
    gap = rows["nodal"]["D2"]["ours"] - rows["ccb"]["D2"]["ours"]
    effect_rows = {}
    for k in ("D1", "D2"):
        wo = R63.verdict_row(eff["D_without"], ref[k]["stored"], ref[k]["q0"], ref[k]["loose"])
        effect_rows[k] = {"D_without_lever": eff["D_without"], "rel_q0_without": wo["rel_q0"], "verdict_q0_without": wo["verdict_q0"], "rel_stored_without": wo["rel_stored"], "verdict_stored_without": wo["verdict_stored"]}
    sp = lv["split_over_Qccb"]
    terms_f = {"T1": sp["T1"], "T2": sp["T2"], "T3a": sp["T3a"], "T3b": sp["T3b"]}
    comp = {"lever_terms_flex_over_Qccb": terms_f, "lever_terms_rigid_over_Qccb": {"T1": rg["eps_Qt"]}, "effect_pp": term_effects(flexv["nodal"]["torque"], rigid["nodal"]["torque"], flexv["ccb"]["torque"], rigid["ccb"]["torque"], terms_f, {"T1": rg["eps_Qt"]}),
            "radial_force_term_over_Qccb": {"flex": lv["qr_over_Qccb"], "rigid": rg["qr_over_Qccb"]},
            "radial_force_effect_pp": lever_effect(flexv["nodal"]["torque"], rigid["nodal"]["torque"], flexv["ccb"]["torque"], rigid["ccb"]["torque"], lv["qr_over_Qccb"], rg["qr_over_Qccb"])["effect_pp"]}
    # reconstruction of the nodal / CCBlade ratio from the snapshot terms against the revolution-mean ratio (what the split does not explain)
    rho_flex_rev = flexv["nodal"]["torque"] / flexv["ccb"]["torque"]
    rho_rigid = rigid["nodal"]["torque"] / rigid["ccb"]["torque"]
    recon = {"rho_flex_revolution_means": rho_flex_rev, "rho_flex_snapshot_means": lv["rho_nodal_over_ccb"], "rho_flex_from_eps_and_qr": 1.0 + lv["eps_Qt"] + lv["qr_over_Qccb"],
             "rho_rigid_twin": rho_rigid, "rho_rigid_from_eps_and_qr": 1.0 + rg["eps_Qt"] + rg["qr_over_Qccb"]}
    # context: T63's nodal key-off table on the OLD projector (run 11786724 and its old-projector rigid twin), read from its file
    t63 = json.loads((REPO / "logs/l5_twoway/t63/rigid.json").read_text())["tables"]["off"]["tables"]["nodal"] if (REPO / "logs/l5_twoway/t63/rigid.json").exists() else None
    doc = {"revisions": {"tools": _git("rev-parse", "--short", "HEAD"), "tools_dirty_files": [l for l in _git("status", "--short", "--", "tools", "scripts").splitlines() if "t65" in l],
                         "src_of_the_run_and_rigid_twin": meas["config"]["snapshot_commit"], "imported_by_measure": meas["config"]["src"]["aeroelast"], "imported_by_flex": fl["config"]["src"]["aeroelast"]},
           "run": str(a.run), "values": {"flex": flexv, "rigid": rigid}, "references": ref, "rows": rows, "gate_ccblade_column_vs_existing_table": gate_tab,
           "gates": {"G1prime_flexible": fl["gate_G1prime"], "R_rigid_ccblade_vs_stored_twin": rg["gate_R_stored_twin"], "N_rigid_nodal_vs_ccblade": rg["gate_N_nodal_vs_ccblade"], "omega_rigid": rg["gate_omega"],
                     GATE_STRIP_NAME: {"max_rel": lv["gate_strip_torque_max_rel"], "limit": GATE_STRIP_TORQUE, "pass": bool(lv["gate_strip_torque_max_rel"] <= GATE_STRIP_TORQUE), "preset_limit": GATE_STRIP_TORQUE_PRESET,
                                                   "preset_pass": bool(lv["gate_strip_torque_max_rel"] <= GATE_STRIP_TORQUE_PRESET)}, "flex_power_over_omega_blades_torque": abs(fl["power_over_blades_torque_rev_mean"] / meas["config"]["omega_rad_s"] - 1.0)},
           "lever": {"flex_snapshot_means": lv, "rigid": {k: rg[k] for k in ("eps_Qt", "qr_over_Qccb", "ladder", "ladder_met_t64_bound")}, "effect_on_D1_D2": eff, "effect_rows": effect_rows, "components": comp, "definition_gap_D2_pp": gap,
                     "ratio_reconstruction": recon, "sampling_of_snapshots": fl["sampling"]},
           "context_t63_nodal_key_off_old_projector": t63}
    doc["failed_gates"] = failed_gates(doc["gates"], gate_tab)
    doc["lever_split_guard"] = lever_split_guard(lv["gate_strip_torque_max_rel"])
    doc["inputs"] = {"measure_run": meas["config"]["run"], "flex_run": fl["config"]["run"], "measure_is_foreign": foreign_measure is not None, "allow_foreign_measure": bool(a.allow_foreign_measure)}
    doc["averaging_window"] = windows
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "table.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (a.out / "table.md").write_text(render_banner(doc["failed_gates"], foreign_measure, a.run) + render_reported(doc) + render_table(doc))
    stamp(f"wrote {a.out}/table.json and table.md")
    return doc


def render_table(doc: dict) -> str:
    v = doc["values"]
    L = [f"# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run {Path(doc['run']).name}", "",
         ("D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. "
          "stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration)."), "", render_table_rows(doc), "",
         "## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)", "",
         "| definition | side | power (MW) | torque (MN m) | thrust (MN) |", "|---|---|---|---|---|"]
    for d in ("nodal", "ccb"):
        for side in ("flex", "rigid"):
            x = v[side][d]
            L.append(f"| {d} | {side} | {x['power'] / 1e6:.6f} | {x['torque'] / 1e6:.6f} | {x['thrust'] / 1e6:.6f} |")
    L += ["", "Revisions: " + json.dumps(doc["revisions"]), "", "Gates: " + json.dumps(doc["gates"], default=float), "", "CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): " + json.dumps(doc["gate_ccblade_column_vs_existing_table"]), ""]
    return "\n".join(L)


def render_table_rows(doc: dict) -> str:
    return render_rows(doc["rows"]["nodal"], doc["rows"]["ccb"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], epilog=EXIT_CODES_HELP)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("measure", "flex", "table"):
        p = sub.add_parser(name, epilog=EXIT_CODES_HELP)
        p.add_argument("--run", type=Path, required=True)
        p.add_argument("--stored-rigid", type=Path, default=REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json")
        p.add_argument("--out", type=Path, required=True)
        if name == "table":
            p.add_argument("--measure", type=Path, required=True)
            p.add_argument("--flex", type=Path, required=True)
            p.add_argument("--allow-foreign-measure", action="store_true", help="admit a --measure file of another run (T68: T65's rigid twin); printed in the table banner, default off; a foreign --flex is always refused")
            p.add_argument("--report", type=Path, default=REPO / "logs/l5_twoway/t64/long/report.json")
            p.add_argument("--refs", type=Path, default=REPO / "logs/l5_twoway/t44/dt_refs5.json")
    a = ap.parse_args(argv)
    stamp = _stamper()
    try:
        if a.cmd == "table":
            doc = table(a, stamp)
        else:
            doc = measure(a, stamp) if a.cmd == "measure" else flex(a, stamp)
            a.out.parent.mkdir(parents=True, exist_ok=True)
            a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
            stamp(f"wrote {a.out}")
    except ForeignInput as e:
        print(e, file=sys.stderr)
        return EXIT_FOREIGN_INPUT
    if doc["failed_gates"]:
        print(f"GATE FAILED: {', '.join(doc['failed_gates'])}: the product is written, the numbers these gates guard are not read as results (exit {EXIT_GATE_FAILED})", file=sys.stderr)
        return EXIT_GATE_FAILED
    return 0


if __name__ == "__main__":
    sys.exit(main())
