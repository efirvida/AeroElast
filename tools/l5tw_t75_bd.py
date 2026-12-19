"""L5 T75 (README logs/l5_twoway/t75/README.md 0.1, 1): BeamDyn under the load cases of ``tools/l5tw_t75_fields.py``, rotating 7.56 rpm and parked, at the load scales of G-N1, and with the flap stiffness scaled to the shell's (H-F).

    # a job (scripts/slurm/l5_t75_bd.sbatch); T53's recipe unchanged (``l5tw_t53_bd.bd_run_full``, SONATA blade, root coned up 4 deg), only the rotation rate is set per state:
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t75_bd.py run --fields-dir $SCRATCH/l5_twoway/t75/fields --work $SCRATCH/l5_twoway/t75/bd --out logs/l5_twoway/t75/bd_cases.json

Total at full load of a run at scale ``s`` is ``base + (loaded - base) / s`` (``l5tw_t53_bd.total``); the base of each state is its own no-load run (rotating: the centrifugal state; parked: the undeformed blade).  Every response is stored as a RECORD
(``l5tw_t75_read.record``) and, for the production linear and nonlinear case, as the full profile (gate G-R1 against ``logs/l5_twoway/t68/bd_t64.json``).  The EI perturbation (``scale_flap_stiffness``) is calibrated by secant iteration on the
linear tip flap to the shell's stored value (G-F1).  Measurement only; nothing under ``src/`` is touched.  The plan and the wrench gate are tested in ``tools/tests/test_l5tw_t75_bd.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t68_bd as B68  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_core as K  # noqa: E402
import l5tw_t75_read as R  # noqa: E402

LIN, LIN_HALF = 0.01, 0.005
NL_SCALES = (1.0, -1.0, -0.5, 0.5, 1.5)
OTHER_FIELDS = ("gx", "gy", "gz", "uflap", "uedge", "utors")
GATE_I2_FORCE, GATE_I2_MOMENT = 1e-9, 5e-3
GATE_F1_REL = 2e-3
BD_READ = REPO / "logs/l5_twoway/t68/bd_read.json"
STORED_BD = REPO / "logs/l5_twoway/t68/bd_t64.json"
FIELD_PREFIX = "t75_"


def label(state: str, field: str, s: float) -> str:
    return f"{state}/{field}/s{s:g}"


def plan() -> list[dict]:
    """The BeamDyn cases: production rotating at the seven scales (the stored linear / nonlinear pair, the half-scale linear, the scaling set), production parked linear, and each component / unit load linear in both states (20)."""
    out = [(("rot", "prod", s)) for s in (LIN, LIN_HALF, *NL_SCALES)] + [("parked", "prod", LIN)]
    out += [(st, f, LIN) for st in ("rot", "parked") for f in OTHER_FIELDS]
    return [{"state": st, "field": f, "scale": s, "label": label(st, f, s)} for st, f, s in out]


def case_name(lab: str) -> str:
    return lab.replace("/", "_").replace("-", "m").replace(".", "p")


def wrench_gate(force_rows, moment_rows, force_ind, moment_ind, lever: float) -> dict:
    """G-I2 for any wrench (a pure torque has no force to be relative to): each error relative to the larger of the wrench's own norm and the other component divided / multiplied by ``lever`` (the span, for the moment about the root)."""
    fr, mr, fi, mi = (np.asarray(v, float) for v in (force_rows, moment_rows, force_ind, moment_ind))
    f_scale = max(float(np.linalg.norm(fi)), float(np.linalg.norm(mi)) / lever)
    m_scale = max(float(np.linalg.norm(mi)), float(np.linalg.norm(fi)) * lever)
    f_rel, m_rel = float(np.linalg.norm(fr - fi) / f_scale), float(np.linalg.norm(mr - mi) / m_scale)
    return {"force_rel": f_rel, "moment_rel": m_rel, "limits": [GATE_I2_FORCE, GATE_I2_MOMENT], "pass": bool(f_rel <= GATE_I2_FORCE and m_rel <= GATE_I2_MOMENT)}


def total_signed(base: dict, loaded: dict, scale: float) -> dict:
    """``base + (loaded - base) / scale`` for every key, for any non-zero scale (``l5tw_t53_bd.total`` / ``rescaled_total`` refuse a negative one: the reversed-load runs of G-N1 need it)."""
    if scale == 0.0:
        raise ValueError("scale is zero")
    return {k: np.asarray(base[k], float) + (np.asarray(loaded[k], float) - np.asarray(base[k], float)) / scale for k in base}


def _state_omega(B, state: str) -> float:
    return B.OMEGA if state == "rot" else 0.0


def _run(B, h, work: Path, name: str, rows, omega: float) -> dict:
    """``bd_run_full`` at the rotation rate ``omega`` (T53's function reads the module constant ``OMEGA``: set for the call and restored)."""
    old = B.OMEGA
    B.OMEGA = omega
    try:
        return B.bd_run_full(h, work, name, rows)
    finally:
        B.OMEGA = old


def _angles(B, run: dict) -> dict:
    return {**B.angles(run), "axial": run["td"][:, 2]}


def _record(z, tot: dict) -> dict:
    return R.record(z, tot["flap"], tot["edge"], tot["rdzr"], tot["flap"][-1], tot["edge"][-1])


def cmd_run(a) -> int:
    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    import l5_oneway_bd_parity as bp
    import l5tw_t53_bd as B

    h = B.harness()
    for f in ("prod", *OTHER_FIELDS):
        B.MEANS[FIELD_PREFIX + f] = a.fields_dir / f"{f}.npz"
    a.work.mkdir(parents=True, exist_ok=True)
    doc: dict = {"config": {"deck_dir": str(h["bp"].DECK_DIR), "beamdyn": h["bp"].BEAMDYN, "sonata": str(B.SONATA), "up_deg": B.UP, "omega_rad_s": B.OMEGA, "lin_scale": LIN, "fields_dir": str(a.fields_dir)}, "cases": {}, "base": {}, "gates": {}}

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")

    base = {}
    for state in ("rot", "parked"):
        run0 = _run(B, h, a.work, f"{state}_base", None, _state_omega(B, state))
        base[state] = _angles(B, run0)
        z = run0["z"]
        doc["base"][state] = {"record": _record(z, base[state]), "profile": {k: np.asarray(v).tolist() for k, v in base[state].items()}}
        log(f"base {state}: tip flap {base[state]['flap'][-1]:+.6f} edge {base[state]['edge'][-1]:+.6f}")
    doc["z"] = np.asarray(z).tolist()
    rows_cache, gates_i2 = {}, {}
    for f in ("prod", *OTHER_FIELDS):
        rows_cache[f] = B.load_rows(h, FIELD_PREFIX + f)
        g = B68.rows_identity_of_field(B, bp, h["kp_bd"], FIELD_PREFIX + f)
        gates_i2[f] = wrench_gate(g["force_rows_BD_N"], g["moment_rows_BD_Nm"], g["force_independent_BD_N"], g["moment_independent_BD_Nm"], SP.L_BLADE)
        gates_i2[f]["n_rows"] = g["n_rows"]
    doc["gates"]["G-I2 rows handed to BeamDyn against the independent wrench"] = {"by_field": gates_i2, "pass": bool(all(v["pass"] for v in gates_i2.values()))}
    log(f"G-I2: {json.dumps({f: (v['force_rel'], v['moment_rel'], v['pass']) for f, v in gates_i2.items()})}")
    save()
    for p in plan():
        try:
            run = _run(B, h, a.work, case_name(p["label"]), B.scaled(rows_cache[p["field"]], p["scale"]), _state_omega(B, p["state"]))
            if not np.array_equal(run["z"], z):
                raise RuntimeError("quadrature points differ between runs")
            tot = total_signed(base[p["state"]], _angles(B, run), p["scale"])
            rec = {**{k: p[k] for k in ("state", "field", "scale")}, "record": _record(z, tot)}
            if p["state"] == "rot" and p["field"] == "prod" and p["scale"] in (LIN, 1.0):
                rec["profile"] = {k: np.asarray(v).tolist() for k, v in tot.items()}
            doc["cases"][p["label"]] = rec
            log(f"{p['label']}: tip flap {tot['flap'][-1]:+.5f} edge {tot['edge'][-1]:+.5f} rdzr(0.95R) {rec['record']['twist']['0.95']:+.5f}")
        except RuntimeError as e:
            doc["cases"][p["label"]] = {**{k: p[k] for k in ("state", "field", "scale")}, "failed": str(e)[-600:]}
            log(f"{p['label']}: FAILED {str(e)[-200:]!r}")
        save()
    # G-R1: the production pair against the stored T68 run
    stored = json.load(open(a.stored))["cases"]
    g_r1 = {}
    for kind, s in (("nl", 1.0), ("lin", LIN)):
        new = doc["cases"].get(label("rot", "prod", s), {}).get("profile")
        if new is None:
            g_r1[kind] = {"pass": False, "reason": "case missing"}
            continue
        g_r1[kind] = R.profile_gate({k: new[k] for k in ("flap", "edge", "rdzr", "axial")}, {k: stored[f"t64_all_{kind}"]["profile"][k] for k in ("flap", "edge", "rdzr", "axial")}, 1e-6)
    doc["gates"]["G-R1 BeamDyn reproduction of bd_t64.json"] = {**g_r1, "pass": bool(all(v.get("pass") for v in g_r1.values()))}
    save()
    # H-F: the flap stiffness scaled to the shell's tip flap
    target = float(json.load(open(a.bd_read))["rows"]["tip flap"]["values"]["shell"])
    doc["ei"] = {"target_tip_flap_shell_m": target, "target_source": str(a.bd_read)}
    rows_prod = rows_cache["prod"]
    sonata_text = h["sonata_text"]
    import twist_p1 as tp

    for mode in ("diag", "sym"):
        def totals(f, scale):
            h2 = {**h, "sonata_text": K.scale_flap_stiffness(sonata_text, f, mode)}
            b = _angles(B, _run(B, h2, a.work, f"ei_{mode}_base", None, B.OMEGA))
            return total_signed(b, _angles(B, _run(B, h2, a.work, f"ei_{mode}_s{scale:g}".replace(".", "p"), B.scaled(rows_prod, scale), B.OMEGA)), scale), b

        fn = lambda f: float(totals(f, LIN)[0]["flap"][-1])  # noqa: E731
        v1 = float(doc["cases"][label("rot", "prod", LIN)]["record"]["tip_flap"])
        cal = K.calibrate(fn, target, 1.0, v1 / target, GATE_F1_REL, 8)
        entry = {"calibration": cal, "G_F1_pass": bool(cal["converged"])}
        if cal["converged"]:
            lin_tot, b_f = totals(cal["f"], LIN)
            nl_tot, _ = totals(cal["f"], 1.0)
            entry.update({"f": cal["f"], "lin": _record(z, lin_tot), "nl": _record(z, nl_tot), "base": _record(z, b_f)})
            # G-F2 evidence: only K55 differs between the blade text of the run and the original
            old_p, new_p = a.work / "ei_old.dat", a.work / "ei_new.dat"
            old_p.write_text(sonata_text)
            new_p.write_text(K.scale_flap_stiffness(sonata_text, cal["f"], mode))
            _, k0, m0 = tp.parse_blade(old_p)
            _, k1, m1 = tp.parse_blade(new_p)
            d = k1 - k0
            changed = np.argwhere(np.abs(d) > 0)
            entry["G_F2_changed_entries"] = sorted({(int(i), int(j)) for _s, i, j in changed})
            entry["G_F2_mass_unchanged"] = bool(np.array_equal(m0, m1))
        doc["ei"][mode] = entry
        log(f"EI {mode}: converged {cal['converged']} f {cal['f']:.6f} tip flap {cal['value']:.5f} (target {target:.5f})")
        save()
    doc["elapsed_s"] = time.time() - t0
    save()
    log(f"written {a.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="BeamDyn under every load case (a job)")
    r.add_argument("--fields-dir", type=Path, required=True)
    r.add_argument("--work", type=Path, required=True, help="BeamDyn case directories (outside the repository)")
    r.add_argument("--stored", type=Path, default=STORED_BD)
    r.add_argument("--bd-read", type=Path, default=BD_READ)
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_run(a)


if __name__ == "__main__":
    sys.exit(main())
