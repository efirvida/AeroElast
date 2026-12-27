"""L5 two-way T30 (S12, S5): split the flexible-minus-rigid thrust / torque / power gap between our coupled run and OpenFAST + SONATA into method terms.

    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t22/snap/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t30_delta_split.py closure --run <run dir> \
        --means logs/l5_twoway/t24/tight60_false_means.npz --rigid-record logs/l5_twoway/t24/tight60_false_report.json --out logs/l5_twoway/t30/closure.json
    ... same command with ``terms`` and ``--cross logs/l5_twoway/t24/tight60_false_cross.json --of-run $SCRATCH/l5_twoway/t5d/of_flex/run.out``

Our production BEM is evaluated STATICALLY (``tools/l5tw_t4_run.evaluate``: the production ``_rebuild_bem_solver``, 36 azimuths) on four mean deformation fields, with the BEM settings of
``<run>/case/fluid.yaml`` (read, not assumed) and the frozen snapshot on the import path:

 F1  our coupled shell field: the revolution mean (solid snapshots 54/56/58/60 s, ``l5tw_t5f_core``) of the run, through the production participant's own
     ``_compute_deformed_geometry`` (radius, twist) and ``_compute_deformed_prebend`` (flap channel): the values the participant feeds the BEM, evaluated on the mean displacement;
 F2  BeamDyn (SONATA) LINEAR under our mean loads, F3 BeamDyn NONLINEAR under our mean loads (``l5tw_t5f_cross`` ``bd.up4_ours_lin`` / ``up4_ours_nl``);
 F4  the OpenFAST coupled flexible field (B1N###_TDxr / TDyr / RDzr means, ``l5tw_t5d_defs.of_means``).

Beam fields use the T5d convention (``l5tw_t5d_delta``): flap profile -> prebend + flap, radius = ``S.inextensible_axial``, twist = reference + radians(-RDzr).  Edge / sweep is NOT fed (S7).
``closure`` runs first and writes the tool closure (static BEM on F1 vs the coupled means of the run, plus the production ``_compute_forces`` control); ``terms`` refuses to run unless the
closure is inside the L88 limit (0.2 pp of rigid on thrust, torque and power).  Nothing here is tuned to close it.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
LIMIT_PP = 0.2  # L88: closure and unattributed residual, each within the S6 delta band
QTY = ("thrust", "torque", "power")
UNIT = {"thrust": "MN", "torque": "MN m", "power": "MW"}
SCALE = {"thrust": 1e-6, "torque": 1e-6, "power": 1e-6}


def put_snapshot_first(snap: Path) -> None:
    """Frozen snapshot ``src`` ahead of the repo ``src`` (``l5tw_t4_run`` puts the repo first); checked after the first aeroelast import."""
    for p in [str(REPO / "src"), str(snap / "src")]:
        while p in sys.path:
            sys.path.remove(p)
    sys.path.insert(0, str(snap / "src"))


def pct(x: float, ref: float) -> float:
    return 100.0 * (x / ref - 1.0)


def deltas(case: dict, rigid: dict) -> dict:
    return {q: pct(case[q], rigid[q]) for q in QTY}


class Setup:
    """BEM, production participant and the rigid twin, all from the run's own case/fluid.yaml."""

    def __init__(self, run: Path, snap: Path):
        put_snapshot_first(snap)
        import yaml

        import l5tw_t4_run as T4

        put_snapshot_first(snap)
        import aeroelast

        if not str(Path(aeroelast.__file__).resolve()).startswith(str(snap.resolve())):
            raise RuntimeError(f"aeroelast imported from {aeroelast.__file__}, not from the snapshot {snap}")
        self.aeroelast_file = aeroelast.__file__
        self.T4 = T4
        self.fluid_yaml = run / "case/fluid.yaml"
        T4.FLUID_YAML = self.fluid_yaml  # production_bem() reads this file: the run's own BEM block, absolute blade_file
        self.ba, self.kw, self.v, self.rpm, self.pitch = T4.production_bem()
        self.z = self.ba.r - self.ba.hub_radius
        self.pre = np.array([s.prebend for s in self.ba.stations])
        self.tw_ref = np.array([s.twist for s in self.ba.stations])
        self.cfg = yaml.safe_load(self.fluid_yaml.read_text())
        self.cfg["config_file"] = str((self.fluid_yaml.parent / self.cfg["config_file"]).resolve())
        import l5tw_t136_pin as PIN

        # T136: the run this tool reads (11780239, T24) was stored before T127 without bem.twist_estimator and read the ring; a case that has the key is untouched
        print(f"T136 twist_estimator of {self.fluid_yaml}: {PIN.pin_stored(self.cfg, run)}", file=sys.stderr)
        self.prod = None

    def participant(self):
        from aeroelast.cli.run_bem_fsi import _build_mesh, _effective_element_properties
        from aeroelast.solvers.bem.fsi_participant import build_from_config

        cmesh, viz, ep = _build_mesh(self.cfg, self.fluid_yaml)
        self.prod = build_from_config(cmesh, self.cfg, viz_mesh=viz, element_properties=_effective_element_properties(self.cfg, ep))
        if np.abs(self.prod._ref_r - self.ba.r).max() > 1e-9:
            raise RuntimeError("participant strips differ from the BEM strips of the YAML")
        return self.prod

    def evaluate(self, prebend, r, twist) -> dict:
        """Azimuth-mean {thrust, torque, power} [N, N m, W] of the production rebuild on a field ``(prebend, r, twist)`` of the 53 strips."""
        T4 = self.T4
        return T4.evaluate(T4.with_prebend(self.ba, prebend), self.ba, self.kw, self.v, self.rpm, self.pitch, r_def=r, twist_def=twist)

    def rigid(self) -> dict:
        return self.T4.evaluate(self.ba, self.ba, self.kw, self.v, self.rpm, self.pitch)


def f1_field(su: Setup, means: Path):
    """``(prebend, r, twist, info)`` the production participant feeds its BEM for the revolution-mean displacement of the run, plus the comparison with the per-window csv mean."""
    from scipy.spatial import cKDTree

    mz = np.load(means)
    X, U = mz["X"], mz["U"]
    prod = su.prod
    dist, idx = cKDTree(X).query(np.asarray(prod._ref_coords))
    if dist.max() > 1e-6 or len(np.unique(idx)) != len(idx):
        raise RuntimeError(f"coupling mesh is not a vertex subset of the run mesh: max distance {dist.max():.2e}")
    Uc = U[idx]
    r, tw = prod._compute_deformed_geometry(Uc)
    pb = prod._compute_deformed_prebend(Uc)
    cols = list(mz["strip_cols"])
    st = mz["strips"]
    r_csv, tw_csv = st[:, cols.index("r[m]")], np.radians(st[:, cols.index("twist[deg]")])
    info = {"coupling_nodes": int(len(idx)), "guard_max_distance_m": float(dist.max()), "snapshot_times_s": [float(t) for t in mz["times"]],
            "mean_field_vs_mean_of_fed_values": {"max_abs_dr_m": float(np.abs(r - r_csv).max()), "max_abs_dtwist_deg": float(np.degrees(np.abs(tw - tw_csv)).max())}}
    return pb, r, tw, info, Uc


def production_control(su: Setup, Uc: np.ndarray, n_az: int = 36) -> dict:
    """The production ``_compute_forces`` on the mean displacement, mean of ``n_az`` azimuths (same recipe as ``l7a_common.mean_load``)."""
    acc = np.zeros(3)
    for a in np.radians(np.arange(n_az) * 360.0 / n_az):
        su.prod._partner_theta = float(a)
        _f, res = su.prod._compute_forces(Uc)
        acc += np.array([res.thrust, res.torque, res.power]) / n_az
    return dict(zip(QTY, acc.tolist(), strict=True))


def rigid_record(path: Path) -> tuple[dict, dict]:
    """``(rigid twin, coupled means)`` of run 11780239 from the T5 report json (full precision)."""
    d = json.loads(path.read_text())["base"]["runs"]["n20"]
    rr = d["rigid_record"]
    rigid = {"thrust": rr["thrust_N"], "torque": rr["torque_Nm"], "power": rr["power_W"]}
    coupled = {"thrust": d["thrust_MN"] * 1e6, "torque": d["torque_MNm"] * 1e6, "power": d["power_MW"] * 1e6}
    return rigid, coupled


def cmd_closure(a) -> int:
    rig_rec, coupled = rigid_record(a.rigid_record)  # first: a bad path must fail before the 4 min participant build
    su = Setup(a.run, a.snap)
    su.participant()
    rigid = su.rigid()
    pb, r, tw, info, Uc = f1_field(su, a.means)
    f1 = su.evaluate(pb, r, tw)
    ctrl = production_control(su, Uc)
    doc = {"aeroelast": su.aeroelast_file, "fluid_yaml": str(su.fluid_yaml), "kw": su.kw, "v_inf": su.v, "rpm": su.rpm, "pitch": su.pitch, "n_az": 36, "F1_info": info,
           "rigid_twin_record": rig_rec, "rigid_this_path": rigid, "rigid_diff_pp": {q: pct(rigid[q], rig_rec[q]) for q in QTY},
           "coupled_means": coupled, "bem_F1": f1, "production_control_F1": ctrl,
           "delta_pct": {"coupled": deltas(coupled, rig_rec), "bem_F1": deltas(f1, rig_rec), "production_control_F1": deltas(ctrl, rig_rec)},
           "closure_pp": {q: 100.0 * (f1[q] - coupled[q]) / rig_rec[q] for q in QTY},
           "control_vs_tool_pp": {q: 100.0 * (ctrl[q] - f1[q]) / rig_rec[q] for q in QTY},
           "closure_MN_MNm_MW": {q: (f1[q] - coupled[q]) * SCALE[q] for q in QTY}, "limit_pp": LIMIT_PP}
    doc["closure_ok"] = bool(all(abs(v) <= LIMIT_PP for v in doc["closure_pp"].values()))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("rigid_diff_pp", "delta_pct", "closure_pp", "control_vs_tool_pp", "closure_MN_MNm_MW", "closure_ok")}, indent=1))
    return 0 if doc["closure_ok"] else 3


def beam_field(su: Setup, zp, flap, edge, twist_deg):
    """``(prebend, r, twist)`` of a beam profile on the 53 strips, the T5d convention (``l5tw_t5d_delta.field_case``)."""
    import l5tw_t4_shape as S

    fl = S.shape_at(np.asarray(zp, float), flap, su.z)
    ed = S.shape_at(np.asarray(zp, float), edge, su.z)
    tw = su.tw_ref + np.radians(-1.0 * S.shape_at(np.asarray(zp, float), twist_deg, su.z))
    return su.pre + fl, su.ba.r + S.inextensible_axial(su.z, su.pre, fl, ed), tw


def channel_swaps(su: Setup, A: dict, B: dict, rigid: dict) -> dict:
    """Swap one channel (flap = prebend, twist, radius) of field A for B's and back; remainder = total - sum of the single swaps (pp of rigid, A minus B sense)."""
    chans = {"flap": "pb", "twist": "tw", "radius": "r"}
    dA, dB = deltas(A["abs"], rigid), deltas(B["abs"], rigid)
    out = {"total_A_minus_B_pp": {q: dA[q] - dB[q] for q in QTY}}
    for tag, (X, Y, dX) in {"A_to_B": (A, B, dA), "B_to_A": (B, A, dB)}.items():
        eff = {}
        for ch, key in chans.items():
            f = {k: X[k] for k in ("pb", "r", "tw")}
            f[key] = Y[key]
            d = deltas(su.evaluate(f["pb"], f["r"], f["tw"]), rigid)
            # sense A minus B: moving A to B changes A's delta by (d - dX); the term A - B is minus that, moving B to A is plus
            sgn = -1.0 if tag == "A_to_B" else 1.0
            eff[ch] = {q: sgn * (d[q] - dX[q]) for q in QTY}
        tot = out["total_A_minus_B_pp"]
        out[tag] = {"channels_pp": eff, "sum_pp": {q: sum(e[q] for e in eff.values()) for q in QTY}}
        out[tag]["non_additive_remainder_pp"] = {q: tot[q] - out[tag]["sum_pp"][q] for q in QTY}
    return out


def cmd_terms(a) -> int:
    clo = json.loads(a.closure.read_text())
    if not clo["closure_ok"]:
        raise SystemExit(f"closure {clo['closure_pp']} is outside {LIMIT_PP} pp: the split is not valid, nothing is read (L88)")
    import l5tw_t5d_defs as D

    su = Setup(a.run, a.snap)
    su.participant()
    rig_rec, coupled = rigid_record(a.rigid_record)
    rigid = su.rigid()
    pb, r, tw, info, _Uc = f1_field(su, a.means)
    cross = json.loads(a.cross.read_text())
    if cross["config"]["means"] != str(a.means):
        raise RuntimeError(f"cross json was made from {cross['config']['means']}, not {a.means}")
    of = D.of_means(a.of_run)
    fields = {"F1": (pb, r, tw)}
    for lab, key in (("F2", "up4_ours_lin"), ("F3", "up4_ours_nl")):
        p = cross["bd"][key]["profile"]
        fields[lab] = beam_field(su, p["z"], p["flap"], p["edge"], p["twist_deg"])
    fields["F4"] = beam_field(su, of["z_qp"], of["bd"]["flap"], of["bd"]["edge"], of["bd"]["rdzr_deg"])
    F = {lab: {"pb": f[0], "r": f[1], "tw": f[2], "abs": su.evaluate(*f)} for lab, f in fields.items()}
    for v in F.values():
        v["delta_pct"] = deltas(v["abs"], rig_rec)
    base = json.loads((REPO / "logs/l5_twoway/t24/tight60_false_report.json").read_text())
    ad = base["base"]["openfast"]["sonata"]["delta_pct"]
    ad_delta = {"thrust": ad["thrust_MN"], "torque": ad["torque_MNm"], "power": ad["power_MW"]}
    ours_delta = deltas(coupled, rig_rec)
    d = {lab: F[lab]["delta_pct"] for lab in F}
    terms = {"structure_F1_minus_F2": {q: d["F1"][q] - d["F2"][q] for q in QTY}, "geometric_nonlinearity_F2_minus_F3": {q: d["F2"][q] - d["F3"][q] for q in QTY},
             "load_feedback_F3_minus_F4": {q: d["F3"][q] - d["F4"][q] for q in QTY}, "aero_model_F4_minus_AeroDyn": {q: d["F4"][q] - ad_delta[q] for q in QTY}}
    total = {q: ours_delta[q] - ad_delta[q] for q in QTY}
    ssum = {q: sum(t[q] for t in terms.values()) for q in QTY}
    mag = {k: {q: v[q] * rig_rec[q] / 100.0 * SCALE[q] for q in QTY} for k, v in terms.items()}
    big = max(("structure_F1_minus_F2", "geometric_nonlinearity_F2_minus_F3"), key=lambda k: abs(terms[k]["thrust"]))
    pair = {"structure_F1_minus_F2": ("F1", "F2"), "geometric_nonlinearity_F2_minus_F3": ("F2", "F3")}
    swaps = {k: channel_swaps(su, F[p[0]], F[p[1]], rig_rec) for k, p in pair.items()}
    doc = {"aeroelast": su.aeroelast_file, "closure": {"file": str(a.closure), "closure_pp": clo["closure_pp"]}, "rigid_twin_record": rig_rec, "rigid_this_path": rigid,
           "ours_coupled_delta_pct": ours_delta, "openfast_sonata_delta_pct": ad_delta, "total_gap_ours_minus_openfast_pp": total,
           "fields_abs_N_Nm_W": {lab: F[lab]["abs"] for lab in F}, "fields_delta_pct": d, "terms_pp": terms, "terms_MN_MNm_MW": mag, "terms_sum_pp": ssum,
           "residual_pp": {q: total[q] - ssum[q] for q in QTY}, "residual_equals_minus_closure_pp": {q: -clo["closure_pp"][q] for q in QTY}, "largest_structure_or_nl_term_by_thrust": big,
           "channel_swaps": swaps, "field_summary": {lab: {"tip_prebend_m": float(F[lab]["pb"][-1]), "r_tip_m": float(F[lab]["r"][-1]), "twist_tip_minus_ref_deg": float(np.degrees(F[lab]["tw"][-1] - su.tw_ref[-1]))} for lab in F},
           "F1_info": info}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("fields_delta_pct", "terms_pp", "terms_MN_MNm_MW", "total_gap_ours_minus_openfast_pp", "terms_sum_pp", "residual_pp", "largest_structure_or_nl_term_by_thrust")}, indent=1))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=("closure", "terms"))
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--rigid-record", type=Path, required=True)
    ap.add_argument("--snap", type=Path, default=Path(os.environ.get("SCRATCH", "")) / "tmp/l5_t22/snap")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--closure", type=Path, default=None)
    ap.add_argument("--cross", type=Path, default=None)
    ap.add_argument("--of-run", type=Path, default=None)
    a = ap.parse_args(argv)
    if a.stage == "closure":
        return cmd_closure(a)
    if a.closure is None or a.cross is None or a.of_run is None:
        raise SystemExit("terms needs --closure, --cross and --of-run")
    return cmd_terms(a)


if __name__ == "__main__":
    sys.exit(main())
