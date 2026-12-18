"""L5 T71 (copy of logs/l5_twoway/t32/zhou_read.py, T32): the Zhou-configuration flexible run (tilt 0, precone 0, straight structure, GRAVITY ON) on the CORRECTED projector, against Zhou et al. 2025 (Energy 336:138488) Table 4 (both rows) /
Table 6 (fixed condition), the rigid twin of THIS case (scripts/slurm/l5_t71_rigid.sbatch) and the same configuration on the OLD projector (T32, run 11782182, information).

    scripts/aeroenv.sh python -u logs/l5_twoway/t71/zhou_read.py <run dir> [<dir with means.npz, report.json> [<T32 run dir>]]   (repo root; defaults logs/l5_twoway/t71 and the T32 run 11782182; writes zhou.md / zhou.json there)
Changes against the T32 copy (nothing else): the rigid twin is logs/l5_twoway/t71/rigid_zhou00_N20_t71.json (env T71_RIGID overrides it: dry tests only); the comparison column is the T32 run (rows of logs/l5_twoway/t32/zhou.json) instead of the T26
gravity-off run; the verdict of the two flex-minus-rigid rows is NOT a PASS / RED by percentage (user decision L185 (1), S5): the gap in pp is printed with 'resolved' (> 0.2 pp) or 'not resolved' (<= 0.2 pp); every Table 4 row gets the spread between
Zhou's two codes (|Present - ALM-GEBT| = 0.24 m / 0.05 m / 0.17 deg, i.e. 1.70 / 3.94 / 4.51 % of the ALM-GEBT value, L98) and the reading 'inside the reference's own spread' when |ours - Present| is not larger than it, both in the row's own unit (pre-set, logs/l5_twoway/t71/README.md section 2); the rigid rows
quote the new twin against Zhou.  Everything else (Zhou constants read from tests/validation/blade/test_blade_rated_twist.py:76-84 and asserted equal to the report tool's copy, the reads, the snapshot spread, the fluctuation table) is the T32 script's.

Inputs: the report.json of tools/l5tw_t5f_report.py (run with --cone-deg 0 and --rigid the T71 twin; its OpenFAST / deck columns are for tilt -6 / precone -4 and are NOT used here), means.npz of tools/l5tw_t5f_core.py (snapshots 54/56/58/60 s),
the run's snapshots (phase-sampling spread, cone 0 instead of logs/l5_twoway/t23/sampling_spread.py's -4).
Verdict of the means / tip rows = S5 band 5 % (tools/l5tw_t5_core.verdict), nothing widened; a quantity with no mappable read is printed as such, not as a number.
Sign / frame / station of each read (AGENTS physics discipline 4): see the 'definition' column, README.md of this directory and the mapping section of the output."""
import json
import os
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5d_defs as D  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402
import l5tw_t5f_report as R  # noqa: E402

RUN = Path(sys.argv[1])
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
OFFRUN = Path(sys.argv[3]) if len(sys.argv) > 3 else Path(os.environ["SCRATCH"]) / "l5_twoway/t32/n20_zhou00_grav_kgu_false-11782182"   # T32: same configuration, OLD projector, gravity [0, 0, -9.81]
OFFJSON = REPO / "logs/l5_twoway/t32/zhou.json"
TESTFILE = REPO / "tests/validation/blade/test_blade_rated_twist.py"
rep = json.loads((OUT / "report.json").read_text())
rigid = json.loads(Path(os.environ.get("T71_RIGID", REPO / "logs/l5_twoway/t71/rigid_zhou00_N20_t71.json")).read_text())
rigid_old = json.loads((REPO / "logs/l5_twoway/zhou/rigid_zhou00_N20.json").read_text())   # twin 11780192 (T22 snapshot), information

# --- Zhou's numbers from the repository test file (lines 76-84), cross-checked against the report tool's copy
src = TESTFILE.read_text().splitlines()
def const(name):
    for i, ln in enumerate(src, 1):
        m = re.match(rf"{name}\s*=\s*([-0-9.]+)", ln)
        if m:
            return float(m.group(1)), i
    raise SystemExit(f"{name} not found in {TESTFILE}")
Z = {k: const(n) for k, n in (("rigid_MN", "ZHOU_RIGID_THRUST_MN"), ("rigid_MW", "ZHOU_RIGID_POWER_MW"), ("flex_MN", "ZHOU_FLEXIBLE_THRUST_MN"), ("flex_MW", "ZHOU_FLEXIBLE_POWER_MW"),
                                      ("tip_flap_m", "ZHOU_TIP_FLAP_M"), ("tip_edge_m", "ZHOU_TIP_EDGE_M"), ("tip_twist_deg", "ZHOU_TIP_TORSION_DEG"))}
tool = rep["base"]["zhou_not_comparable"]
for k, (val, ln) in Z.items():
    assert abs(val - tool[k]) < 1e-12, (k, val, tool[k])
zv = {k: v[0] for k, v in Z.items()}
zd = {"thrust": 100 * (zv["flex_MN"] - zv["rigid_MN"]) / zv["rigid_MN"], "power": 100 * (zv["flex_MW"] - zv["rigid_MW"]) / zv["rigid_MW"]}

# --- ours
b = rep["base"]["runs"]["n20"]
vs = rep["base"]["vs"]["n20"]["sonata"]
ver = rep["verdict"]["n20"]
kp = np.array(D.of_means(R.OF_RUN)["kp"])

def tip_reads(means: Path) -> dict:
    """Common reads of one mean field (cone 0: the blade frame is the rotor frame): axis flap / edge at z 117 (BD frame: flap = mesh Y, edge = -mesh X), rigid-slab rotation extrapolated to z 117."""
    mz = np.load(means)
    sup = np.linalg.norm(mz["U"], axis=1) > 0.0
    Xb, Ub = F.blade_frame_fields(mz["X"][sup], mz["U"][sup], 0.0)
    pr = D.ours_profiles(Xb, Ub, kp)
    return {"flap": C.extrapolate_to(pr["z"], pr["flap"], 117.0), "edge": C.extrapolate_to(pr["z"], pr["edge"], 117.0), "tors_slab_117": C.extrapolate_to(pr["z"], pr["rot_deg"], 117.0),
            "tors_slab_last": float(pr["rot_deg"][-1]), "z_last": float(pr["z"][-1]), "profile_tail": [[float(z), float(r)] for z, r in zip(pr["z"][-4:], pr["rot_deg"][-4:])]}

main = tip_reads(OUT / "means.npz")
tmp = Path(tempfile.mkdtemp(prefix="t71_spread_"))   # system temp, not the repository
groups = {}
for t_end in (60.0, 58.0, 56.0):
    times = F.snapshot_times(t_end, 2.0)
    fl = F.snapshot_mean_fields(RUN, times)
    np.savez(tmp / f"m_{int(t_end)}.npz", X=fl["X"], U=fl["U"], F=fl["F"])
    groups[f"{times[0]:.0f}-{times[-1]:.0f} s"] = tip_reads(tmp / f"m_{int(t_end)}.npz")
spread = {q: float(max(g[q] for g in groups.values()) - min(g[q] for g in groups.values())) for q in ("flap", "edge", "tors_slab_117", "tors_slab_last")}

PP_RESOLUTION = 0.2   # pp, S6 / L185 (1): a gap <= 0.2 pp of rigid is declared not resolved
rows = []   # (quantity, ours, Zhou, definition of ours)
def add(q, ours, ref, definition):
    rel = C.pct(ours, ref)
    rows.append({"q": q, "ours": ours, "zhou": ref, "rel_pct": rel, "verdict": C5.verdict(rel), "definition": definition})
add("thrust MN, rigid twin (T71)", rigid["thrust_N"] / 1e6, zv["rigid_MN"], "BEM-only (CCBlade integral), the case of the T71 run on the T69 snapshot (scripts/slurm/l5_t71_rigid.sbatch)")
add("power MW, rigid twin", rigid["power_W"] / 1e6, zv["rigid_MW"], "BEM-only (the twin of the thrust row above)")
add("thrust MN, flexible (last-revolution mean)", b["thrust_MN"], zv["flex_MN"], "per-window csv (CCBlade integral), last whole revolution")
add("power MW, flexible", b["power_MW"], zv["flex_MW"], "per-window csv (CCBlade integral), last whole revolution")
for q, nm, ref in (("thrust_MN", "thrust", zd["thrust"]), ("power_MW", "power", zd["power"])):
    d = vs["delta_pct"][q]
    rows.append({"q": f"flex-minus-rigid {nm} % of rigid", "ours": d, "zhou": ref, "rel_pct": C.pct(d, ref), "pp": d - ref,
                 "verdict": "resolved gap (> 0.2 pp), to explain" if abs(d - ref) > PP_RESOLUTION else "not resolved (<= 0.2 pp)",   # L185 (1): no PASS / RED by percentage
                 "definition": "(flexible mean - rigid twin T71) / rigid twin, CCBlade integral (NOT the nodal definition of D1-D3, tools are coned-specific); Zhou (flexible - rigid) / rigid from Table 6"})
add("tip flap m, BeamDyn-like axis read z 117", main["flap"], zv["tip_flap_m"], "BD frame flap = mesh Y (downwind +), reference axis, rigid-slab fit extrapolated to z 117; mean of 4 snapshots 54-60 s")
add("tip flap m, tip node (csv Tip Disp Y)", b["tip_flap_m"], zv["tip_flap_m"], "mesh Y of the preCICE watchpoint node, last-revolution mean (a skin node, not the reference axis)")
add("tip edge m, axis read z 117 (BD frame)", main["edge"], zv["tip_edge_m"], "BD frame edge = -mesh X: negative = toward the leading edge; Zhou: positive toward the trailing edge, so the signs are the same convention")
add("tip edge m, tip node (csv Tip Disp X, sign flipped)", -b["tip_edge_m"], zv["tip_edge_m"], "csv column is mesh X (+ = toward LE); -X puts it in the BD / Zhou sign")
add("tip torsion deg, production tip strip (r 120.97)", b["twist"]["last_strip"], zv["tip_twist_deg"], "elastic section rotation of the outermost BEM strip, skin wall-length weights, mesh sense (nose-down negative); the tip ring is distorted by the cap (L26)")
add("tip torsion deg, rigid-slab, extrapolated to z 117", main["tors_slab_117"], zv["tip_twist_deg"], f"6-parameter rigid slab fit of the 0.5 m slab, last slab z {main['z_last']:.2f}, linear continuation of the last two slabs to z 117")
add("tip torsion deg, rigid-slab, last slab (no extrapolation)", main["tors_slab_last"], zv["tip_twist_deg"], f"same fit at the last slab, z {main['z_last']:.2f} (0.75 m inboard of the tip)")
ctx = {f"twist_prod_{x}": ver[f"twist_prod_{x}"]["ours"] for x in ("0.6", "0.8", "0.95")}

# --- Zhou Table 4 ALM-GEBT row (not in the repository test file: quoted from the paper by odd/tasks/l5-two-way.md L98, p10), the T32 column (rows of logs/l5_twoway/t32/zhou.json), the spread between Zhou's two codes
ALM = {"tip_flap_m": 14.10, "tip_edge_m": -1.27, "tip_twist_deg": -3.77}
offrows = {r["q"]: r["ours"] for r in json.loads(OFFJSON.read_text())["rows"]}
for r in rows:
    old_label = r["q"].replace("(T71)", "(11780192)")
    assert old_label in offrows, f"row {old_label!r} missing in {OFFJSON}"
    r["off"] = offrows[old_label]
    key = "tip_flap_m" if r["q"].startswith("tip flap") else "tip_edge_m" if r["q"].startswith("tip edge") else "tip_twist_deg" if r["q"].startswith("tip torsion") else None
    r["alm"] = ALM[key] if key else None
    r["alm_rel_pct"] = C.pct(r["ours"], r["alm"]) if key else None
    r["off_rel_pct"] = C.pct(r["off"], r["zhou"])
    r["spread_pct"] = 100.0 * abs(zv[key] - ALM[key]) / abs(ALM[key]) if key else None   # spread between Zhou's two codes on this row (L98: 1.70 / 3.94 / 4.51 %)
    r["spread_abs"] = abs(zv[key] - ALM[key]) if key else None   # the same spread in the row's own unit (m / deg): 0.24 m / 0.05 m / 0.17 deg; the reading below compares in this unit, so it does not depend on which value the percentage is based on
    r["gap_abs"] = abs(r["ours"] - r["zhou"]) if key else None
    r["reading"] = ("inside the reference's own spread" if r["gap_abs"] <= r["spread_abs"] + 1e-12 else "outside the reference's own spread") if key else ""

# --- last-revolution fluctuation of the tip node (bem_report.csv, every window), the outermost-strip elastic torsion (bem_sectional.csv of every window) and the integral loads
OMEGA_REV = 2.0 * np.pi / F.T_REV   # 7.56 rpm
def fluct(run: Path) -> dict:
    d = C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv")
    t = d["Time [s]"]; t_end = float(t[-1]); m = C5.rev_mask(t, t_end, F.T_REV, 0)
    ch = {"tip flap m (csv Y)": d["Tip Disp Y [m]"][m], "tip edge m (csv X, BD sign = -X)": -d["Tip Disp X [m]"][m], "tip axial m (csv Z)": d["Tip Disp Z [m]"][m],
          "thrust MN": d["Thrust [N]"][m] * 1e-6, "power MW": d["Power [W]"][m] * 1e-6}
    tt = t[m]
    sense = float(rigid["twist_mesh_to_bem"]); tw_ref = np.asarray(rigid["twist_ref_deg"], float)
    tors = []
    for w in tt:
        sct = C5.read_csv_columns(run / "bem_fsi_results" / C5.window_dir_name(float(w)) / "bem_sectional.csv")
        tors.append(float(C5.elastic_twist_mesh_deg(sct["twist[deg]"], tw_ref, sense)[-1]))
    ch["tip torsion deg (outermost strip, production read)"] = np.array(tors)
    out = {"t_end_s": t_end, "n_windows": int(m.sum()), "t0_s": float(tt[0]), "channels": {}}
    A = np.column_stack([np.ones_like(tt)] + [f(k * OMEGA_REV * tt) for k in (1, 2) for f in (np.cos, np.sin)])
    for name, y in ch.items():
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        out["channels"][name] = {"mean": float(y.mean()), "min": float(y.min()), "max": float(y.max()), "pk_pk": float(y.max() - y.min()),
                                 "A_1P": float(np.hypot(c[1], c[2])), "A_2P": float(np.hypot(c[3], c[4])), "std": float(y.std())}
    return out
fl_on, fl_off = fluct(RUN), fluct(OFFRUN)   # 'on' = this run (T71, corrected projector), 'off' = the T32 run (old projector); both have gravity ON

hdr = ("# L5 T71: Zhou-configuration flexible run (tilt 0, precone 0, straight, GRAVITY ON) on the CORRECTED projector vs the same configuration on the OLD projector (T32) and Zhou et al. 2025", "",
     f"Run (T71, corrected projector, gravity ON) `{RUN}`; T32 run `{OFFRUN}` (old projector, T22 snapshot, gravity ON, rows of logs/l5_twoway/t32/zhou.json); mesh merged gmsh N20 (33091 coupling nodes / 33138 elements), K_G key false, 1e-6, structural velocity on, 60 s; rigid twin of this case (T71: thrust {rigid['thrust_N']/1e6:.6f} MN, power {rigid['power_W']/1e6:.6f} MW; old twin 11780192: thrust {rigid_old['thrust_N']/1e6:.6f} MN, power {rigid_old['power_W']/1e6:.6f} MW). Configured differences between the two runs: logs/l5_twoway/t71/case_diff.txt (the code and the .so of the snapshot, and the edge channel key deformed_presweep; nothing else in the case). Verdict column of the means / tip rows = S5 band 5 % against the Table 4 'Present' row / Table 6 fixed-condition values (tool, nothing widened); the two flex-minus-rigid rows carry NO percentage verdict (L185 (1), S13): the gap in pp and whether it is resolved (> 0.2 pp); per S14 the comparison with Zhou is a reading of method differences, not a pass band. 'Inside the reference's own spread' = the gap to Present is not larger than the spread between Zhou's two codes on that row.",
     f"Zhou values: `tests/validation/blade/test_blade_rated_twist.py` lines " + ", ".join(f"{k} :{ln}" for k, (v, ln) in Z.items()) + " (thrust / power: Table 6 fixed-condition column; tip deflections: Table 4 'Present' row); ALM-GEBT row of Table 4 (flap 14.10 / edge -1.27 / torsion -3.77) quoted from the paper by l5-two-way.md L98 (not in the test file); Table 6 surge column not used (fixed condition only).", "",
     "| quantity | T71 (corrected projector) | T32 (old projector) | T71 - T32 | Zhou Present (T4) / fixed (T6) | T71 vs Zhou % | T32 vs Zhou % | S5 5 % / pp reading (T71) | Zhou ALM-GEBT (T4) | T71 vs ALM-GEBT % | spread of Zhou's two codes (abs, %); our gap (abs) | reading vs the spread | pp (deltas, T71 vs Zhou) | definition of our read |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
L = list(hdr)
for r in rows:
    alm = "" if r["alm"] is None else f"{r['alm']:+.4f}"; almr = "" if r["alm_rel_pct"] is None else f"{r['alm_rel_pct']:+.2f}"
    spr = "" if r["spread_pct"] is None else f"{r['spread_abs']:.3f} ({r['spread_pct']:.2f} %); gap {r['gap_abs']:.3f}"
    L.append(f"| {r['q']} | {r['ours']:+.4f} | {r['off']:+.4f} | {r['ours'] - r['off']:+.4f} | {r['zhou']:+.4f} | {r['rel_pct']:+.2f} | {r['off_rel_pct']:+.2f} | {r['verdict']} | {alm} | {almr} | {spr} | {r['reading']} | {('%+.3f' % r['pp']) if 'pp' in r else ''} | {r['definition']} |")
L += ["", "## Last-revolution fluctuation of the tip (per window, whole revolution (t_end - 7.937 s, t_end]; A_1P / A_2P = amplitude of the 1P (0.126 Hz) / 2P harmonic by least squares)", "",
      f"T71 (corrected projector): {fl_on['n_windows']} windows from {fl_on['t0_s']:.2f} s to {fl_on['t_end_s']:.2f} s; T32 (old projector): {fl_off['n_windows']} windows to {fl_off['t_end_s']:.2f} s; both with gravity ON.", "",
      "| channel | T71 mean | T71 min | T71 max | T71 pk-pk | T71 A_1P | T71 A_2P | T32 mean | T32 min | T32 max | T32 pk-pk | T32 A_1P | T32 A_2P |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for name in fl_on["channels"]:
    a, o = fl_on["channels"][name], fl_off["channels"][name]
    L.append(f"| {name} | " + " | ".join(f"{a[k]:+.5f}" for k in ("mean", "min", "max", "pk_pk", "A_1P", "A_2P")) + " | " + " | ".join(f"{o[k]:+.5f}" for k in ("mean", "min", "max", "pk_pk", "A_1P", "A_2P")) + " |")
L += ["", "Zhou (p12, L98): the 1P (0.126 Hz) fluctuation of the tip deflections under the fixed condition is 'nearly simple harmonic' and 'excited by the gravity of the blade', the edgewise one 'dominated by the gravity of the blade'. The article states no amplitude in the text read for L98 (the amplitudes are in its figures, not read here): this table prints ours only and does not compare an amplitude with Zhou's.", "",
      f"Snapshot-phase spread of the axis reads (groups ending 60 / 58 / 56 s, max - min): flap {spread['flap']:.4f} m, edge {spread['edge']:.4f} m, rigid-slab torsion at z 117 {spread['tors_slab_117']:.4f} deg. WITH gravity the tip moves at 1P in the rotating frame: the four snapshots 2 s apart (54-60 s) are 1.5832 rad apart in azimuth, 0.0124 rad off a quarter revolution, so they cancel the 1P harmonic to about 1 % of its amplitude (|sin(2 dphi) / (4 sin(dphi / 2))|), and this spread is the residual of that cancellation, not a time spread.",
      f"Rigid-slab profile tail (z, rotation deg): {main['profile_tail']}",
      "The rigid-slab profile varies slab to slab near the tip (tail above): the two-slab extrapolation and the last-slab read inherit that variation, so a torsion read is only as sharp as the tail.",
      "Context (not Zhou's station): production twist at r/R 0.6 / 0.8 / 0.95 = " + " / ".join(f"{v:+.3f}" for v in ctx.values()) + " deg.", "",
      "## How the reads map to Zhou's definitions, and what does not map", "",
      "- Sign of flap: Zhou 'positive downstream' (docs / odd/tasks/composite-bend-twist-verdict.md:688); ours mesh Y = downwind = BD flap: same sign, direct comparison.",
      "- Sign of edge: Zhou 'positive toward the trailing edge', -1.22 m = toward the LE; the BD-frame axis read (-mesh X, mesh +X = LE, tests/.../test_blade_rated_twist.py:14-15) has the same convention; the csv node column has the opposite sign and is flipped in the rows above.",
      "- Sign of torsion: Zhou -3.60 deg 'toward feather' (p12; positive toward stall) = nose-down = negative on our frame (odd/tasks/rated-twist-sign-convention.md; test_blade_rated_twist.py:14-19); our mesh-sense rotation has the same sign.",
      "- Station: Zhou's values are tip values of the GEBT beam; ours are (a) the reference-axis read extrapolated to z 117 (0.5 m beyond the last slab) and (b) skin-node / outermost-strip reads. Torsion has no direct tip read: both candidates are shown and neither is declared Zhou's definition (L98: station and reference axis not stated).",
      "- Frame: our reads are in the straight blade root frame with the root twist as built (precone 0, so blade frame = rotor frame); Zhou's GEBT root-frame definition (whether the 15.6 deg root twist is inside the frame) is not stated (L98).",
      "- Gravity: ON in Zhou's flexible case per L98 (p12), stated in the results only; in this run (and in T32) [0, 0, -9.81] in the global frame, rotated by R^T(theta) to the blade frame every step, blade vertical (+Z) at theta = 0. Zhou's blade mass, gravity vector and starting azimuth are not stated; the mean of a 1P fluctuation over a revolution does not depend on the starting azimuth, the phase does.",
      "- Whether Zhou's Table 4 means are over a revolution, the 600 s or another window, and which platform case the 'Present' row is (fixed or surge), are not stated (L98). Zhou's aerodynamics is LL-FVW with Beddoes-Leishman (ours BEM), his structure a GEBT beam (ours a shell from the windIO v2 yaml), his coupling loose per step (ours iterated within the window); S14.",
      "- Definition of the means and deltas: CCBlade's integral (the per-window csv), the definition of the T26 / T32 rows. The nodal definition of D1-D3 (S5, L168 / L169 b) is not measured for this configuration: tools/l5tw_t65_nodal.py / l5tw_t63_torque.py are written for precone -4 / tilt -6 (PRECONE_DEG) and for the OpenFAST reference sets of that case.", ""]
(OUT / "zhou.md").write_text("\n".join(L) + "\n")
(OUT / "zhou.json").write_text(json.dumps({"rows": rows, "zhou": zv, "zhou_alm_gebt": ALM, "zhou_deltas_pct": zd, "main_reads": main, "snapshot_groups": groups, "spread": spread, "context": ctx, "fluct_t71": fl_on, "fluct_t32": fl_off,
                                          "rigid_t71": {k: rigid[k] for k in ("nodes", "elements", "thrust_N", "torque_Nm", "power_W")},
                                          "rigid_old_11780192": {k: rigid_old[k] for k in ("nodes", "elements", "thrust_N", "torque_Nm", "power_W")}}, indent=1))
print("\n".join(L))
