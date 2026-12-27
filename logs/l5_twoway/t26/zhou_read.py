"""L5 T26: the flexible Zhou-configuration run (tilt 0, precone 0, straight structure) against Zhou et al. 2025 (Energy 336:138488) and the rigid twin 11780192.

    scripts/aeroenv.sh python -u logs/l5_twoway/t26/zhou_read.py <run dir> [<dir with means.npz, report.json>]   (repo root; default logs/l5_twoway/t26; writes zhou.md / zhou.json there)

Inputs: the report.json of tools/l5tw_t5f_report.py (unchanged, run with --cone-deg 0 and --rigid logs/l5_twoway/zhou/rigid_zhou00_N20.json; its OpenFAST / deck columns are for tilt -6 / precone -4
and are NOT used here), means.npz of tools/l5tw_t5f_core.py (snapshots 54/56/58/60 s), the run's snapshots (phase-sampling spread, cone 0 instead of logs/l5_twoway/t23/sampling_spread.py's -4).
Zhou values: read from tests/validation/blade/test_blade_rated_twist.py:76-84 and asserted equal to the values carried by the report tool.
Verdict = S5 band 5 % (tools/l5tw_t5_core.verdict), nothing widened; a quantity with no mappable read is printed as such, not as a number.
Sign / frame / station of each read (AGENTS physics discipline 4): see the 'definition' column, README.md of this directory and the mapping section of the output."""
import json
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
TESTFILE = REPO / "tests/validation/blade/test_blade_rated_twist.py"
rep = json.loads((OUT / "report.json").read_text())
rigid = json.loads((REPO / "logs/l5_twoway/zhou/rigid_zhou00_N20.json").read_text())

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
tmp = Path(tempfile.mkdtemp(prefix="t26_spread_"))   # system temp, not the repository
groups = {}
for t_end in (60.0, 58.0, 56.0):
    times = F.snapshot_times(t_end, 2.0)
    fl = F.snapshot_mean_fields(RUN, times)
    np.savez(tmp / f"m_{int(t_end)}.npz", X=fl["X"], U=fl["U"], F=fl["F"])
    groups[f"{times[0]:.0f}-{times[-1]:.0f} s"] = tip_reads(tmp / f"m_{int(t_end)}.npz")
spread = {q: float(max(g[q] for g in groups.values()) - min(g[q] for g in groups.values())) for q in ("flap", "edge", "tors_slab_117", "tors_slab_last")}

rows = []   # (quantity, ours, Zhou, definition of ours)
def add(q, ours, ref, definition):
    rel = C.pct(ours, ref)
    rows.append({"q": q, "ours": ours, "zhou": ref, "rel_pct": rel, "verdict": C5.verdict(rel), "definition": definition})
add("thrust MN, rigid twin (11780192)", rigid["thrust_N"] / 1e6, zv["rigid_MN"], "BEM-only, same mesh and configuration (L78)")
add("power MW, rigid twin", rigid["power_W"] / 1e6, zv["rigid_MW"], "BEM-only")
add("thrust MN, flexible (last-revolution mean)", b["thrust_MN"], zv["flex_MN"], "per-window csv, last whole revolution")
add("power MW, flexible", b["power_MW"], zv["flex_MW"], "per-window csv, last whole revolution")
for q, nm, ref in (("thrust_MN", "thrust", zd["thrust"]), ("power_MW", "power", zd["power"])):
    d = vs["delta_pct"][q]
    rows.append({"q": f"flex-minus-rigid {nm} % of rigid", "ours": d, "zhou": ref, "rel_pct": C.pct(d, ref), "pp": d - ref, "verdict": C5.verdict(C.pct(d, ref)),
                 "definition": "(flexible mean - rigid twin 11780192) / rigid twin; Zhou (flexible - rigid) / rigid from Table 6"})
add("tip flap m, BeamDyn-like axis read z 117", main["flap"], zv["tip_flap_m"], "BD frame flap = mesh Y (downwind +), reference axis, rigid-slab fit extrapolated to z 117; mean of 4 snapshots 54-60 s")
add("tip flap m, tip node (csv Tip Disp Y)", b["tip_flap_m"], zv["tip_flap_m"], "mesh Y of the preCICE watchpoint node, last-revolution mean (a skin node, not the reference axis)")
add("tip edge m, axis read z 117 (BD frame)", main["edge"], zv["tip_edge_m"], "BD frame edge = -mesh X: negative = toward the leading edge; Zhou: positive toward the trailing edge, so the signs are the same convention")
add("tip edge m, tip node (csv Tip Disp X, sign flipped)", -b["tip_edge_m"], zv["tip_edge_m"], "csv column is mesh X (+ = toward LE); -X puts it in the BD / Zhou sign")
add("tip torsion deg, production tip strip (r 120.97)", b["twist"]["last_strip"], zv["tip_twist_deg"], "elastic section rotation of the outermost BEM strip, skin wall-length weights, mesh sense (nose-down negative); the tip ring is distorted by the cap (L26)")
add("tip torsion deg, rigid-slab, extrapolated to z 117", main["tors_slab_117"], zv["tip_twist_deg"], f"6-parameter rigid slab fit of the 0.5 m slab, last slab z {main['z_last']:.2f}, linear continuation of the last two slabs to z 117")
add("tip torsion deg, rigid-slab, last slab (no extrapolation)", main["tors_slab_last"], zv["tip_twist_deg"], f"same fit at the last slab, z {main['z_last']:.2f} (0.75 m inboard of the tip)")
ctx = {f"twist_prod_{x}": ver[f"twist_prod_{x}"]["ours"] for x in ("0.6", "0.8", "0.95")}

L = ["# L5 T26: Zhou-configuration flexible run (tilt 0, precone 0, straight) vs Zhou et al. 2025", "",
     f"Run `{RUN}`; mesh: merged gmsh N20 (coupling 33091 nodes / 33138 elements), K_G key false, 1e-6, structural velocity on, 60 s. Rigid twin 11780192 (same mesh and configuration). Verdict = S5 band 5 % (tool), nothing widened.",
     f"Zhou values: `tests/validation/blade/test_blade_rated_twist.py` lines " + ", ".join(f"{k} :{ln}" for k, (v, ln) in Z.items()) + " (thrust / power: Table 6; tip deflections: Table 4 per the comment at :81).", "",
     "| quantity | ours | Zhou | ours vs Zhou % | pp (deltas) | S5 | definition of our read |", "|---|---|---|---|---|---|---|"]
for r in rows:
    L.append(f"| {r['q']} | {r['ours']:+.4f} | {r['zhou']:+.4f} | {r['rel_pct']:+.2f} | {('%+.3f' % r['pp']) if 'pp' in r else ''} | {r['verdict']} | {r['definition']} |")
L += ["", f"Snapshot-phase spread of the axis reads (groups ending 60 / 58 / 56 s, max - min): flap {spread['flap']:.4f} m, edge {spread['edge']:.4f} m, rigid-slab torsion at z 117 {spread['tors_slab_117']:.4f} deg.",
      f"Rigid-slab profile tail (z, rotation deg): {main['profile_tail']}",
      "The rigid-slab profile varies slab to slab near the tip (tail above): the two-slab extrapolation and the last-slab read inherit that variation, so a torsion read is only as sharp as the tail; the spread above is the snapshot-phase spread, not this.",
      "Context (not Zhou's station): production twist at r/R 0.6 / 0.8 / 0.95 = " + " / ".join(f"{v:+.3f}" for v in ctx.values()) + " deg.", "",
      "## How the reads map to Zhou's definitions, and what does not map", "",
      "- Sign of flap: Zhou 'positive downstream' (docs / odd/tasks/composite-bend-twist-verdict.md:688); ours mesh Y = downwind = BD flap: same sign, direct comparison.",
      "- Sign of edge: Zhou 'positive toward the trailing edge', -1.22 m = toward the LE; the BD-frame axis read (-mesh X, mesh +X = LE, tests/.../test_blade_rated_twist.py:14-15) has the same convention; the csv node column has the opposite sign and is flipped in the row above.",
      "- Sign of torsion: Zhou -3.60 deg 'toward feather, reduces the angle of attack' = nose-down = negative on our frame (odd/tasks/rated-twist-sign-convention.md; test_blade_rated_twist.py:14-19); our mesh-sense rotation has the same sign.",
      "- Station: Zhou's values are tip values of the GEBT beam; ours are (a) the reference-axis read extrapolated to z 117 (0.5 m beyond the last slab) and (b) skin-node / outermost-strip reads. Torsion has no direct tip read: both candidates are shown and neither is declared Zhou's definition.",
      "- Frame: our reads are in the straight blade root frame with the root twist as built (precone 0, so blade frame = rotor frame); Zhou's GEBT root-frame definition (whether the 15.6 deg root twist is inside the frame) is not stated in the repository.",
      "- Not mappable / open: Zhou's aerodynamics is LL-FVW (ours BEM), his structure a GEBT beam (ours a shell from the windIO v2 yaml); gravity is off in our solid (solid.yaml header), whether Zhou's Table 4 means include it is not stated; his tilt / precone 0/0 and 'fixed condition' are the repository's reading (L61 / L76), the paper was not re-read for this task.", ""]
(OUT / "zhou.md").write_text("\n".join(L) + "\n")
(OUT / "zhou.json").write_text(json.dumps({"rows": rows, "zhou": zv, "zhou_deltas_pct": zd, "main_reads": main, "snapshot_groups": groups, "spread": spread, "context": ctx}, indent=1))
print("\n".join(L))
