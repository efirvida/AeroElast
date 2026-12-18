"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md B2): the spanwise profiles of twist, flap and edge of run 11790528 against OpenFAST (stored set and the first-order q0 carrier).

    PYTHONPATH=$SCRATCH/tmp/l5_t64/snap60/src:$PWD scripts/aeroenv.sh python tools/l5tw_t68_profiles.py --out logs/l5_twoway/t68

Ours: the mean field of the four snapshots (``logs/l5_twoway/t64/long/means.npz``), twist by the reads of ``l5tw_t53_reads.strip_reads`` on the 53 production strip rings (the production ring read = ``skin_arc``, the T61 box_skin
read = ``skin_between_arc``, ``skin_web``, ``equal``), the rigid-slab read of ``l5tw_t5d_defs.ours_profiles`` as a diagnostic (S16: never a verdict), flap / edge by the rigid-slab axis fit in the straight blade frame; OpenFAST:
``read_of_run`` of ``l5tw_t68_span`` (``outputs of `openfast` ``).  Gate G-B0a (README 2.2): the re-read of the production twist equals the run's own csv twist.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402

GATE_B0A_STATION_DEG = 0.005
GATE_B0A_STRIPS_DEG = 0.02
TWIST_STATIONS = (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
BEND_STATIONS = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
R_ROTOR, R_HUB = C5.R_ROTOR, C5.R_HUB


def station_values(r, values, stations, r_ref: float) -> np.ndarray:
    """Linear interpolation of a strip series at ``station * r_ref`` on the strips where it is defined (finite); outside the defined range ``nan`` (no extrapolation).  ``r`` must increase."""
    r, v = np.asarray(r, float), np.asarray(values, float)
    if not np.all(np.diff(r) > 0):
        raise ValueError("strip radii must be strictly increasing")
    m = np.isfinite(v)
    return np.interp(np.asarray(stations, float) * r_ref, r[m], v[m], left=np.nan, right=np.nan)


def gap_summary(stations, ours, ref) -> dict:
    """``gap = ours - ref`` at the stations, the gap at the last defined station, the first station with ``|gap| > 1/2 |tip gap|`` and the station closing the interval of the largest ``|increment|`` (README B2)."""
    st = np.asarray(stations, float)
    gap = np.asarray(ours, float) - np.asarray(ref, float)
    ok = np.isfinite(gap)
    tip = float(gap[ok][-1])
    first = SP.first_station_exceeding(st[ok], gap[ok], SP.GAP_HALF)
    return {"gap": gap, "tip_gap": tip, "first_above_half_tip_gap": first, "largest_increment_at": SP.largest_increment_station(st[ok], gap[ok]) if ok.sum() > 1 else None}


def gate_b0a(closure: dict) -> dict:
    """README G-B0a: ``|reread - csv|`` at the stations <= 0.005 deg and over the strips r/R >= 0.5 <= 0.02 deg (``l5tw_t53_reads.build`` ``closure``)."""
    a, b = abs(closure["reread_minus_csv_station"]), abs(closure["max_abs_reread_minus_csv_strips_ge_0.5R"])
    return {"station_deg": a, "strips_deg": b, "limits_deg": [GATE_B0A_STATION_DEG, GATE_B0A_STRIPS_DEG], "pass": bool(a <= GATE_B0A_STATION_DEG and b <= GATE_B0A_STRIPS_DEG)}


GATE_B0B_M = 0.02


def gate_b0b(profile_tip: float, row_value: float) -> dict:
    """README G-B0b: our flap / edge profile extrapolated to z = 117 m equals the tip row F1 / E1 of the table within 0.02 m."""
    m = abs(profile_tip - row_value)
    return {"max_abs": m, "limit": GATE_B0B_M, "pass": bool(m <= GATE_B0B_M)}


def _gap_rows(name: str, stations, ours, of_sets: dict, key: str, unit: str) -> list[str]:
    lines = []
    for sname, ref in of_sets.items():
        g = gap_summary(stations, ours, ref)
        lines.append(f"| {name} | {sname} | " + " | ".join("n/a" if not np.isfinite(x) else f"{x:+.3f}" for x in g["gap"]) + f" | {g['tip_gap']:+.3f} {unit} | {g['first_above_half_tip_gap']} | {g['largest_increment_at']} |")
    return lines


def build(means: Path, of_doc: dict, snap_src: str) -> dict:
    """Profiles at the stations: ours (several reads) against OpenFAST ``stored`` and ``carrier_fo``; flap and edge in the BeamDyn frame, twist in the mesh sense (degrees)."""
    SP.import_proof("aeroelast", snap_src)  # before any tool that edits sys.path
    import l5tw_t33_twist_diag as T33
    import l5tw_t53_reads as C53
    import l5tw_t5d_defs as D
    import l5tw_t5f_core as F

    T33.FIELDS["t64"] = ("n20", means)
    C53.FIELD_TAGS["t64"] = "t64"
    reads = C53.build("t64")
    ref_r = np.asarray(reads["ref_r"], float)
    sets = {k: of_doc["sets"][k] for k in ("stored", "carrier_fo")}
    out: dict = {"means": str(means), "stations": {"twist": list(TWIST_STATIONS), "bend": list(BEND_STATIONS)}, "gate_B0a": gate_b0a(reads["closure"]), "twist": {}, "flap": {}, "edge": {}, "reads_station_095": reads["station"]}
    # ---- twist: ours reads (mesh sense), OpenFAST RDzr
    ours_tw = {"production ring (skin_arc)": reads["strips"]["skin_arc"], "box_skin (skin_between_arc)": reads["strips"]["skin_between_arc"], "skin_web": reads["strips"]["skin_web"], "equal weights": reads["strips"]["equal"]}
    ref_tw = {s: np.interp(np.asarray(TWIST_STATIONS) * R_ROTOR - R_HUB, v["flex"]["z_qp"], v["flex"]["bd"]["rdzr_deg"]) for s, v in sets.items()}
    out["twist"]["ours"] = {k: station_values(ref_r, v, TWIST_STATIONS, R_ROTOR).tolist() for k, v in ours_tw.items()}
    out["twist"]["of"] = {s: v.tolist() for s, v in ref_tw.items()}
    # ---- flap / edge / rigid-slab rotation of ours (straight blade frame, rigid-slab axis fit) and OpenFAST
    mz = np.load(means)
    X, U = mz["X"], mz["U"]
    sup = np.linalg.norm(U, axis=1) > 0.0
    Xb, Ub = F.blade_frame_fields(X[sup], U[sup], SP.PRECONE_DEG)
    kp = np.asarray(sets["stored"]["flex"]["kp"])
    pr = D.ours_profiles(Xb, Ub, kp)
    z_st = np.asarray(BEND_STATIONS) * R_ROTOR - R_HUB
    out["flap"]["ours"] = {"rigid-slab axis fit": np.interp(z_st, pr["z"], pr["flap"]).tolist()}
    out["edge"]["ours"] = {"rigid-slab axis fit": np.interp(z_st, pr["z"], pr["edge"]).tolist()}
    out["flap"]["of"] = {s: np.interp(z_st, v["flex"]["z_qp"], v["flex"]["bd"]["flap"]).tolist() for s, v in sets.items()}
    out["edge"]["of"] = {s: np.interp(z_st, v["flex"]["z_qp"], v["flex"]["bd"]["edge"]).tolist() for s, v in sets.items()}
    out["twist"]["ours"]["rigid-slab (diagnostic)"] = np.interp(np.asarray(TWIST_STATIONS) * R_ROTOR - R_HUB, pr["z"], pr["rot_deg"]).tolist()
    import l5tw_t5d_core as C

    rows = {r["id"]: r for r in json.load(open(REPO / "logs/l5_twoway/t64/long/rebase/table.json"))["rows"]}
    out["gate_B0b"] = {"flap (F1)": gate_b0b(float(C.extrapolate_to(pr["z"], pr["flap"], 117.0)), rows["F1"]["ours"]), "edge (E1)": gate_b0b(float(C.extrapolate_to(pr["z"], pr["edge"], 117.0)), rows["E1"]["ours"])}
    out["axial_tip"] = {"ours_slab_fit_last": float(pr["axial"][-1]), "z_last": float(pr["z"][-1])}
    # ours total-axis shortening estimate from our slab profile of flap / edge (BeamDyn frame) plus the reference axis
    zs = pr["z"]
    s_ours = SP.shortening_estimate_total(zs, np.interp(zs, kp[:, 2], kp[:, 0]), np.interp(zs, kp[:, 2], kp[:, 1]), pr["flap"], pr["edge"])
    out["shortening_ours"] = {"s_total_axis_tip": float(s_ours[-1]), "axial_tip_slab_fit": float(pr["axial"][-1]), "z_last": float(zs[-1]), "profile_z": zs.tolist(), "axial_profile": pr["axial"].tolist(), "s_profile": s_ours.tolist()}
    out["ours_axis_flap_edge_profile"] = {"z": pr["z"].tolist(), "flap": pr["flap"].tolist(), "edge": pr["edge"].tolist(), "rot_deg": pr["rot_deg"].tolist()}
    return out


def render(doc: dict) -> str:
    L = ["# L5 T68 B2: spanwise profiles of ours (run 11790528, N20, mean of the four snapshots 54 / 56 / 58 / 60 s) against OpenFAST\n",
         (f"G-B0a (re-read of the production twist against the run's csv): station {doc['gate_B0a']['station_deg']:.4f} deg (limit {GATE_B0A_STATION_DEG}), strips r/R >= 0.5 {doc['gate_B0a']['strips_deg']:.4f} deg "
          f"(limit {GATE_B0A_STRIPS_DEG}): {'PASS' if doc['gate_B0a']['pass'] else 'FAIL'}\n")]
    L.append("G-B0b (profile tip at z = 117 m against the table row): " + "; ".join(f"{k} {v['max_abs']:.4f} m ({'PASS' if v['pass'] else 'FAIL'})" for k, v in doc["gate_B0b"].items()) + "\n")
    for q, unit, st in (("twist", "deg", doc["stations"]["twist"]), ("flap", "m", doc["stations"]["bend"]), ("edge", "m", doc["stations"]["bend"])):
        L += [f"## {q} ({unit}), stations r/R (hub datum)\n", "| series | " + " | ".join(f"{x}" for x in st) + " |", "|---|" + "---|" * len(st)]
        for k, v in doc[q]["ours"].items():
            L.append(f"| ours {k} | " + " | ".join("n/a" if not np.isfinite(x) else f"{x:+.4f}" for x in v) + " |")
        for k, v in doc[q]["of"].items():
            L.append(f"| OpenFAST {k} | " + " | ".join(f"{x:+.4f}" for x in v) + " |")
        L += ["", f"Gap (ours - OpenFAST), {unit}; first station with |gap| > half of the tip gap; station closing the largest increment\n", "| ours read | OpenFAST set | " + " | ".join(f"{x}" for x in st) + " | tip gap | first > 1/2 tip gap | largest increment at |", "|---|---|" + "---|" * (len(st) + 3)]
        for k, v in doc[q]["ours"].items():
            L += _gap_rows(k, st, np.asarray(v), {s: np.asarray(x) for s, x in doc[q]["of"].items()}, q, unit)
        L.append("")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    ap.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    ap.add_argument("--snap-src", required=True, help="src of the run's own snapshot (aeroelast must come from under it, exit 5 otherwise)")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    doc = build(a.means, json.load(open(a.of)), a.snap_src)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "profiles.json").write_text(json.dumps(doc))
    (a.out / "profiles.md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
