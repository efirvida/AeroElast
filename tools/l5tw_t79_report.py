"""L5 T79 (logs/l5_twoway/t79/README.md): the section arbiter report.  CLT integral of the yaml vs the three stored tables, station by station.

    scripts/aeroenv.sh python tools/l5tw_t79_report.py --out logs/l5_twoway/t79      # writes clt_stations.json and tables.md (about 4 minutes on the login node)

Reads only the yaml, the three tables and (for the mass gate) the yaml's own ``inertia_matrix``.  Writes nothing else.  Quantities, definitions and gates are those of README sections 2-5;
no band is applied here: the pre-set reading is done by the human reading ``tables.md`` against README section 7.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_section as S  # noqa: E402
import l5tw_t79_tables as TB  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402

YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
TABLES = {"deck": REPO / "logs/l3v2/bd_variants/deck_table.json", "shell": REPO / "logs/l3v2/sections/shell.json", "sonata": REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"}
ETAS = [round(0.2 + 0.05 * k, 2) for k in range(14)]  # 0.20 ... 0.85
BAND_ALL, BAND_MID = (0.2, 0.85), (0.25, 0.65)
VARIANTS = {
    "a": {},
    "a_notrunc": {"truncate": False},
    "a_hoopc": {"hoop_free": False},
    "a_pchip": {"interp": "pchip"},
    "a_webfull": {"trim_webs": False},
    "a_M8000": {"M": 8000},
}


def web_plane_points(blade: Y.Blade, st: Y.Station) -> list:
    """Web end points re-fitted onto the yaml's own web planes (root-frame y = offset, twist sign -1, README G-G ii): the intersection of MY outline with the plane."""
    out, th = st.outline, -np.radians(st.twist_deg)
    f0 = out.Pd[:, 0] * np.cos(th) + out.Pd[:, 1] * np.sin(th)
    pts = []
    for w in blade.webs:
        plane = Y._at(blade.anchors[w["name"]]["plane_intersection"]["offset"], st.eta)
        f = f0 - plane
        k = np.nonzero(f[:-1] * f[1:] <= 0.0)[0]
        if len(k) < 2:
            raise ValueError("web plane does not cut the outline twice")
        pts.append(tuple(out.Pd[kk] + (f[kk] / (f[kk] - f[kk + 1])) * (out.Pd[kk + 1] - out.Pd[kk]) for kk in (k[0], k[-1])))
    return pts


def clt_values(sec: S.Section, tors: S.Torsion) -> dict:
    red = S.reduce_bending(sec.EA, sec.S_c, sec.S_h, sec.I_cc, sec.I_hh, sec.I_ch)
    return {"EA": sec.EA, "edge": sec.I_cc, "flap": sec.I_hh, "hi": red["hi"], "lo": red["lo"], "offset_c": float(red["offset"][0]), "offset_h": float(red["offset"][1]),
            "angle_deg": red["angle_deg"], "gj_closed": tors.gj_closed, "gj_open": tors.gj_open, "gj": tors.gj, "mass": sec.mass, "mass_c": sec.M_c / sec.mass, "mass_h": sec.M_h / sec.mass, "area_by_name": dict(sec.area_by_name)}


def run_station(blade: Y.Blade, eta: float) -> dict:
    out = {}
    for name, opt in VARIANTS.items():
        o = dict(opt)
        M, interp = o.pop("M", 4000), o.pop("interp", "linear")
        st = Y.station(blade, eta, M, interp)
        res = S.integrate(st.outline, st.stacks, st.webs, **o)
        out[name] = clt_values(res, S.torsion(st.outline, res, st.webs))
        if name == "a":
            st0, res0 = st, res
    # web re-fit sensitivity and the lumped variants share station / result of variant a
    pts = web_plane_points(blade, st0)
    webs2 = [S.Web(a=p[0], b=p[1], plies=w.plies) for p, w in zip(pts, st0.webs)]
    res2 = S.integrate(st0.outline, st0.stacks, webs2)
    out["a_webplane"] = clt_values(res2, S.torsion(st0.outline, res2, webs2))
    # sensitivity: the TE is an open slit in the yaml as written (its arcs cover the open outline only); (1) torsion with the TE cell carrying no flow, (2) EI with a hypothetical closing wall of the end stack
    out["a_teopen"] = clt_values(res0, S.torsion(st0.outline, res0, st0.webs, te_open=True))
    first, last = st0.outline.point_at_s(0.0), st0.outline.point_at_s(st0.outline.perimeter)
    stack_end = [(m, t) for m, t in st0.stacks[0] if t > 0.0]
    t_end = sum(t for _, t in stack_end)
    c_te = 0.5 * (first[0] + last[0])
    wall = S.Web(a=(c_te - t_end / 2.0, first[1]), b=(c_te - t_end / 2.0, last[1]), plies=stack_end)
    res3 = S.integrate(st0.outline, st0.stacks, [*st0.webs, wall])
    out["a_teclose"] = clt_values(res3, S.torsion(st0.outline, res3, st0.webs))
    out["a_teclose"]["te_gap_m"] = float(np.hypot(*(first - last)))
    for name, own in (("b", False), ("bD", True)):
        lump = S.integrate_lumped(st0.outline, res0, st0.webs, own_bending=own)
        out[name] = clt_values(lump, S.torsion(st0.outline, res0, st0.webs))  # torsion: the wall mid-lines are the same flow lines in (a) and (b)
    g = Y.geometry_gates(blade, eta)
    out["gates"] = {"le_arc_error": g["le_arc_error"], "rthick_rel_error": g["rthick_rel_error"], "twist_sign": g["twist_sign"],
                    "web_plane_error_mm": [1000.0 * x for x in g["web_plane_error_m"][g["twist_sign"]]], "web_plane_error_other_sign_mm": [1000.0 * x for x in g["web_plane_error_m"][-g["twist_sign"]]]}
    return out


def table_row(tab: dict, i: int) -> dict:
    K = tab["K"][i]
    d = TB.decompose(K)
    return {"edge": TB.edge(K), "flap": TB.flap(K), "tors_raw": TB.torsion_raw(K), "hi": d["hi"], "lo": d["lo"], "gj_sc": d["gj_sc"], "ea": d["ea"], "offset_c": float(K[3, 2] / K[2, 2]),
            "offset_h": float(K[4, 2] / K[2, 2]), "angle_deg": d["angle_deg"], "mass": float(tab["M"][i][0, 0])}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--etas", type=float, nargs="*", default=ETAS)
    args = ap.parse_args()
    blade = Y.load(YAML)
    tabs = {k: TB.load(v) for k, v in TABLES.items()}
    eta_tab = tabs["deck"]["eta"]
    rows = {k: [] for k in tabs}
    clt = []
    ine = blade.raw["components"]["blade"]["structure"]["elastic_properties"]["inertia_matrix"]
    yaml_mass = []
    for eta in args.etas:
        i = int(np.argmin(np.abs(np.asarray(eta_tab) - eta)))
        assert abs(eta_tab[i] - eta) < 1e-9, (eta, eta_tab[i])
        for k in tabs:
            rows[k].append(table_row(tabs[k], i))
        clt.append(run_station(blade, eta))
        yaml_mass.append(float(np.interp(eta, ine["grid"], ine["mass"])))
        print("station", eta, "done", flush=True)
    res = {"etas": args.etas, "tables": rows, "clt": clt, "yaml_mass": yaml_mass, "sonata_interpolated_etas": [0.55], "arc_with_te_gap": Y.ARC_WITH_TE_GAP}
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "clt_stations.json").write_text(json.dumps(res, indent=1))
    print("wrote", args.out / "clt_stations.json")


if __name__ == "__main__":
    main()
