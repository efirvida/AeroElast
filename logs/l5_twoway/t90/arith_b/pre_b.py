"""T90b, BEFORE the job (README_b.md): the replica's prediction for the resampled-master build.  Arithmetic only (T79 integral on the SONATA-rule blend of resampled masters); no SONATA number.
Writes pre_b.json; README_b.md quotes it."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arith")); sys.path.insert(0, str(HERE.parents[3] / "tools"))
import t90_common as C
import l5tw_t90_blend as TB90
from t90_common import S, Y, TB

blade = C.load_blade()
spec = blade.raw["components"]["blade"]["outer_shape"]["airfoils"]
pos = [s["spanwise_position"] for s in spec]; names = [s["name"] for s in spec]

def master(name, resampled):
    xy = C._yaml_airfoil(blade, name)           # SONATA read_yaml_airfoil: list order, y re-centred
    if resampled:
        xy, _ = TB90.resample_master(xy, 201, 100)
        xy[:, 1] -= (xy[0, 1] + xy[-1, 1]) / 2.0
    return xy

def blend(eta, resampled):
    if eta in pos: return master(names[pos.index(eta)], resampled)
    mi = int(np.argmin([abs(p - eta) for p in pos])); iv = (mi, mi + 1) if eta > pos[mi] else (mi - 1, mi)
    k = (eta - pos[iv[0]]) / (pos[iv[1]] - pos[iv[0]])
    if names[iv[0]] == names[iv[1]]: return master(names[iv[0]], resampled)
    return TB90.index_blend(master(names[iv[0]], resampled), master(names[iv[1]], resampled), k)

S0 = TB.load(C.STYLE0)
out = {}
for eta in C.ETAS4:
    row = {"rthick": Y._at(blade.raw["components"]["blade"]["outer_shape"]["rthick"], eta)}
    res = {}
    for lab, unit in (("a", None), ("D", C.to_unit_grid(blend(eta, False), True)), ("Dr", C.to_unit_grid(blend(eta, True), True))):
        st = C.station_with(blade, eta, unit)
        sec = C.integrate(st, None, None)
        tors = S.torsion(st.outline, sec, st.webs)
        v = C.values(sec)
        res[lab] = {"flap": v["flap"], "edge": v["edge"], "EA": v["EA"], "mass": v["mass"], "gj": tors.gj,
                    "tc_list": (TB90.outline_tc(blend(eta, lab == "Dr")) if lab != "a" else C.thickness(Y.unit_airfoil(blade, eta)))}
    i = C.idx(S0, eta); K, M = S0["K"][i], S0["M"][i]; dec = TB.decompose(K)
    s0 = {"flap": K[4, 4], "edge": K[3, 3], "EA": K[2, 2], "mass": M[0, 0], "gj_sc": dec["gj_sc"]}
    row["replica"] = res; row["stored_style0"] = s0
    row["pred"] = {  # predicted measured value of the resampled-master build
        "tc_over_rthick": res["Dr"]["tc_list"] / row["rthick"], "tc_A_over_rthick": res["D"]["tc_list"] / row["rthick"],
        "flap_over_integral_replica": res["Dr"]["flap"] / res["a"]["flap"], "flap_over_integral_corrected": s0["flap"] / res["a"]["flap"] * res["Dr"]["flap"] / res["D"]["flap"],
        "edge_over_integral_corrected": s0["edge"] / res["a"]["edge"] * res["Dr"]["edge"] / res["D"]["edge"],
        "EA_over_integral_corrected": s0["EA"] / res["a"]["EA"] * res["Dr"]["EA"] / res["D"]["EA"],
        "mass_over_integral_corrected": s0["mass"] / res["a"]["mass"] * res["Dr"]["mass"] / res["D"]["mass"],
        "B_over_stored: flap": res["Dr"]["flap"] / res["D"]["flap"], "edge": res["Dr"]["edge"] / res["D"]["edge"], "EA": res["Dr"]["EA"] / res["D"]["EA"], "mass": res["Dr"]["mass"] / res["D"]["mass"], "GJ": res["Dr"]["gj"] / res["D"]["gj"],
        "stored_over_integral": {q: s0[q] / res["a"][q] for q in ("flap", "edge", "EA", "mass")},
    }
    out[f"{eta:.2f}"] = row
    p = row["pred"]
    print(f"{eta} rthick {row['rthick']:.4f} | A tc/rthick {p['tc_A_over_rthick']:.4f} -> B tc/rthick {p['tc_over_rthick']:.4f} | flap/a: stored {s0['flap'] / res['a']['flap']:.3f} replicaB {p['flap_over_integral_replica']:.3f} corrB {p['flap_over_integral_corrected']:.3f} | edge/a stored {s0['edge'] / res['a']['edge']:.3f} corrB {p['edge_over_integral_corrected']:.3f} | EA/a stored {s0['EA'] / res['a']['EA']:.3f} corrB {p['EA_over_integral_corrected']:.3f} | mass/a stored {s0['mass'] / res['a']['mass']:.3f} corrB {p['mass_over_integral_corrected']:.3f} | B/A(replica) GJ {p['GJ']:.4f} flap {p['B_over_stored: flap']:.4f} edge {p['edge']:.4f} EA {p['EA']:.4f} mass {p['mass']:.4f}", flush=True)
(HERE / "pre_b.json").write_text(json.dumps(out, indent=1, default=float))
