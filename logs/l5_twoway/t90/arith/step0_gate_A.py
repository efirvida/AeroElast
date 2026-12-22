"""T90 step 0: G-0 (T79 functions reproduce their stored variant a), item A (size of what H0 would have been; shell inset sign on the cached S-1 raw arrays), carbon shares s_K, s_M of README 3 rows F and 3.1."""

from __future__ import annotations

import dataclasses
import glob
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C  # noqa: E402
from t90_common import S, Y  # noqa: E402

blade = C.load_blade()
t79 = C.load_json(C.T79)
out = {"etas": C.ETAS4}


def only(blade, name, kind):
    """Blade whose materials other than `name` carry a negligible weight (E := 1 Pa for stiffness, rho-weighted copy for mass)."""
    mats = {}
    for k, m in blade.mats.items():
        w = (m.E1 if kind == "E" else m.rho) if m.name == name else 1e-6
        mats[k] = S.Mat(w, w, 0.0 if kind == "rho" else m.nu12, m.G12, m.rho, m.name)
    return dataclasses.replace(blade, mats=mats)


rows = []
for eta in C.ETAS4:
    k = t79["etas"].index(eta)
    st = Y.station(blade, eta, 4000)
    a = C.values(S.integrate(st.outline, st.stacks, st.webs))
    stored = t79["clt"][k]["a"]
    g0 = {q: a[q] / stored[q] - 1.0 for q in ("EA", "edge", "flap", "mass")}
    # carbon shares
    bE = only(blade, "CarbonUD", "E")
    stE = Y.station(bE, eta, 4000)
    cE = S.integrate(stE.outline, stE.stacks, stE.webs)
    br = only(blade, "CarbonUD", "rho")
    stR = Y.station(br, eta, 4000)
    cR = S.integrate(stR.outline, stR.stacks, stR.webs)
    # total mass-weighted moments
    rb = C.rho_blade(blade)
    stRho = Y.station(rb, eta, 4000)
    rho = S.integrate(stRho.outline, stRho.stacks, stRho.webs)
    s_K = cE.I_hh / a["flap"]
    s_Kedge = cE.I_cc / a["edge"]
    s_M = cR.I_hh / rho.I_hh
    s_Medge = cR.I_cc / rho.I_cc
    # H0: size of what a missing half-thickness offset would have been: (1 - t_cap / (2 h))^2 with h the rms carbon lever about the reference axis
    tcap = Y._at(next(l for l in blade.layers if l["name"] == "Spar_Cap_SS")["thickness"], eta)
    h_rms = float(np.sqrt(cE.I_hh / cE.EA))
    h0 = (1.0 - tcap / (2.0 * h_rms)) ** 2
    rows.append({"eta": eta, "G0_rel_diff_vs_stored_variant_a": g0, "t_cap_m": tcap, "h_rms_carbon_m": h_rms, "H0_factor": h0, "s_K_flap": s_K, "s_K_edge": s_Kedge, "s_M_flap": s_M, "s_M_edge": s_Medge,
                 "rho_I_hh": rho.I_hh, "rho_I_cc": rho.I_cc, "rho_mass": rho.mass})
    print(f"eta {eta}: G-0 max|rel| {max(abs(v) for v in g0.values()):.2e}  t_cap {tcap:.4f}  h_rms {h_rms:.3f}  H0 {h0:.4f}  s_K {s_K:.3f}/{s_Kedge:.3f}  s_M {s_M:.3f}/{s_Medge:.3f}", flush=True)
out["stations"] = rows

# ---- shell inset sign on the cached raw arrays of the S-1 mesh (cache key 6a32ea37...)
p = glob.glob(os.environ["SCRATCH"] + "/tmp/v2_blade_cache/v2blade-6a32ea37*.npz")[0]
z = np.load(p, allow_pickle=True)
nodes, elements, surfaces, normals, offsets, areas = (z[k] for k in ("nodes", "elements", "surfaces", "normals", "offsets", "areas"))
skin = np.nonzero(surfaces == "skin")[0]
cen = np.array([nodes[e[e >= 0]].mean(0) for e in elements[skin]])
zb = np.round(nodes[:, 2] / 0.05).astype(int)
bins = np.unique(zb)
bz = np.array([nodes[zb == b, 2].mean() for b in bins])
bc = np.array([nodes[zb == b, :2].mean(0) for b in bins])


def centre_at(zq):
    """Section centre (mean of the nodes of the nearest z-bins), linear in z."""
    return np.array([np.interp(zq, bz, bc[:, 0]), np.interp(zq, bz, bc[:, 1])])


inward = np.array([normals[k][:2] @ (centre_at(cen[j, 2]) - cen[j, :2]) for j, k in enumerate(skin)])  # > 0: the normal points toward the section centre
n_out = int((inward < 0).sum())
n_in = int((inward > 0).sum())
neg_off = int((offsets[skin] < 0).sum())
pos_off = int((offsets[skin] > 0).sum())
zero_off = int((offsets[skin] == 0).sum())
# displacement actually applied by gmsh_blade.inset: offset_mean * n_hat; its component along the outward direction (sign of the displacement relative to the section centre)
arrays = {"nodes": nodes, "elements": elements, "surfaces": surfaces, "normals": normals, "offsets": offsets, "areas": areas, "params": z["params"]}
sys.path.insert(0, str(C.REPO / "src"))
x_mid = None
try:
    from aeroelast.core.mesh.gmsh_blade import inset  # production function

    x_mid = inset(arrays)
except Exception as e:  # noqa: BLE001
    print("production inset not importable here:", type(e).__name__, str(e)[:100])
if x_mid is None:
    nsum, osum, wsum = np.zeros_like(nodes), np.zeros(len(nodes)), np.zeros(len(nodes))
    for k in skin:
        ids = elements[k][elements[k] >= 0]
        nsum[ids] += areas[k] * normals[k]
        osum[ids] += areas[k] * offsets[k]
        wsum[ids] += areas[k]
    mv = wsum > 0
    x_mid = nodes.copy()
    x_mid[mv] += (osum[mv] / wsum[mv])[:, None] * nsum[mv] / np.maximum(np.linalg.norm(nsum[mv], axis=1), 1e-300)[:, None]
d = x_mid - nodes
skin_nodes = np.unique(elements[skin][elements[skin] >= 0])
inward_disp = np.array([d[i, :2] @ (centre_at(nodes[i, 2]) - nodes[i, :2]) for i in skin_nodes])
move = np.linalg.norm(d[skin_nodes], axis=1)
res = {"cache_file": os.path.basename(p), "skin_elements": int(len(skin)), "normal_points_toward_section_centre": n_in, "normal_points_away_from_section_centre": n_out,
       "offsets_negative": neg_off, "offsets_positive": pos_off, "offsets_zero": zero_off, "skin_nodes": int(len(skin_nodes)),
       "nodes_displaced_toward_centre": int((inward_disp > 0).sum()), "nodes_displaced_away_from_centre": int((inward_disp < 0).sum()), "mean_displacement_m": float(move.mean()), "max_displacement_m": float(move.max())}
out["shell_inset_sign"] = res
print(json.dumps(res, indent=1))
Path(__file__).with_name("step0_gate_A.json").write_text(json.dumps(out, indent=1, default=float))
