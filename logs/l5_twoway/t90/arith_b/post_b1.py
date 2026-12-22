"""T90b after the job, part 1: controls C1-C5 and the measured quantities (outline t/c, areas, K, M) of the A and B builds against the pre-set predictions (README_b.md; pre_b.json)."""
import json, os, sys, hashlib
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "tools")); sys.path.insert(0, str(HERE.parent / "arith"))
import twist_p1 as tp
import t90_common as C
from t90_common import TB
OUT = REPO / "logs/l5_twoway/t90/sonata"; TAB = Path(os.environ["SCRATCH"]) / "l5_twoway/t90"
ETAS = C.ETAS4
S0 = TB.load(C.STYLE0); t79 = C.load_json(C.T79); pre = C.load_json(HERE / "pre_b.json")
areas84 = C.load_json(C.AREAS0)["stations"]
oA, oB, oA2 = (C.load_json(OUT / f) for f in ("outline_A.json", "outline_B.json", "outline_A2_style2.json"))

def station(root, eta):
    st, k, m = tp.parse_blade(Path(root) / f"eta_{eta:.6f}" / "IEA-15-240-RWT_BeamDyn_Blade.dat")
    assert abs(st[0] - eta) < 1e-6
    return k[0], m[0]

res, lines = {}, []
def P(s=""):
    lines.append(s); print(s)

P("## controls")
for e in ETAS:
    key = f"{e:.6f}"
    # C1 areas vs T84
    a_new, a_old = oA["stations"][key]["areas"], areas84[key]["areas"]
    c1 = max(abs(a_new[k] / a_old[k] - 1) for k in a_old)
    # C2 K, M vs stored S0
    K, M = station(TAB / "tables_A", e)
    i = C.idx(S0, e)
    c2k = float(np.max(np.abs(K - np.asarray(S0["K"][i])) / (np.abs(np.asarray(S0["K"][i])) + 1e-30 * 0 + 1e-300)))
    scale = np.max(np.abs(np.asarray(S0["K"][i]))); c2k_abs = float(np.max(np.abs(K - np.asarray(S0["K"][i]))) / scale)
    c2m_abs = float(np.max(np.abs(M - np.asarray(S0["M"][i]))) / np.max(np.abs(np.asarray(S0["M"][i]))))
    rth = pre[f"{e:.2f}"]["rthick"]
    tcA = oA["stations"][key]["summary"]["tc_outline"]; tcm = oA["stations"][key]["summary"]["tc_mesh"]
    P(f"eta {e:.2f}: C1 max|area_new/area_T84 - 1| = {c1:.2e}; C2 max|K_new - K_S0| / max|K_S0| = {c2k_abs:.2e}, M {c2m_abs:.2e}; C3/C4 tc outline {tcA:.5f} mesh {tcm:.5f} (|diff| {abs(tcA - tcm):.5f}), A/rthick {tcA / rth:.4f}; frame_from {oA['stations'][key]['frame_from']} errors {oA['stations'][key]['errors']}")
    res[e] = {"C1": c1, "C2K": c2k_abs, "C2M": c2m_abs}
P(f"C3 style 2 vs style 0 at 0.50: tc {oA2['stations']['0.500000']['summary']['tc_outline']:.6f} vs {oA['stations']['0.500000']['summary']['tc_outline']:.6f}; areas style 2 CarbonUD {oA2['stations']['0.500000']['areas']['CarbonUD']:.5f} (style 0 {oA['stations']['0.500000']['areas']['CarbonUD']:.5f})")
P("C5 yaml sha256 (original) before/after the job: see job log; now " + hashlib.sha256((REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml").read_bytes()).hexdigest())

P("\n## outline t/c: predicted vs measured")
P("| eta | rthick | A pred | A measured (outline / mesh) | A / rthick | diff to pred | line (0.975 rthick) | B pred | B measured (outline / mesh) | B / rthick |")
P("|---|---|---|---|---|---|---|---|---|---|")
for e in ETAS:
    key = f"{e:.6f}"; p = pre[f"{e:.2f}"]; rth = p["rthick"]
    a, b = oA["stations"][key]["summary"], oB["stations"][key]["summary"]
    predA, predB = p["pred"]["tc_A_over_rthick"] * rth, p["pred"]["tc_over_rthick"] * rth
    P(f"| {e:.2f} | {rth:.4f} | {predA:.4f} | {a['tc_outline']:.5f} / {a['tc_mesh']:.5f} | {a['tc_outline'] / rth:.4f} | {a['tc_outline'] - predA:+.5f} | {0.975 * rth:.4f} | {predB:.4f} | {b['tc_outline']:.5f} / {b['tc_mesh']:.5f} | {b['tc_outline'] / rth:.4f} |")

P("\n## quantities of the A and B tables against the integral a (stored T79 variant a) and the stored S0")
P("| eta | quantity | S0 stored / a | A / a | B / a | pred B / a | B / A | pred B / A | A vs S0 |")
P("|---|---|---|---|---|---|---|---|---|")
meas = {}
for e in ETAS:
    key = f"{e:.6f}"; k79 = t79["etas"].index(e); a = t79["clt"][k79]["a"]; p = pre[f"{e:.2f}"]["pred"]
    KA, MA = station(TAB / "tables_A", e); KB, MB = station(TAB / "tables_B", e); i = C.idx(S0, e)
    def q(K, M):
        d = TB.decompose(K)
        return {"flap": K[4, 4], "edge": K[3, 3], "EA": K[2, 2], "mass": M[0, 0], "gj_sc": d["gj_sc"], "offset_c": K[3, 2] / K[2, 2], "offset_h": K[4, 2] / K[2, 2], "mass_c": -M[0, 5] / M[0, 0], "mass_h": -M[1, 5] / M[0, 0], "M44": M[4, 4], "M33": M[3, 3]}
    qa, qb, q0 = q(KA, MA), q(KB, MB), q(np.asarray(S0["K"][i]), np.asarray(S0["M"][i]))
    meas[e] = {"A": qa, "B": qb, "S0": q0}
    base = {"flap": a["flap"], "edge": a["edge"], "EA": a["EA"], "mass": a["mass"], "gj_sc": a["gj"]}
    predBa = {"flap": p["flap_over_integral_corrected"], "edge": p["edge_over_integral_corrected"], "EA": p["EA_over_integral_corrected"], "mass": p["mass_over_integral_corrected"], "gj_sc": q0["gj_sc"] / a["gj"] * p["GJ"]}
    predBA = {"flap": p["B_over_stored: flap"], "edge": p["edge"], "EA": p["EA"], "mass": p["mass"], "gj_sc": p["GJ"]}
    for name in ("flap", "edge", "EA", "mass", "gj_sc"):
        P(f"| {e:.2f} | {name} | {q0[name] / base[name]:.4f} | {qa[name] / base[name]:.4f} | {qb[name] / base[name]:.4f} | {predBa[name]:.4f} | {qb[name] / qa[name]:.4f} | {predBA[name]:.4f} | {qa[name] / q0[name] - 1:+.2e} |")
json.dump({str(e): v for e, v in meas.items()}, open(HERE / "post_b1.json", "w"), indent=1, default=float)
(HERE / "post_b1.md").write_text("\n".join(lines) + "\n")
