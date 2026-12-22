"""T90 step 3: share of EI_flap and EI_edge carried by each material of the T79 integral at the four stations (rows C, M of README 3: how much a material could move the result at all)."""
import dataclasses, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C
from t90_common import S, Y

blade = C.load_blade()
out = {}
for eta in C.ETAS4:
    st = Y.station(blade, eta, 4000)
    tot = S.integrate(st.outline, st.stacks, st.webs)
    row = {"total_flap": tot.I_hh, "total_edge": tot.I_cc, "EA": tot.EA}
    for name in sorted({m.name for m in blade.mats.values()}):
        mats = {k: S.Mat(m.E1 if m.name == name else 1e-6, m.E2 if m.name == name else 1e-6, m.nu12, m.G12, m.rho, m.name) for k, m in blade.mats.items()}
        b2 = dataclasses.replace(blade, mats=mats)
        st2 = Y.station(b2, eta, 4000)
        s2 = S.integrate(st2.outline, st2.stacks, st2.webs)
        row[name] = {"flap_share": s2.I_hh / tot.I_hh, "edge_share": s2.I_cc / tot.I_cc, "EA_share": s2.EA / tot.EA}
    out[f"{eta:.2f}"] = row
    print(eta, {k: (round(v["flap_share"], 4), round(v["edge_share"], 4)) for k, v in row.items() if isinstance(v, dict)}, flush=True)
Path(__file__).with_name("step3_shares.json").write_text(json.dumps(out, indent=1))
