"""Twist gap of the Task 47 runs split in three: read, linear section difference, missing nonlinearity.   python tools/task47_gap.py"""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "logs/task47"
gate = {q[0]: q[1] for q in json.load(open(OUT / "gate.json"))["deg"]}
of = json.load(open(OUT / "openfast.json"))["cases"]["flex"]
for n in ("n20", "n30"):
    res, beam = json.load(open(OUT / "result.json"))[n], json.load(open(OUT / f"beam_{n}.json"))
    r = np.array(res["r_m"])
    box = None
    if (OUT / f"box_{n}.json").exists():
        b = json.load(open(OUT / f"box_{n}.json"))
        cut = -b["sense"] * np.array(b["flat_cut"])
        print(n, "check: this reader against the stored production read, largest difference %.4f deg" % np.abs(cut + 0 - (np.array(json.load(open(OUT / f'rigid_{n}.json'))['twist_ref_deg']) - np.array(b['stored_twist_deg']))).max(), "| box strips that read the ring:", b["box_skin_strips_on_ring"])
        box = -b["sense"] * np.array(b["box_skin"])
    zb = np.array(beam["z_m"]) + 3.97
    lin, nl, chk = (np.array(beam[k]["twist_deg"]) for k in ("linear", "nonlinear", "linear_check"))
    sign = np.sign(np.interp(110, zb, nl)) * np.sign(gate[110])
    print(n, "tip flap: shell %.3f, beam linear %.3f, beam nonlinear %.3f, OpenFAST %.3f m; largest linear scatter %.4f deg; sign factor of the beam angle %+d" % (res["flap_m"], beam["linear"]["flap_m"][-1], beam["nonlinear"]["flap_m"][-1], of["flap"], np.abs(lin - chk).max(), sign))
    print("  r    shell(prod)  shell(box)  beam lin  beam nonlin  OpenFAST | nonlinearity  loads")
    for s in (60, 70, 80, 90, 100, 110):
        a, l, q = np.interp(s, r, res["twist_deg"]), sign * np.interp(s, zb, lin), sign * np.interp(s, zb, nl)
        print(f"{s:4d}  {a:+9.3f}   {np.interp(s, r, box) if box is not None else np.nan:+9.3f}  {l:+8.3f}   {q:+8.3f}   {gate[s]:+8.3f}  |  {q - l:+8.3f}   {gate[s] - q:+8.3f}")
