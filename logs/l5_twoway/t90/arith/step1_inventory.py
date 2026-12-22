"""T90 step 1: one station of the inventory of README section 3.  `step1_inventory.py <eta> [--full]` writes step1_<eta>.json and prints a line per variant.

Variants (all with the T79 conventions; every one also in the density-weighted form of README 3.1):
  a      T79 variant a (stored; G-0)
  B      a with the converter_WT trailing-edge trim of the TE reinforcement layers (no adhesive)       -> G-1 areas against SONATA's stored cell areas
  Bw     B + the adhesive wedge aft of the closing web, lumped (E_adh, the stored SONATA adhesive area, centroid at 0.4 of the chordwise extent from the TE)
  D      the SONATA blend of the two neighbouring master airfoils (list order, index pairing, linear in span), arcs as T79 (from the list end)
  E      T79 geometry, arcs from the list START (the layers of the two sides swapped)
  DE     blend + list-start arcs (what SONATA's code does if the list is not flipped)
  DEBw   DE + B + wedge
  DB, DBw  the blend with T79's arc orientation (the one G-2 supports) + B (+ wedge): the replica of the inventory
  cap2   a with the cap width reduced symmetrically so that the CarbonUD area falls by the stored style-2 loss (row F, deck)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C  # noqa: E402
from t90_common import S, Y  # noqa: E402

eta = float(sys.argv[1])
FULL = "--full" in sys.argv
blade = C.load_blade()
rb = C.rho_blade(blade)
areas0 = C.load_json(C.AREAS0)["stations"].get(f"{eta:.6f}")
style2_loss = {0.25: 0.0822, 0.40: 0.0938, 0.50: 0.0901, 0.60: 0.0826}.get(eta)  # stored, T84 RESULT section 1 (CarbonUD area vs the yaml)
mat_adh = blade.mats["adhesive"] if "adhesive" in blade.mats else next(m for m in blade.mats.values() if m.name.lower() == "adhesive")


def run(label, unit=None, trim=False, wedge=False, cap_loss=0.0):
    """(stiffness integral, density integral) of one variant."""
    res = {}
    for kind, bl in (("K", blade), ("M", rb)):
        st = C.station_with(bl, eta, unit)
        stacks, webs = st.stacks, st.webs
        if trim:
            stacks, ext, _ = C.trimmed_stacks(bl, st, eta)
        if cap_loss:
            stacks = capped(bl, st, cap_loss)
        sec = C.integrate(st, stacks, webs)
        if wedge:
            first, last = st.outline.point_at_s(0.0), st.outline.point_at_s(st.outline.perimeter)
            c_te = 0.5 * (first[0] + last[0])
            s_ext = ext * (st.outline.perimeter + (st.outline.nd_gap or 0.0))
            c_ext = 0.5 * (st.outline.point_at_s(s_ext)[0] + st.outline.point_at_s(st.outline.perimeter - s_ext)[0])
            c_w = c_te - 0.4 * (c_te - c_ext)
            h_w = 0.5 * (st.outline.point_at_s(s_ext)[1] + st.outline.point_at_s(st.outline.perimeter - s_ext)[1])
            A_w = areas0["areas"]["adhesive"] if areas0 else 0.0
            e = mat_adh.E1 if kind == "K" else mat_adh.rho
            rho = mat_adh.rho
            sec.EA += e * A_w
            sec.S_c += e * A_w * c_w
            sec.S_h += e * A_w * h_w
            sec.I_cc += e * A_w * c_w**2
            sec.I_hh += e * A_w * h_w**2
            sec.I_ch += e * A_w * c_w * h_w
            sec.mass += rho * A_w
            sec.M_c += rho * A_w * c_w
            sec.M_h += rho * A_w * h_w
            sec.area_by_name["adhesive_wedge(stored_area)"] = A_w
        res[kind] = sec
    k, m = C.values(res["K"]), C.values(res["M"])
    return {"K": k, "M_I_cc": res["M"].I_cc, "M_I_hh": res["M"].I_hh, "M_mass": res["M"].mass, "mass": k["mass"], "areas": k["area_by_name"], "mass_c": k["mass_c"], "mass_h": k["mass_h"]}


def capped(bl, st, loss):
    """Stacks with both caps narrowed symmetrically by `loss` of their width (area loss at constant thickness)."""
    M = st.outline.M
    stacks = [[] for _ in range(M)]
    for layer in bl.layers:
        if layer.get("web"):
            continue
        a, b = Y.resolve(bl, layer["start_nd_arc"], eta), Y.resolve(bl, layer["end_nd_arc"], eta)
        t = Y._at(layer["thickness"], eta)
        if layer["name"].startswith("Spar_Cap"):
            d = loss * (b - a) / 2.0
            a, b = a + d, b - d
        if t <= 1e-9 or b <= a:
            continue
        mat = bl.mats[layer["material"]]
        for i in np.nonzero((st.nd >= a) & (st.nd <= b))[0]:
            stacks[i].append((mat, t))
    return stacks


# the blend and the T79 geometry
xy_t79 = Y.unit_airfoil(blade, eta)
unit_D = C.to_unit_grid(C.sonata_airfoil(blade, eta), True)
unit_DE = C.to_unit_grid(C.sonata_airfoil(blade, eta), False)
unit_E = xy_t79[::-1] * np.array([1.0, -1.0])
out = {"eta": eta, "thickness_over_chord": {"T79_outline": C.thickness(xy_t79), "SONATA_blend": C.thickness(C.sonata_airfoil(blade, eta)),
                                              "rthick_yaml": Y._at(blade.raw["components"]["blade"]["outer_shape"]["rthick"], eta)}}
variants = {"a": {}, "B": {"trim": True}, "Bw": {"trim": True, "wedge": True}, "D": {"unit": unit_D}, "E": {"unit": unit_E}, "DE": {"unit": unit_DE},
            "DEBw": {"unit": unit_DE, "trim": True, "wedge": True}, "DB": {"unit": unit_D, "trim": True}, "DBw": {"unit": unit_D, "trim": True, "wedge": True}}
if style2_loss:
    variants["cap2"] = {"cap_loss": style2_loss}
for name, kw in variants.items():
    out[name] = run(name, **kw)
    v = out[name]
    print(f"eta {eta} {name:5s} flap {v['K']['flap']:.5e} edge {v['K']['edge']:.5e} EA {v['K']['EA']:.5e} mass {v['mass']:.3f}  M44 {v['M_I_hh']:.4f} M33 {v['M_I_cc']:.3f}  offc {v['K']['offset_c']:.4f} mass_c {v['mass_c']:.4f} mass_h {v['mass_h']:.4f}", flush=True)
Path(__file__).with_name(f"step1_{eta:.2f}.json").write_text(json.dumps(out, indent=1, default=float))
