#!/usr/bin/env python3
"""L5 two-way T4 / S4: how much of the rated flexible-minus-rigid thrust / torque / power is the deformed out-of-plane shape.

    scripts/aeroenv.sh python tools/l5tw_t4_run.py shape      # deformed profiles -> logs/l5_twoway/t4/shape.json
    scripts/aeroenv.sh python tools/l5tw_t4_run.py bem        # our BEM on undeformed vs deformed prebend -> bem.json
    scripts/aeroenv.sh python tools/l5tw_t4_run.py decks      # AeroDyn/BeamDyn rigid-twin decks with the shape -> openfast/<case>
    scripts/aeroenv.sh python tools/l5tw_t4_run.py means      # means of the OpenFAST runs -> openfast.json

Frames, signs and units: ``tools/l5tw_t4_shape.py`` docstring.  Configuration read, not assumed: the BEM settings are
``cases/l5_oneway_rated/fluid/fluid.yaml`` (the L5 production block: 10.59 m/s uniform, 7.56 rpm, pitch 0, tilt -6, precone -4,
polars windIO + NeuralFoil), the BEM is built by the production ``load_blade_aero`` and ``BEMFSIParticipant._rebuild_bem_solver``
(a stub carrying the three attributes it reads), 36-azimuth means (``l5_oneway_bd_parity.N_AZ``).  No structure, no mesh: the
displacement fields come from files (OpenFAST flex run, l3-v2 N20 shell one-way static solve).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t4_shape as S  # noqa: E402

OUT = REPO / "logs/l5_twoway/t4"
OF = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/openfast")
QP_CSV = Path("/scratch/leahk/eduardo.donestevez/bfs16/openfast-flexible/blade1_torsion_profile.csv")
SHELL_JSON = REPO / "logs/l3v2/p7r74/N20/s50_N20_base.json"
FLUID_YAML = REPO / "cases/l5_oneway_rated/fluid/fluid.yaml"
OPENFAST = Path("/scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/openfast")
T_REV = 60.0 / 7.56  # s
TMAX = 60.0
N_AZ = 36


# ---------------------------------------------------------------------------------------------------------------
# shapes
# ---------------------------------------------------------------------------------------------------------------
def kp_rows(text):
    """``(rows, i0)``: the 50 key-point rows (xr, yr, zr, twist) of a BeamDyn main file and the index of the first row."""
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if "kp_xr" in ln) + 2
    n = int(next(ln for ln in lines if "kp_total" in ln).split()[0])
    rows = [[float(x) for x in lines[i + k].split()] for k in range(n)]
    return np.array(rows), i, lines


def qp_arcs():
    """Cumulative arc length [m] of the 51 BeamDyn output nodes (``B1N###_RDxr`` rows of the bfs16 reference CSV)."""
    rows = [ln.split(",") for ln in QP_CSV.read_text().splitlines() if ln and not ln.startswith("#")][1:]
    return np.array([float(r[0]) for r in rows if r[3].endswith("_RDxr")])


def cmd_shape():
    OUT.mkdir(parents=True, exist_ok=True)
    kp, _, _ = kp_rows((OF / "flex/BeamDyn.dat").read_text())
    s = qp_arcs()
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], s)
    names, d = S.read_fast_out(OF / "flex/run.out")
    ix = {k: i for i, k in enumerate(names)}
    t = d[:, 0]
    prof = {}
    for ch in ("TDxr", "TDyr", "RDzr"):
        cols = [ix[f"B1N{k:03d}_{ch}"] if f"B1N{k:03d}_{ch}" in ix else None for k in range(1, 52)]
        if cols[0] is None:
            continue
        last = np.array([S.window_mean(t, d[:, c], TMAX, T_REV)[0] for c in cols])
        prev = np.array([S.window_mean(t, d[:, c], TMAX - T_REV, T_REV)[0] for c in cols])
        prof[ch] = {"last_rev_mean": last.tolist(), "prev_rev_mean": prev.tolist()}
    tip = {ch: S.window_mean(t, d[:, ix[f"B1Tip{ch}"]], TMAX, T_REV) for ch in ("TDxr", "TDyr", "TDzr", "RDzr")}
    flap = np.array(prof["TDxr"]["last_rev_mean"])
    edge = np.array(prof["TDyr"]["last_rev_mean"])
    zg = np.linspace(0.0, 117.0, 4701)
    u_ax = S.inextensible_axial(zg, np.interp(zg, kp[:, 2], kp[:, 0]), S.shape_at(z_qp, flap, zg), S.shape_at(z_qp, edge, zg))
    kp_arc_total = float(np.hypot(np.diff(kp[:, 0]), np.diff(kp[:, 2])).sum())
    sh = json.load(open(SHELL_JSON))["realisations"]["min_norm"]
    out = {
        "units": "m, blade root frame (z along the coned span, x flap positive downwind, y edge positive toward the TE)",
        "window": f"OpenFAST flex run.out, last revolution t in ({TMAX - T_REV:.4f}, {TMAX}] s, T_rev = {T_REV:.4f} s",
        "openfast_flex": {
            "z_qp_m": z_qp.tolist(),
            "arc_qp_m": s.tolist(),
            "kp_polyline_total_arc_m": kp_arc_total,
            "TDxr_flap": prof["TDxr"],
            "TDyr_edge": prof["TDyr"],
            "RDzr": prof.get("RDzr"),
            "tip_channels_mean_std_n": {k: list(v) for k, v in tip.items()},
            "node51_minus_tip_flap_m": float(flap[-1] - tip["TDxr"][0]),
            "node51_minus_tip_edge_m": float(edge[-1] - tip["TDyr"][0]),
            "axial_inextensible_tip_m": float(u_ax[-1]),
            "axial_tip_channel_TDzr_m": tip["TDzr"][0],
        },
        "shell_n20_min_norm": {
            "source": str(SHELL_JSON.relative_to(REPO)) + " realisations.min_norm.beamdyn_compare (8 stations) + strips",
            "z_m": sh["beamdyn_compare"]["z"],
            "flap_m": sh["beamdyn_compare"]["shell_flap"],
            "edge_m": sh["beamdyn_compare"]["shell_edge"],
            "tip_flap_m": sh["tip_flap_y_m"],
            "tip_edge_m": sh["tip_edge_x_m"],
        },
    }
    (OUT / "shape.json").write_text(json.dumps(out, indent=1))
    print(f"shape.json: flex tip flap {tip['TDxr'][0]:.3f} m (node 51 {flap[-1]:.3f}), edge {tip['TDyr'][0]:.3f}, "
          f"TDzr {tip['TDzr'][0]:.3f} vs inextensible {u_ax[-1]:.3f}; kp arc {kp_arc_total:.4f}")


# ---------------------------------------------------------------------------------------------------------------
# our BEM
# ---------------------------------------------------------------------------------------------------------------
def production_bem():
    """``(blade_aero, solver_kwargs, v_inf, rpm)`` exactly as ``build_from_config`` / the participant build them."""
    import yaml

    from aeroelast.models.blade.aerodynamics import load_blade_aero

    cfg = yaml.safe_load(FLUID_YAML.read_text())
    b = cfg["bem"]
    ba = load_blade_aero(
        str((FLUID_YAML.parent / cfg["blade_file"]).resolve()),
        default_re=float(b.get("default_re", 1e7)),
        neuralfoil_model=b.get("neuralfoil_model", "large"),
        hub_radius=float(b.get("hub_radius", 0.0)),
        n_blades=int(b.get("n_blades", 3)),
        viterna_ar=float(b.get("viterna_ar", 17.0)),
        viterna_confidence_threshold=float(b.get("viterna_confidence_threshold", 0.5)),
    )
    kw = {
        "rho": b.get("air_density", 1.225),
        "mu": b.get("dynamic_viscosity", 1.81206e-5),
        "precone": b.get("precone", 0.0),
        "tilt": b.get("tilt", 0.0),
        "yaw": b.get("yaw", 0.0),
        "hub_height": b.get("hub_height", 150.0),
        "shear_exp": b.get("shear_exp", 0.2),
    }
    rpm = float(b["omega"]["initial"]) * 60.0 / (2.0 * np.pi)
    return ba, kw, float(b["wind_speed"]), rpm, float(b.get("pitch", 0.0))


def evaluate(ba_case, ba_ref, kw, v, rpm, pitch, r_def=None, twist_def=None, presweep=None, n_az=N_AZ):
    """Azimuth-mean ``{thrust, torque, power}`` [N, N m, W] of the production rebuild on ``ba_case`` (prebend/sweep inside)."""
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    p = object.__new__(BEMFSIParticipant)
    p._blade_aero = ba_case
    p._bem_solver_kwargs = kw
    p._ref_r = ba_ref.r.copy()
    r = ba_ref.r.copy() if r_def is None else np.asarray(r_def, float)
    tw = np.array([st.twist for st in ba_ref.stations]) if twist_def is None else np.asarray(twist_def, float)
    solver, _ = p._rebuild_bem_solver(r, tw)
    if presweep is not None:
        solver.rotor.presweep = np.asarray(presweep, float).copy()
        solver.rotor.presweepTip = float(presweep[-1])
    acc = np.zeros(3)
    for a in np.arange(n_az) * 360.0 / n_az:
        res = solver.compute(v, rpm, pitch, azimuth=float(a))
        acc += np.array([res.thrust, res.torque, res.power]) / n_az
    return {"thrust": float(acc[0]), "torque": float(acc[1]), "power": float(acc[2])}


def with_prebend(ba, prebend):
    st = [dataclasses.replace(s, prebend=float(pb)) for s, pb in zip(ba.stations, prebend, strict=True)]
    return dataclasses.replace(ba, stations=st) if dataclasses.is_dataclass(ba) else _rebuild_aero(ba, st)


def _rebuild_aero(ba, stations):
    from aeroelast.models.blade.aerodynamics import BladeAero

    return BladeAero(airfoils=ba.airfoils, stations=stations, blade_length=ba.blade_length, hub_radius=ba.hub_radius,
                     rotor_radius=ba.rotor_radius, n_blades=ba.n_blades)


def rel(x, ref):
    return {k: x[k] / ref[k] - 1.0 for k in ref}


def cmd_bem():
    sh = json.load(open(OUT / "shape.json"))
    ba, kw, v, rpm, pitch = production_bem()
    z = ba.r - ba.hub_radius
    pre = np.array([s.prebend for s in ba.stations])
    twist_ref = np.array([s.twist for s in ba.stations])
    of = sh["openfast_flex"]
    zq = np.array(of["z_qp_m"])
    flap_of = S.shape_at(zq, of["TDxr_flap"]["last_rev_mean"], z)
    edge_of = S.shape_at(zq, of["TDyr_edge"]["last_rev_mean"], z)
    sl = sh["shell_n20_min_norm"]
    flap_sh = S.shell_profile(sl["z_m"], sl["flap_m"], z)
    edge_sh = S.shell_profile(sl["z_m"], sl["edge_m"], z)
    ax_of = S.inextensible_axial(z, pre, flap_of, edge_of)
    st = json.load(open(SHELL_JSON))["realisations"]["min_norm"]["strips"]
    tw_sh_deg = np.interp(z, st["z"], st["twist_mesh_deg"])
    twist_sh = twist_ref + np.radians(-1.0 * tw_sh_deg)  # twist_sense_mesh_to_bem = -1 (json), production sign

    def run(name, prebend=None, r_def=None, twist_def=None, presweep=None):
        ba_c = ba if prebend is None else with_prebend(ba, prebend)
        out = evaluate(ba_c, ba, kw, v, rpm, pitch, r_def=r_def, twist_def=twist_def, presweep=presweep)
        print(f"{name:34s} T {out['thrust']/1e3:9.2f} kN  Q {out['torque']/1e3:9.2f} kNm  P {out['power']/1e6:8.4f} MW")
        return out

    c = {}
    c["a_undeformed"] = run("a undeformed")
    # azimuth-0 reproduction of the l3-v2 'rigid' case (same recipe: bem_eval at azimuth 0)
    c["a_az0_check"] = evaluate(ba, ba, kw, v, rpm, pitch, n_az=1)
    c["b_flap_openfast"] = run("b prebend+flap OpenFAST", prebend=S.compose_shape(pre, flap_of))
    c["b_flap_openfast_x0p5"] = run("b prebend+0.5 flap OpenFAST", prebend=S.compose_shape(pre, 0.5 * flap_of))
    c["b_flap_shell"] = run("b prebend+flap shell N20", prebend=S.compose_shape(pre, flap_sh))
    c["c_radius_openfast"] = run("c radius only (inextensible, OF)", r_def=ba.r + ax_of)
    c["d_flap_radius_openfast"] = run("d b+c", prebend=S.compose_shape(pre, flap_of), r_def=ba.r + ax_of)
    c["e_twist_shell"] = run("e twist only (shell N20)", twist_def=twist_sh)
    c["f_twist_shell_flap_shell"] = run("f e + shell flap", prebend=S.compose_shape(pre, flap_sh), twist_def=twist_sh)
    # OpenFAST-field two-way feedback (production channels from the same field): twist from BeamDyn RDzr (WM -> angle),
    # sign as the shell mesh twist (shell vs BeamDyn one-way twist agree in sign, l3-v2 beamdyn_compare), bem = -mesh.
    rz = np.array(of["RDzr"]["last_rev_mean"])
    tw_of_deg = np.degrees(4.0 * np.arctan(rz / 4.0))
    twist_of = twist_ref + np.radians(-1.0 * S.shape_at(zq, tw_of_deg, z))
    c["h_twist_openfast"] = run("h twist only (OF RDzr)", twist_def=twist_of)
    c["i_twist_radius_openfast"] = run("i twist+radius (OF field)", r_def=ba.r + ax_of, twist_def=twist_of)
    c["j_twist_radius_flap_openfast"] = run("j i + flap channel", prebend=S.compose_shape(pre, flap_of), r_def=ba.r + ax_of, twist_def=twist_of)
    c["k_twist_flap_openfast"] = run("k twist + flap", prebend=S.compose_shape(pre, flap_of), twist_def=twist_of)
    # edge: CCBlade presweep positive = toward the trailing edge (Vrot = -Omega x p, blade moves toward -y_az), the same
    # sense as BeamDyn TDyr / AeroDyn BlSwpAC (verified on the AeroDyn VTK node positions, summary.md).  Physical deflection:
    # OpenFAST TDyr (negative = toward the LE); shell edge is reported positive toward the LE, so physical = -edge_shell.
    c["g_edge_openfast"] = run("g presweep = TDyr (physical)", presweep=edge_of)
    c["g_edge_openfast_flipped"] = run("g presweep = -TDyr (flipped)", presweep=-edge_of)
    c["g_edge_shell"] = run("g presweep = -shell edge (physical)", presweep=-edge_sh)
    c["g_edge_shell_flipped"] = run("g presweep = +shell edge (flipped)", presweep=edge_sh)
    res = {
        "config": {"fluid_yaml": str(FLUID_YAML.relative_to(REPO)), "wind_m_s": v, "rpm": rpm, "pitch_deg": pitch, **kw,
                   "n_azimuth": N_AZ, "stations": len(z), "tip_prebend_m": float(pre[-1])},
        "tips_m": {"flap_openfast": float(flap_of[-1]), "flap_shell": float(flap_sh[-1]), "edge_openfast": float(edge_of[-1]),
                   "edge_shell": float(edge_sh[-1]), "axial_openfast_inextensible": float(ax_of[-1])},
        "cases": c,
        "rel_to_a": {k: rel(v_, c["a_undeformed"]) for k, v_ in c.items()},
        "channel_effect": {
            "b_openfast_vs_a": rel(c["b_flap_openfast"], c["a_undeformed"]),
            "b_shell_vs_a": rel(c["b_flap_shell"], c["a_undeformed"]),
            "f_vs_e_shell_on_twist": rel(c["f_twist_shell_flap_shell"], c["e_twist_shell"]),
            "d_vs_c_openfast_on_radius": rel(c["d_flap_radius_openfast"], c["c_radius_openfast"]),
            "j_vs_i_openfast_on_twist_radius": rel(c["j_twist_radius_flap_openfast"], c["i_twist_radius_openfast"]),
            "k_vs_h_openfast_on_twist": rel(c["k_twist_flap_openfast"], c["h_twist_openfast"]),
            "edge_openfast_vs_a": rel(c["g_edge_openfast"], c["a_undeformed"]),
            "edge_shell_vs_a": rel(c["g_edge_shell"], c["a_undeformed"]),
        },
    }
    (OUT / "bem.json").write_text(json.dumps(res, indent=1))


# ---------------------------------------------------------------------------------------------------------------
# OpenFAST rigid-twin decks carrying the shape
# ---------------------------------------------------------------------------------------------------------------
def write_ad_blade(src_text, flap, edge, z_fn):
    """AeroDyn blade file with ``BlCrvAC += flap(z)``, ``BlSwpAC += edge(z)`` and ``BlCrvAng`` following the new slope."""
    lines = src_text.splitlines()
    i0 = next(k for k, ln in enumerate(lines) if ln.strip().startswith("BlSpn")) + 2
    n = int(next(ln for ln in lines if "NumBlNds" in ln).split()[0])
    rows = [lines[i0 + k].split() for k in range(n)]
    z = np.array([float(r[0]) for r in rows])
    crv = np.array([float(r[1]) for r in rows])
    swp = np.array([float(r[2]) for r in rows])
    ang = np.array([float(r[3]) for r in rows])
    f = z_fn(z, flap)
    e = z_fn(z, edge)
    crv_n = S.compose_shape(crv, f)
    swp_n = S.compose_shape(swp, e)
    ang_n = S.crv_ang_deg_after(ang, z, f)
    for k in range(n):
        r = rows[k]
        r[1], r[2], r[3] = f"{crv_n[k]:.15e}", f"{swp_n[k]:.15e}", f"{ang_n[k]:.15e}"
        lines[i0 + k] = " " + "  ".join(r)
    return "\n".join(lines) + "\n", {"z": z, "crv": crv, "crv_new": crv_n, "ang": ang, "ang_new": ang_n}


def write_bd_main(src_text, flap, edge, z_fn):
    """BeamDyn main file with ``kp_xr += flap(kp_z)``, ``kp_yr += edge(kp_z)``."""
    kp, i0, lines = kp_rows(src_text)
    xr = S.compose_shape(kp[:, 0], z_fn(kp[:, 2], flap))
    yr = S.compose_shape(kp[:, 1], z_fn(kp[:, 2], edge))
    for k in range(len(kp)):
        lines[i0 + k] = f"\t {xr[k]:.9e} \t {yr[k]:.9e} \t {kp[k, 2]:.9e} \t {kp[k, 3]:.9e} "
    return "\n".join(lines) + "\n"


def cmd_decks():
    sh = json.load(open(OUT / "shape.json"))["openfast_flex"]
    zq = np.array(sh["z_qp_m"])
    flap = np.array(sh["TDxr_flap"]["last_rev_mean"])
    edge = np.array(sh["TDyr_edge"]["last_rev_mean"])
    zero = np.zeros_like(flap)
    cases = {"null": (zero, zero), "flap": (flap, zero), "edge": (zero, edge), "edge_flip": (zero, -edge)}
    common = OF / "common"

    def z_fn(zz, prof):
        return S.shape_at(zq, prof, zz)

    for name, (f, e) in cases.items():
        d = OUT / "openfast" / name
        d.mkdir(parents=True, exist_ok=True)
        ad_blade, info = write_ad_blade((common / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text(), f, e, z_fn)
        (d / "IEA-15-240-RWT_AeroDyn15_blade.dat").write_text(ad_blade)
        (d / "BeamDyn.dat").write_text(write_bd_main((OF / "rigid/BeamDyn.dat").read_text(), f, e, z_fn))
        for fn in ("IEA-15-240-RWT_BeamDyn_blade.dat", "ElastoDyn.dat", "AeroDyn15.dat", "run.fst"):
            t = (OF / "rigid" / fn).read_text().replace("../common/", f"{common}/")
            if fn == "AeroDyn15.dat":
                t = t.replace(f"{common}/IEA-15-240-RWT_AeroDyn15_blade.dat", "IEA-15-240-RWT_AeroDyn15_blade.dat")
            if fn == "run.fst":
                t = re.sub(r'"ES10\.3E2"(\s+OutFmt)', r'"ES14.6E3"\1', t)  # six digits: thrust/torque shifts of 0.1 % resolved
            (d / fn).write_text(t)
        print(f"{name}: AD tip BlCrvAC {info['crv'][-1]:.4f} -> {info['crv_new'][-1]:.4f}, BlCrvAng {info['ang'][-1]:.3f} -> "
              f"{info['ang_new'][-1]:.3f} deg")


def cmd_means():
    out = {}
    for name in ("null", "flap", "edge", "edge_flip"):
        p = OUT / "openfast" / name / "run.out"
        if not p.exists():
            continue
        names, d = S.read_fast_out(p)
        ix = {k: i for i, k in enumerate(names)}
        t = d[:, 0]
        out[name] = {ch: S.window_mean(t, d[:, ix[ch]], TMAX, T_REV) for ch in ("RotThrust", "RotTorq", "RotPwr", "RtAeroFxh", "RtAeroPwr")}
        out[name] = {k: {"mean": v[0], "std": v[1], "n": v[2]} for k, v in out[name].items()}
    for flavour in ("flex", "rigid"):
        names, d = S.read_fast_out(OF / flavour / "run.out")
        ix = {k: i for i, k in enumerate(names)}
        out[f"stock_{flavour}"] = {ch: {"mean": S.window_mean(d[:, 0], d[:, ix[ch]], TMAX, T_REV)[0]}
                                   for ch in ("RotThrust", "RotTorq", "RotPwr", "RtAeroFxh", "RtAeroPwr")}
    (OUT / "openfast.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: {c: v["mean"] for c, v in d.items()} for k, d in out.items()}, indent=1))


def cmd_summary():
    """Join ``bem.json`` and ``openfast.json`` into ``summary.json`` (percent of rigid; thrust, torque, power)."""
    b = json.load(open(OUT / "bem.json"))
    o = json.load(open(OUT / "openfast.json"))
    pct = lambda x, ref: {k: 100.0 * (x[k] / ref[k] - 1.0) for k in ("thrust", "torque", "power")}  # noqa: E731
    key = {"thrust": "RotThrust", "torque": "RotTorq", "power": "RotPwr"}
    of = lambda n: {k: o[n][key[k]]["mean"] for k in key}  # noqa: E731
    bc = b["cases"]
    a = bc["a_undeformed"]
    summary = {
        "units": "percent of the respective rigid/undeformed case; thrust, torque, power",
        "openfast_flex_minus_rigid_pct": pct(of("stock_flex"), of("stock_rigid")),
        "openfast_rigid_twin_null_vs_stock_rigid_pct": pct(of("null"), of("stock_rigid")),
        "openfast_channel_flap_pct": pct(of("flap"), of("null")),
        "openfast_channel_edge_LE_pct": pct(of("edge"), of("null")),
        "openfast_channel_edge_flipped_pct": pct(of("edge_flip"), of("null")),
        "our_channel_flap_openfast_field_pct": pct(bc["b_flap_openfast"], a),
        "our_channel_flap_shell_field_pct": pct(bc["b_flap_shell"], a),
        "our_channel_flap_half_openfast_pct": pct(bc["b_flap_openfast_x0p5"], a),
        "our_channel_edge_physical_openfast_pct": pct(bc["g_edge_openfast"], a),
        "our_channel_edge_physical_shell_pct": pct(bc["g_edge_shell"], a),
        "our_radius_only_openfast_pct": pct(bc["c_radius_openfast"], a),
        "our_twist_only_openfast_pct": pct(bc["h_twist_openfast"], a),
        "our_twist_radius_openfast_pct": pct(bc["i_twist_radius_openfast"], a),
        "our_twist_radius_flap_openfast_pct": pct(bc["j_twist_radius_flap_openfast"], a),
        "our_twist_only_shell_pct": pct(bc["e_twist_shell"], a),
        "our_twist_shell_flap_shell_pct": pct(bc["f_twist_shell_flap_shell"], a),
        "our_rigid_vs_openfast_rigid_pct": pct(a, {k: 1e3 * v for k, v in of("stock_rigid").items()})  # OpenFAST kN, kN m, kW,
    }
    summary["channel_as_fraction_of_openfast_flex_minus_rigid"] = {
        k: summary["openfast_channel_flap_pct"][k] / summary["openfast_flex_minus_rigid_pct"][k] for k in key
    }
    summary["our_channel_over_openfast_channel"] = {
        k: summary["our_channel_flap_openfast_field_pct"][k] / summary["openfast_channel_flap_pct"][k] for k in key
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    for k, v in summary.items():
        print(k, {c: round(x, 3) for c, x in v.items()} if isinstance(v, dict) else v)


def cmd_run(case):
    d = OUT / "openfast" / case
    cmd = f"ulimit -t 1800; nice {OPENFAST} run.fst > run.log 2>&1"
    subprocess.run(["bash", "-c", cmd], cwd=d, check=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["shape", "bem", "decks", "means", "run", "summary"])
    ap.add_argument("case", nargs="?")
    a = ap.parse_args()
    {"shape": cmd_shape, "bem": cmd_bem, "decks": cmd_decks, "means": cmd_means, "summary": cmd_summary}.get(a.cmd, lambda: cmd_run(a.case))()
