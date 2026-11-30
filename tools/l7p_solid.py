"""T72 / S48: CalculiX 3D SOLID arbiter of the blade shear centre (D_F, D_E) of the yaml layup.

Reuses the T4/T9d solid workflow (``tools/l3_solid_section_ccx.py``: ply thicknesses as solid layers grown inward from the OML, webs as solid walls, C3D20R, prismatic segment of
length L = n_chord * chord, end A clamped, end B a rigid body whose reference node sits at the section area centroid) and adds what the shear centre needs: the two SHEAR load cases
(edge force Fx, flap force Fy at the centroid) next to the torque and the two bending moments, all five in ONE ccx input (five *STEPs, one process, PARDISO).

Per run it extracts, for the mid windows (1/3..2/3 and 0.4..0.6 of L, both centred on L/2), the TWIST-RATE row of the section compliance about the centroid:
    S_TT   twist rate per unit torque (shear-free, warping restrained at both ends: the length-dependent entry, T9d),
    S_TMx, S_TMy   per unit bending moment about x / y (bend-twist coupling),
    S_TFy, S_TFx   per unit flap / edge shear force: kappa_z(Fy) = S_TFy + S_TMx * (-(L - z))  -> S_TFy = kappa_z(Fy)/Fy + S_TMx (L - z)   (moment of a tip force at the centroid).
Two twist reads: ``area`` (affine fit of ALL section corner nodes, area weights: the T9d/L3 read) and ``oml`` (OML nodes, arc-length weights: the analogue of the shell skin-wall read).

The unit tip loads of the shell / BeamDyn runs (T71 ``l7n_report.py``) are force at r0t = (0, -4) at z_tip; transport to the section reference point C=(cx, cy, z) gives
    flap force Fy=1 :  Mx = -(z_tip - z), Mz = (0 - cx)            edge force Fx=1 :  My = +(z_tip - z), Mz = -(r0t_y - cy)      torque Mz = 1
and with the twist-rate row S_T.  D_F = -kappa'_F/kappa'_M, D_E = kappa'_E/kappa'_M (the L117 definitions) follow; ``x_sc`` / ``y_sc`` are the pure shear-centre coordinates (bend-twist term removed).
``tools/l7p_recon.py`` applies the same recon to the deck / SONATA 6x6 and checks it against the BeamDyn responses of L117.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7p_solid.py build  --z 70 --nchord 8 --out DIR [--h 0.1 --tmax 0.03 --hz 0.3 --nmid 5 --te-filler 0.08 --web-mode bonded]
    ... run DIR   (CCX_BIN=ccx_i8_pardiso OMP_NUM_THREADS=n; one process, six steps)    ... analyze DIR  [--json out.json]
Tapered loft (non-prismatic test): build ... --taper auto --tipload [--lever m]  (affine loft with the yaml chord / height taper, steps T and FY only, D_F straight from the response).
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l3_solid_section_ccx as L  # noqa: E402

R_BLADE = 117.0
Z_TIP = 117.0  # tip of the unit tip loads (T71: TipNodes mean z of the shell mesh ~ 117, BeamDyn tip 117)
R0T = (0.0, -4.0)  # BeamDyn reference-axis point at the tip, mesh frame (x edge, y flap): tools/l7n_geom.py
CASES = ("T", "MX", "MY", "FX", "FY", "F")  # step order of all.inp (F: axial force at the centroid)
PLANES = [0.25, 1 / 3, 0.4, 0.5, 0.6, 2 / 3, 0.75]


def fix_tip_cells(sec, h):
    """``l3_solid_section_ccx.build_2d`` asserts that the TE tip stations sit inside ONE layer stack ("tip spans two stacks"); at z 55 the pressure-side stack boundary (s = 0.99,
    0.033 -> 0.031 m) falls 0.0015 of the arc inside the tip range.  Move that cell boundary just past the last tip station (the stack of the first station then covers the whole tip
    range) and ONLY when the two stacks differ in total depth (the case build_2d rejects).  Returns the arc length (m) of laminate whose stack is changed (0 when no boundary lies in a tip range)."""
    tip = L.tip_setup(sec, h)
    if not tip or len(tip["stations"]) < 2:
        return 0.0
    st = tip["stations"]
    moved = 0.0
    for key in ("s", "sp"):
        v = [x[key] for x in st]
        lo, hi = min(v), max(v)
        for i in range(len(sec.cells) - 1):
            c0, c1, lay0 = sec.cells[i]
            d0, d1, lay1 = sec.cells[i + 1]
            if abs(sum(t for _, t in lay0) - sum(t for _, t in lay1)) < 1e-9:
                continue  # equal total depth: build_2d's check passes, the stack is left as the yaml has it
            if lo + 1e-9 < c1 < hi - 1e-9:
                first = st[0][key]
                if c0 - 1e-12 <= first <= c1 + 1e-12:  # first station in the lower cell: extend it up to hi
                    nb = hi + 1e-6
                else:  # first station in the upper cell: extend it down to lo
                    nb = lo - 1e-6
                sec.cells[i] = (c0, nb, lay0)
                sec.cells[i + 1] = (nb, d1, lay1)
                moved += abs(sec.arc_at(nb) - sec.arc_at(c1))
    return moved


TAPER_CASES = ("T", "FY")


def taper_rate(z, dz=3.0):
    """(d ln chord / dz, d ln H / dz) of the yaml at the station, central difference over +-dz m; H = thickness of the OML normal to the chord line (the flap-wise height whose
    taper tilts the spar caps).  The section frame is the mesh frame (chord angle <= 2.2 deg at z 55-100), so the rates are applied to x (edge) and y (flap)."""
    def geo(zz):
        sec = L.blade_section(zz / R_BLADE)
        xy = sec.P(np.linspace(0, 1, 4001))
        u = sec.le_point - sec.te_point
        c = float(np.linalg.norm(u))
        v = np.array([-u[1], u[0]]) / c
        t = (xy - sec.te_point) @ v
        return c, float(t.max() - t.min())

    a, b, d = geo(z - dz), geo(z), geo(z + dz)
    return (d[0] - a[0]) / (2 * dz * b[0]), (d[1] - a[1]) / (2 * dz * b[1])


def apply_taper(mesh_inp, cx, cy, zc, ax, ay):
    """Affine loft of the prismatic solid: every node (x, y) -> (cx + Sx (x - cx), cy + Sy (y - cy)), Sx = 1 + ax (z - zc), Sy = 1 + ay (z - zc) (edge: chord taper, flap: height taper of the yaml).
    Ply thicknesses and wall tangents follow the affine map (a few degrees of tangent rotation at most, the ply axis 2 is the soft one); the reference / rotation nodes sit on the centroid and do not move."""
    lines = Path(mesh_inp).read_text().split("\n")
    out, innode = [], False
    for ln in lines:
        if ln.startswith("*"):
            innode = ln.upper().startswith("*NODE") and "PRINT" not in ln.upper() and "FILE" not in ln.upper()
            out.append(ln)
            continue
        if innode and ln.strip():
            i, x, y, z = ln.split(",")
            dz_ = float(z) - zc
            out.append(f"{i},{cx + (1.0 + ax * dz_) * (float(x) - cx):.10g},{cy + (1.0 + ay * dz_) * (float(y) - cy):.10g},{z}")
        else:
            out.append(ln)
    Path(mesh_inp).write_text("\n".join(out))


def build(a):
    t0 = time.time()
    out = Path(a.out)
    sec = L.blade_section(a.z / R_BLADE)
    filler = {"mat": "adhesive", "arc": a.te_filler, "nthick": a.te_nthick} if a.te_filler > 0 else None
    shifted = 0.0
    try:
        m2 = L.build_2d(sec, a.h, a.tmax, a.web_mode, filler)
    except AssertionError as ex:  # only when the unmodified T9d tool rejects the section ("tip spans two stacks", z 55)
        if "tip spans two stacks" not in str(ex):
            raise
        shifted = fix_tip_cells(sec, a.h)
        print(f"build_2d: {ex}; tip stack boundary moved: {shifted * 1e3:.2f} mm of arc re-assigned to the neighbouring stack", flush=True)
        m2 = L.build_2d(sec, a.h, a.tmax, a.web_mode, filler)
    meta = L.write_model(sec, m2, out, a.nchord, a.hz, a.nmid, PLANES)
    # OML nodes of the 2D mesh (depth 0) with arc-length tributary weights (open section: the two ends get half an interval)
    sk = m2["node_sk"]
    oml = sorted(((s, i) for i, (s, d) in sk.items() if abs(d) < 1e-12))
    ss = np.array([o[0] for o in oml])
    ids = np.array([o[1] for o in oml])
    arc = np.array([sec.arc_at(s) for s in ss])
    w = np.zeros(len(arc))
    w[1:-1] = 0.5 * (arc[2:] - arc[:-2])
    w[0], w[-1] = 0.5 * (arc[1] - arc[0]), 0.5 * (arc[-1] - arc[-2])
    meta.update(z=a.z, oml_ids=ids.tolist(), oml_w=w.tolist(), h=a.h, tmax=a.tmax, hz=a.hz, nmid=a.nmid, nchord=a.nchord, te_filler=a.te_filler, web_mode=a.web_mode,
                n_ply_levels=int(len(m2["Dn"])), te_nthick=a.te_nthick, tip_cell_shift_m=shifted)
    tx = ty = 0.0
    if a.taper:
        tx, ty = taper_rate(a.z) if a.taper == "auto" else (float(a.taper), float(a.taper))
        apply_taper(out / "mesh.inp", meta["cx"], meta["cy"], 0.5 * meta["L"], tx, ty)
    meta.update(taper=ty, taper_x=tx, taper_y=ty, tipload=bool(a.tipload), cases=list(TAPER_CASES if a.taper else CASES))
    json.dump(meta, open(out / "meta.json", "w"))
    ref_id, rot_id = meta["nnode"] - 1, meta["nnode"]
    loads = {"T": [(rot_id, 3, 1.0e6)], "MX": [(rot_id, 1, 1.0e6)], "MY": [(rot_id, 2, 1.0e6)], "FX": [(ref_id, 1, 1.0e6)], "FY": [(ref_id, 2, 1.0e6)], "F": [(ref_id, 3, 1.0e6)]}
    if a.tipload:  # the end moment that makes the flap bending moment at the window centre the one of the real blade: Mx(zc) = -(z_tip - z) Fy
        loads["FY"].append((rot_id, 1, 1.0e6 * ((meta["L"] - 0.5 * meta["L"]) - (Z_TIP - a.z if a.lever < 0 else a.lever))))
    with open(out / "all.inp", "w") as g:
        g.write("*INCLUDE, INPUT=mesh.inp\n")
        for k, c in enumerate(meta["cases"]):
            g.write("*STEP\n*STATIC\n")
            if k == 0:
                g.write("*BOUNDARY\nENDA, 1, 3, 0.\n")
            g.write(f"*CLOAD{'' if k == 0 else ', OP=NEW'}\n" + "".join(f"{nd}, {dof}, {val:.8g}\n" for nd, dof, val in loads[c]) + "*NODE PRINT, NSET=PLANES\nU\n*END STEP\n")
    print(f"built z={a.z} nchord={a.nchord} h={a.h} tmax={a.tmax} hz={a.hz} nmid={a.nmid} filler={a.te_filler} web={a.web_mode}: NQ={meta['NQ']} nz={meta['nz']} "
          f"elements={meta['nelem']} nodes={meta['nnode']} L={meta['L']:.3f} chord={meta['chord']:.3f} depth levels={meta['n_ply_levels']} [{time.time() - t0:.0f}s]", flush=True)


def run(a):
    out = Path(a.dir)
    env = dict(os.environ)
    ccx = env.get("CCX_BIN", "/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso")
    t0 = time.time()
    with open(out / "ccx_all.log", "w") as lg:
        rc = subprocess.call([ccx, "all"], cwd=out, stdout=lg, stderr=subprocess.STDOUT, env=env)
    print(f"ccx {ccx} rc={rc} [{time.time() - t0:.0f}s] threads OMP={env.get('OMP_NUM_THREADS')}", flush=True)
    if rc != 0:
        raise SystemExit(f"ccx failed, see {out}/ccx_all.log")


def fit_rot(xy, w, U, cx, cy):
    """Rotation about +z (antisymmetric part of the in-plane affine fit), axial slope data not needed here; returns (theta, wz coefficients (a, bx, by))."""
    X = np.column_stack([np.ones(len(xy)), xy[:, 0] - cx, xy[:, 1] - cy])
    A = X.T @ (w[:, None] * X)
    cu = np.linalg.solve(A, X.T @ (w * U[:, 0]))
    cv = np.linalg.solve(A, X.T @ (w * U[:, 1]))
    cw = np.linalg.solve(A, X.T @ (w * U[:, 2]))
    return 0.5 * (cv[1] - cu[2]), cw


def analyze(a):
    """Compliance ROWS of the twist rate kappa_t and the edge-bending curvature kappa_b (rotation about y per unit z) over the six loads [Fe(=Fx), Fb(=Fy), Ft(=Fz), Me(=Mx), Mb(=My), Mt(=Mz)]
    about the section centroid, per window and read; then the unit-tip-load recon of ``l7p_recon.recon`` at the station."""
    import l7p_recon as RC

    out = Path(a.dir)
    meta = json.load(open(out / "meta.json"))
    levels, zl = meta["levels"], meta["zs_levels"]
    zk = dict(zip(levels, zl, strict=False))
    N2, L_ = meta["N2"], meta["L"]
    xy = np.array(meta["corner_xy"])
    wa = np.array(meta["wnode"])
    oml = np.array(meta["oml_ids"])
    wo = np.array(meta["oml_w"])
    cx, cy = meta["cx"], meta["cy"]
    cases = meta.get("cases")
    if not cases or not isinstance(cases[0], str):  # runs built before the case list was stored: the write_model list is [name, dof, load] of the old 4 cases
        cases = list(CASES)
    taper = float(meta.get("taper", 0.0))
    blocks = dict(zip(cases, L.parse_dat(out / "all.dat", len(cases)), strict=False))
    near = lambda fr: levels[int(np.argmin([abs(z - fr * L_) for z in zl]))]  # noqa: E731
    wins = {"mid_third": (near(1 / 3), near(2 / 3)), "mid_fifth": (near(0.4), near(0.6))}

    def plane(blk, k, read):
        ids = np.array([1 + k * N2 + i for i in range(N2)])
        U = np.array([blk[i] for i in ids])
        fx = 1.0 + float(meta.get("taper_x", 0.0)) * (zk[k] - 0.5 * L_)  # affine loft: the plane nodes sit at c + (fx dx, fy dy); areas scale fx fy, OML arc lengths ~ sqrt(fx fy)
        fy = 1.0 + taper * (zk[k] - 0.5 * L_)
        xyk = np.array([cx, cy]) + np.array([fx, fy]) * (xy - np.array([cx, cy]))
        if read == "area":
            return fit_rot(xyk, wa * fx * fy, U, cx, cy)
        return fit_rot(xyk[oml], wo * np.sqrt(fx * fy), U[oml], cx, cy)

    res = {"meta": {k: v for k, v in meta.items() if k not in ("corner_xy", "wnode", "oml_ids", "oml_w")}}
    z = meta["z"]
    for wn, (k1, k2) in wins.items():
        zc = 0.5 * (zk[k1] + zk[k2])
        dz = zk[k2] - zk[k1]
        for read in ("area", "oml"):
            kt, kb = {}, {}
            for c in cases:
                t1, w1 = plane(blocks[c], k1, read)
                t2, w2 = plane(blocks[c], k2, read)
                kt[c] = (t2 - t1) / dz / 1.0e6  # twist rate per unit load
                kb[c] = -(w2[1] - w1[1]) / dz / 1.0e6  # rotation-about-y rate (phi_y = -dw/dx)
            if taper:  # tapered loft, tip-equivalent loads: D_F straight from the response (no prismatic statics): flap force through the centroid with the real bending moment at zc
                r = {"zc": zc, "GJ_eff": 1.0 / kt["T"], "D_F": -kt["FY"] / kt["T"] + (cx - R0T[0]), "kap_raw_t": kt, "taper": taper, "taper_x": meta.get("taper_x"), "tipload": meta.get("tipload")}
                res[f"{wn}/{read}"] = r
                continue
            row = {}
            for nm, k in (("St", kt), ("Sb", kb)):
                s_me, s_mb = k["MX"], k["MY"]
                # a tip force at the centroid has Mx = -(L - z) Fy, My = +(L - z) Fx at the station: remove the moment part to leave the shear-force compliance
                row[nm] = [k["FX"] - s_mb * (L_ - zc), k["FY"] + s_me * (L_ - zc), k["F"], k["MX"], k["MY"], k["T"]]  # [Fe, Fb, Ft, Me, Mb, Mt]
            r = RC.recon(np.array(row["St"]), np.array(row["Sb"]), (cx, cy), z, Z_TIP, R0T, RC.alpha_at(z))
            r.update(zc=zc, St=row["St"], Sb=row["Sb"], kap_raw_t=kt, kap_raw_b=kb)
            res[f"{wn}/{read}"] = r
    json.dump(res, open(a.json or out / "result.json", "w"), indent=1)
    for kk, v in res.items():
        if kk == "meta":
            continue
        if "x_sc" not in v:
            print(f"{kk:16s} GJeff {v['GJ_eff']:.4e}  D_F {v['D_F']:+.4f}  (taper x {v['taper_x']:+.5f} y {v['taper']:+.5f} /m, tipload {v['tipload']})")
            continue
        print(f"{kk:16s} GJeff {v['GJ_eff']:.4e}  x_sc {v['x_sc']:+.4f} y_sc {v['y_sc']:+.4f}  D_F {v['D_F']:+.4f}  D_E {v['D_E']:+.4f}  [D_E parts: shear-torque {v['D_E_parts']['shear_torque']:+.3f} curv {v['D_E_parts']['curv']:+.3f} coupling {v['D_E_parts']['coupling']:+.3f}]")
    return res


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--z", type=float, required=True)
    b.add_argument("--nchord", type=float, default=8.0)
    b.add_argument("--h", type=float, default=0.1)
    b.add_argument("--tmax", type=float, default=0.03)
    b.add_argument("--hz", type=float, default=0.3)
    b.add_argument("--nmid", type=int, default=5)
    b.add_argument("--te-filler", dest="te_filler", type=float, default=0.0)
    b.add_argument("--te-nthick", dest="te_nthick", type=int, default=1)
    b.add_argument("--web-mode", dest="web_mode", default="bonded", choices=["bonded", "through"])
    b.add_argument("--taper", default="", help="similarity loft with d ln(chord)/dz = this value, or 'auto' (the yaml chord slope at the station); runs only T and FY")
    b.add_argument("--lever", type=float, default=-1.0, help="override the flap-force lever (z_tip - z, m) of --tipload: the bending moment at the window centre; 0 = shear only (Resal control)")
    b.add_argument("--tipload", action="store_true", help="add the end moment that gives the FY case the flap bending moment of the real blade at the window centre")
    b.add_argument("--out", required=True)
    r = sp.add_parser("run")
    r.add_argument("dir")
    n = sp.add_parser("analyze")
    n.add_argument("dir")
    n.add_argument("--json", default=None)
    a = ap.parse_args()
    {"build": build, "run": run, "analyze": analyze}[a.cmd](a)


if __name__ == "__main__":
    main()
