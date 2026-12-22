"""L5 T99 one-off driver (logs/l5_twoway/t99/README.md sections 5, 6, 9 and README_addendum1.md): mesh gates, the mesh files, the verification cases, the station solves and the report arithmetic.
Reports and arithmetic only: the geometry is in the tested ``l5tw_t99_mesh``, the quantities and the decision rule in the tested ``l5tw_t99_map``, the solver call in ``l5tw_t99_solve``.

    scripts/aeroenv.sh python tools/l5tw_t99_run.py mesh-gates --out logs/l5_twoway/t99          # geometry only, no solver, about 1-2 minutes
    $SCRATCH/envs/t99_secfem/bin/python -I tools/l5tw_t99_run.py ...                              # the solves (dolfinx, b3_secfem)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_section as S  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402
import l5tw_t99_mesh as MS  # noqa: E402

YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
L5 = REPO / "logs" / "l5_twoway"
ETAS = (0.25, 0.40, 0.50, 0.60)
YAML_SHA256 = "af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_hashes(out: Path, names=None, solver: str = "secfem") -> dict:
    res = {}
    default = (("README.md", "preset_sha256.txt"), ("README_addendum1.md", "addendum1_sha256.txt"))
    if solver == "opensg":
        default += (("README_addendum2_opensg.md", "addendum2_sha256.txt"),)
    for name, f in names or default:
        want = (out / f).read_text().split()[0]
        got = sha(out / name)
        if got != want:
            raise SystemExit(f"{name} does not match {f}")
        res[name] = got
    return res


def min_angle_deg(nodes, tris) -> np.ndarray:
    p = nodes[tris]
    e = [p[:, 1] - p[:, 0], p[:, 2] - p[:, 1], p[:, 0] - p[:, 2]]
    L = [np.hypot(*x.T) for x in e]
    ang = [np.degrees(np.arccos(np.clip((-(e[i] * e[(i + 1) % 3]).sum(1)) / (L[i] * L[(i + 1) % 3]), -1, 1))) for i in range(3)]
    return np.min(ang, axis=0)


def mesh_gate_row(blade, eta: float, variant: str, level: str, st79=None, ref=None) -> dict:
    """G-M and G-Q for one mesh: per-material area against T79's ``integrate`` (variant a, truncation and web trimming), element counts, minimum angle, tiny triangles."""
    st79 = st79 or Y.station(blade, eta, 4000)
    if ref is None:
        ref = S.integrate(st79.outline, st79.stacks, st79.webs).area_by_name
    m = MS.station_mesh(blade, eta, variant, MS.LEVELS[level], st=st79)
    a = MS.tri_areas(m.nodes, m.tris)
    ma = min_angle_deg(m.nodes, m.tris)
    got = m.meta["area_by_name"]
    tot = sum(ref.values())
    ratios = {n: got.get(n, 0.0) / v for n, v in ref.items()}
    big = {n: r for n, r in ratios.items() if ref[n] >= 0.01 * tot}
    return {"eta": eta, "variant": variant, "level": level, "n_tris": len(a), "n_nodes": len(m.nodes), "min_angle_deg": float(ma.min()), "n_below_10deg": int((ma < 10).sum()), "min_area": float(a.min()),
            "n_area_below_1e-9": int((a < 1e-9).sum()), "inverted": int((a <= 0).sum()), "cavity_triangles": m.meta["cavity_triangles"], "area_ratio": ratios, "gate_GM_met": bool(all(abs(r - 1.0) <= 0.02 for r in big.values())),
            "area_total_ratio": float(a.sum() / tot), "adhesive_area": got.get("adhesive", 0.0), "area_by_name": got, "T79_area": ref}


def cmd_mesh_gates(a) -> int:
    out = a.out
    doc = {"hashes": check_hashes(out, (("README.md", "preset_sha256.txt"),) if a.before_addendum else None), "yaml_sha256": sha(YAML), "rows": []}
    if doc["yaml_sha256"] != YAML_SHA256:
        raise SystemExit("the yaml is not the official one")
    blade = Y.load(YAML)
    for eta in ETAS:
        st79 = Y.station(blade, eta, 4000)
        ref = S.integrate(st79.outline, st79.stacks, st79.webs).area_by_name
        for variant in ("Y", "C", "O"):
            for level in ("m1", "m2", "m3", "m4"):
                if variant == "O" and level not in ("m2", "m3"):
                    continue
                r = mesh_gate_row(blade, eta, variant, level, st79, ref)
                doc["rows"].append(r)
                print(eta, variant, level, r["n_tris"], f"minang {r['min_angle_deg']:.1f}", "GM", r["gate_GM_met"], f"tot {r['area_total_ratio']:.4f}", flush=True)
    (out / "mesh_gates.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    lines = ["# T99 mesh gates (geometry only; no solver was run on any of these meshes)", "", "Per-material area of the mesh against T79's `integrate` (G-M, 2 % per material of >= 1 % of the area), element counts and quality (G-Q).", "",
             "| eta | variant | level | triangles | min angle | n < 10 deg | min area m^2 | total area / T79 | adhesive m^2 | worst material ratio (>= 1 % share) | G-M |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in doc["rows"]:
        tot = sum(r["T79_area"].values())
        big = {n: v for n, v in r["area_ratio"].items() if r["T79_area"][n] >= 0.01 * tot}
        worst = max(big.items(), key=lambda kv: abs(kv[1] - 1.0))
        lines.append(f"| {r['eta']:.2f} | {r['variant']} | {r['level']} | {r['n_tris']} | {r['min_angle_deg']:.1f} | {r['n_below_10deg']} | {r['min_area']:.1e} | {r['area_total_ratio']:.4f} | {r['adhesive_area']:.2e} | {worst[0]} {worst[1]:.4f} | {'met' if r['gate_GM_met'] else 'NOT met'} |")
    (out / "mesh_gates.md").write_text("\n".join(lines) + "\n")
    return 0 if all(r["gate_GM_met"] or r["variant"] == "C" for r in doc["rows"]) else 1


def cmd_station(a) -> int:
    """One solve: mesh (eta, variant, level, interpolation) -> b3_secfem -> K and the quantities of README section 2 -> ``<out>/stations/<tag>.json`` (+ the mesh npz in the scratch directory)."""
    import l5tw_t99_map as MP

    check_hashes(a.out, solver=a.solver)
    out = a.out / ("stations" if a.solver == "secfem" else f"stations_{a.solver}")
    out.mkdir(parents=True, exist_ok=True)
    tag = f"e{a.eta:.2f}_{a.variant}_{a.level}" + (f"_{a.tag}" if a.tag else "")
    blade = Y.load(YAML)
    if a.skip_existing and (out / f"{tag}.json").exists():
        print(tag, "exists: skipped", flush=True)
        return 0
    t0 = time.time()
    mesh = MS.station_mesh(blade, a.eta, a.variant, MS.LEVELS[a.level], interp=a.interp)
    t_mesh = time.time() - t0
    mats = MS.yaml_materials(YAML)
    work = Path(a.work) / tag
    MS.save_mesh(mesh, work.with_suffix(".npz")) if a.save_mesh else None
    if a.solver == "secfem":
        import l5tw_t99_solve as SV

        sol = SV.solve_mesh(mesh, mats, work, swap=a.swap)
    else:
        import l5tw_t99_opensg as OS

        sol = OS.solve_mesh_opensg(mesh, mats, work, swap=a.swap)
    q = MP.quantities_from_K(sol["K"])
    doc = {"tag": tag, "eta": a.eta, "variant": a.variant, "level": a.level, "interp": a.interp, "swap": a.swap, "solver": a.solver, "yaml_sha256": sha(YAML), "n_tris": sol["n_tris"], "n_nodes": sol["n_nodes"], "seconds_mesh": t_mesh,
           "seconds_solve": sol["seconds"], "K": sol["K"].tolist(), "M": sol["M"].tolist() if "M" in sol else None, "quantities": q, "shear_center_secfem_xy": sol.get("shear_center_secfem_xy"), "area_by_name": mesh.meta["area_by_name"],
           "versions": _versions()}
    (out / f"{tag}.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(tag, f"tris {sol['n_tris']} solve {sol['seconds']:.1f}s", {k: q[k] for k in ("EA", "EI_flap_ref", "EI_edge_ref", "GJ", "ec_c", "ec_h", "c_sc", "h_sc")}, flush=True)
    return 0


def _versions() -> dict:
    import importlib.metadata as md

    out = {}
    for p in ("fenics-dolfinx", "petsc4py", "numpy", "scipy", "b3_secfem", "opensg", "jax", "pypardiso", "shapely", "triangle"):
        try:
            out[p] = md.version(p)
        except md.PackageNotFoundError:
            out[p] = None
    return out


PLAN_COST = {"m1": 1, "m2": 1.4, "m3": 2.4, "m4": 4.8}  # relative cost of a solve (the triangle counts grow like this), used to start the heavy ones first


def plan() -> list[dict]:
    """README section 9 + addendum 1 section A4: Y and C at m1-m4, O at m2 and m3, S1 (PCHIP) and S2 (orientation swap) of Y at m2; four stations."""
    jobs = []
    for eta in ETAS:
        for lv in ("m1", "m2", "m3", "m4"):
            jobs += [{"eta": eta, "variant": "Y", "level": lv}, {"eta": eta, "variant": "C", "level": lv}]
        jobs += [{"eta": eta, "variant": "O", "level": "m2"}, {"eta": eta, "variant": "O", "level": "m3"}]
        jobs += [{"eta": eta, "variant": "Y", "level": "m2", "interp": "pchip", "tag": "pchip"}, {"eta": eta, "variant": "Y", "level": "m2", "swap": True, "tag": "swap"}]
    jobs.sort(key=lambda j: -PLAN_COST[j["level"]])
    return jobs


def cmd_plan(a) -> int:
    lines = []
    for j in plan():
        c = f"python -I $R/tools/l5tw_t99_run.py station --eta {j['eta']:.2f} --variant {j['variant']} --level {j['level']} --skip-existing"
        if j.get("interp"):
            c += f" --interp {j['interp']}"
        if j.get("swap"):
            c += " --swap"
        if j.get("tag"):
            c += f" --tag {j['tag']}"
        if a.solver != "secfem":
            c += f" --solver {a.solver}"
        lines.append(c)
    fn = "job_list.txt" if a.solver == "secfem" else f"job_list_{a.solver}.txt"
    a.out.joinpath(fn).write_text("\n".join(lines) + "\n")
    print(len(lines), "commands ->", a.out / fn)
    return 0


# pre-set tolerances of README section 4 (|error| in the unit of ``rows``: relative, or absolute / extent for a centre); informational entries are reported, never gate
V_TOL = {
    "V1": {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "ec_c": 2e-3, "ec_h": 2e-3, "c_sc": 2e-3, "h_sc": 2e-3},
    "V2": {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "c_sc": 2e-3, "h_sc": 2e-3},
    "V3_rot0": {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 5e-3, "EI_edge": 1e-2, "EI_flap": 1e-2},
    "V3_rot90": {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 5e-3, "EI_edge": 1e-2, "EI_flap": 1e-2},
    "V4": {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 1e-2, "EI_edge": 1.5e-2, "EI_flap": 1.5e-2, "GJ": 3e-2},
}


def cmd_verify(a) -> int:
    """README section 4: V1-V4 at m1 .. m4, judged at the finest (m4); the trend is printed.  Needs dolfinx and b3_secfem."""
    import l5tw_t99_verify as VF

    out = a.out / ("verification" if a.solver == "secfem" else f"verification_{a.solver}")
    out.mkdir(parents=True, exist_ok=True)
    sv = a.solver
    doc = {"hashes": check_hashes(a.out, solver=sv), "yaml_sha256": sha(YAML), "levels": a.levels, "solver": sv, "cases": {}}
    runners = {"V1": lambda lv, w: VF.run_v1(lv, w, sv), "V2": lambda lv, w: VF.run_v2(lv, w, sv), "V3_rot0": lambda lv, w: VF.run_v3(lv, w, 0.0, sv), "V3_rot90": lambda lv, w: VF.run_v3(lv, w, 90.0, sv),
               "V4": lambda lv, w: VF.run_v4(lv, w, sv)}
    work = Path(a.work)
    for name, fn in runners.items():
        doc["cases"][name] = {}
        for lv in a.levels:
            rows = fn(lv, work / f"{name}_{lv}")
            doc["cases"][name][lv] = {q: {"value": v[0], "reference": v[1], "error": v[2]} for q, v in rows.items()}
            print(name, lv, {q: round(v[2], 5) for q, v in rows.items()}, flush=True)
    finest = a.levels[-1]
    verdict = {}
    for name, tol in V_TOL.items():
        res = {q: abs(doc["cases"][name][finest][q]["error"]) <= t for q, t in tol.items()}
        verdict[name] = {"pass": all(res.values()), "per_quantity": res}
    doc["judged_at"] = finest
    doc["verdict"] = verdict
    doc["all_pass"] = all(v["pass"] for v in verdict.values())
    eps_c = max(abs(doc["cases"][n][finest][q]["error"]) for n in ("V3_rot0", "V3_rot90", "V4") for q in ("c_sc", "h_sc"))
    eps_rel = {q: max(abs(doc["cases"][n][finest][q]["error"]) for n in V_TOL if q in doc["cases"][n][finest] and q in ("EA", "EI_edge", "EI_flap", "GJ")) for q in ("EA", "EI_edge", "EI_flap", "GJ")}
    doc["eps_ver"] = {"c_over_W": eps_c, "relative": eps_rel}
    (out / "verification.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    lines = ["# T99 verification cases V1-V4 (README section 4; tolerances pre-set)", "", f"Judged at the finest level `{finest}`; errors relative to the reference, centres as |value - reference| / W (W = c-extent of the case). `value` / `reference` in SI.", ""]
    for name in V_TOL:
        lines += [f"## {name}  -> **{'PASS' if verdict[name]['pass'] else 'FAIL'}**", "", "| quantity | tolerance | " + " | ".join(f"error {lv}" for lv in a.levels) + f" | value ({finest}) | reference |", "|---|---|" + "---|" * (len(a.levels) + 2)]
        for q, row in doc["cases"][name][finest].items():
            tol = V_TOL[name].get(q)
            lines.append(f"| {q} | {'-' if tol is None else f'{tol:g}'} | " + " | ".join(f"{doc['cases'][name][lv][q]['error']:+.2e}" for lv in a.levels) + f" | {row['value']:.6g} | {row['reference']:.6g} |")
        lines.append("")
    lines.append(f"eps_ver (README section 8): centres {eps_c:.2e} of W; relative {', '.join(f'{k} {v:.2e}' for k, v in eps_rel.items())}. **all pass: {doc['all_pass']}**")
    (out / "verification.md").write_text("\n".join(lines) + "\n")
    return 0 if doc["all_pass"] else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("mesh-gates")
    g.add_argument("--out", type=Path, default=L5 / "t99")
    g.add_argument("--before-addendum", action="store_true", help="check only the README hash (the addendum quotes these geometry-only numbers and is hashed after them)")
    g.set_defaults(fn=cmd_mesh_gates)
    v = sub.add_parser("verify")
    v.add_argument("--out", type=Path, default=L5 / "t99")
    v.add_argument("--levels", nargs="+", default=["m1", "m2", "m3", "m4"])
    v.add_argument("--solver", choices=["secfem", "opensg"], default="secfem")
    v.add_argument("--work", default=None, help="scratch directory for the XDMF files (default: a fresh directory under $SCRATCH/tmp)")
    v.set_defaults(fn=cmd_verify)
    pl = sub.add_parser("plan")
    pl.add_argument("--out", type=Path, default=L5 / "t99")
    pl.add_argument("--solver", choices=["secfem", "opensg"], default="secfem")
    pl.set_defaults(fn=cmd_plan)
    st = sub.add_parser("station")
    st.add_argument("--out", type=Path, default=L5 / "t99")
    st.add_argument("--eta", type=float, required=True)
    st.add_argument("--variant", choices=["Y", "C", "O"], default="Y")
    st.add_argument("--level", choices=list(MS.LEVELS), default="m2")
    st.add_argument("--interp", choices=["linear", "pchip"], default="linear")
    st.add_argument("--swap", action="store_true", help="sensitivity S2: hoop and normal exchanged (beta + 90 deg)")
    st.add_argument("--tag", default="")
    st.add_argument("--save-mesh", action="store_true")
    st.add_argument("--skip-existing", action="store_true")
    st.add_argument("--solver", choices=["secfem", "opensg"], default="secfem")
    st.add_argument("--work", default=None)
    st.set_defaults(fn=cmd_station)
    a = ap.parse_args(argv)
    if getattr(a, "work", None) is None and a.cmd in ("verify", "station"):
        import os
        import tempfile

        a.work = tempfile.mkdtemp(prefix="t99_verify_", dir=os.environ.get("TMPDIR"))
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
