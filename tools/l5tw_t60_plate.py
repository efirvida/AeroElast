"""L5 two-way T60 Q1b (README Part 3 and amendment A1): a simply supported rectangular plate under uniform in-plane compression, ours (MITC4, production ``assemble_geometric_stiffness(stress_field=...)``)
and CalculiX S8R against the classical closed form, at the elements per half-wave of the blade's critical mode and refined x2, x4, x8.

Ours reuses ``mitc4_plate_buckling`` of the T7 anchor (``tests/validation/element/test_plate_buckling_analytic.py``; hard simple support, prescribed stress, ``N_cr = lambda sigma0 h``).  CalculiX: S8R on the SAME element grid
(corner + mid-side nodes), ``w = 0`` on the four edges, consistent nodal edge forces on the two loaded edges, in the T40 two-step recipe (a ``*STATIC`` step with the load, then ``*BUCKLE`` with the same load) and,
as a control of that recipe, with the load in the static step only.

    scripts/aeroenv.sh python -u tools/l5tw_t60_plate.py run --spec logs/l5_twoway/t60/plate/spec.json --out logs/l5_twoway/t60/plate/plate.json [--ccx-bin <ccx>] [--levels 1 2 4 8]
    scripts/aeroenv.sh python tools/l5tw_t60_plate.py spec --modes logs/l5_twoway/t60/modes/modes_n20.json --out logs/l5_twoway/t60/plate/spec.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t40_arbiter as T40  # noqa: E402
import l5tw_t60_core as C  # noqa: E402

P_REF = 1000.0  # N/m of the ccx edge load; the factor is N_cr / P_REF
DEFAULT_LEVELS = (1, 2, 4, 8)


def spec_from_modes(path: Path) -> dict:
    """README Part 3 amendment A1: the plate of the lowest ``te_95`` mode of the N20 modes file (lobe extents, elements per half-wave, the median laminate of the elements touching the lobe)."""
    doc = json.loads(path.read_text())
    mode = next((m for m in doc["modes"]["modes"] if m["family"] == "te_95"), None)
    if mode is None:
        raise RuntimeError(f"no te_95 mode among the {len(doc['modes']['modes'])} lowest of {path}")
    lay = mode["lobe_layups"]
    along_span = mode["lobe"]["span_extent_m"] >= mode["lobe"]["chord_extent_m"]
    spec = C.plate_spec(mode["lobe"], h_m=lay["stack"]["median_total_mm"] * 1e-3, d11=lay["d11_median_Nm" if along_span else "d22_median_Nm"])
    state = (doc.get("Q2a_state") or {}).get("z95 te")
    spec.update({"tension_over_shear_z95": (state["N_ss"] / state["N_sc"]) if state else None, "source": str(path), "mode_lambda": mode["lambda"], "mode_z_of_largest_node": mode["z_of_largest_node"], "lobe": mode["lobe"], "lobe_closed_form_area_share": lay.get("closed_form_area_share"),
                 "closed_form_Kirchhoff_N_per_m": C.plate_iso_ncr(spec["a"], spec["b"], spec["h"], spec["E"], spec["nu"])[0], "shear_term": C.shear_term(spec["a"], spec["b"], spec["h"], spec["E"], spec["nu"])})
    return spec


def shear_closed_form(spec: dict, ratio: float, terms: int = 24) -> float:
    """``N_xy,cr`` [N/m] of the simply supported Kirchhoff plate under ``N_x = ratio N_xy`` (tension positive) and ``N_xy`` by the Galerkin double-sine series of T40 (``l5tw_t40_arbiter.galerkin_lambda``, whose
    plate constants are module globals: set to this plate's E, nu, h for the call and restored)."""
    saved = (T40.PLATE_E, T40.PLATE_NU, T40.PLATE_H)
    T40.PLATE_E, T40.PLATE_NU, T40.PLATE_H = spec["E"], spec["nu"], spec["h"]
    try:
        return float(T40.galerkin_lambda(ratio, 1.0, spec["a"], spec["b"], terms=terms))
    finally:
        T40.PLATE_E, T40.PLATE_NU, T40.PLATE_H = saved


def closed_form(spec: dict, load: str, ratio: float) -> float:
    return C.plate_iso_ncr(spec["a"], spec["b"], spec["h"], spec["E"], spec["nu"])[0] if load == "compression" else shear_closed_form(spec, ratio, terms=32)


def ours_shear(spec: dict, nx: int, ny: int, ratio: float) -> tuple[float, float]:
    """MITC4 plate (the T7 model: hard simple support, drilling and rigid modes removed) under the prescribed element stress ``[ratio tau, 0, tau]`` through ``assemble_geometric_stiffness(stress_field=...)``:
    the smallest positive factor and ``N_xy,cr = lambda tau h``."""
    from scipy.sparse.linalg import LinearOperator, eigs, splu

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily
    from tests.validation.element import test_plate_buckling_analytic as P

    mesh = P._plate_mesh(nx, ny, spec["a"], spec["b"])
    prop = ShellProperty(material=IsotropicMaterial(name="plate", E=spec["E"], nu=spec["nu"], rho=1000.0), thickness=spec["h"])
    asm = MeshAssembler(mesh=mesh, model={"elements": {"element_family": ElementFamily.SHELL, "properties": {"plate": prop}}})
    dpn, tol = asm.dofs_per_node, 1e-9 * max(spec["a"], spec["b"])
    fixed = set()
    for node in asm.nodes:
        i = asm.node_id_to_index[node.id]
        x, y, _ = node.coords
        on_x, on_y = abs(x) < tol or abs(x - spec["a"]) < tol, abs(y) < tol or abs(y - spec["b"]) < tol
        dofs = {5} | ({2} if on_x or on_y else set()) | ({3} if on_x else set()) | ({4} if on_y else set()) | ({0} if abs(x) < tol else set()) | ({1} if abs(y) < tol else set())
        fixed.update(i * dpn + d for d in dofs)
    free = np.array(sorted(set(range(asm.dofs_count)) - fixed), dtype=np.int64)
    tau = 1.0e6
    stress = {el.id: np.array([ratio * tau, 0.0, tau]) for el in asm.elements}
    K = P._to_scipy(asm.assemble_stiffness_matrix())[free][:, free].tocsc()
    G = P._to_scipy(asm.assemble_geometric_stiffness(stress_field=stress))[free][:, free].tocsr()
    lu = splu(K)
    nu = eigs(LinearOperator(K.shape, matvec=lambda v: lu.solve(-(G @ v))), k=6, which="LR", tol=1e-10, v0=np.random.default_rng(0).normal(size=len(free)), return_eigenvectors=False)
    lam = float(1.0 / nu.real[nu.real > 0].max())
    return lam, lam * tau * spec["h"]


def ours_level(spec: dict, level: int, load: str = "compression", ratio: float = 0.0) -> dict:
    """MITC4 on ``n_long * level`` x ``n_short * level`` elements (long side along the load): compression ``N_cr = lambda sigma0 h`` (the T7 anchor function) or tension + shear ``N_xy,cr``."""
    nx, ny = spec["n_long"] * level, spec["n_short"] * level
    ref = closed_form(spec, load, ratio)
    if load == "shear":
        lam, ncr = ours_shear(spec, nx, ny, ratio)
        return {"level": level, "nx": nx, "ny": ny, "lambda": lam, "N_cr": ncr, "closed_form": ref, "rel_error": ncr / ref - 1.0}
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.properties import ShellProperty
    from tests.validation.element import test_plate_buckling_analytic as P

    prop = ShellProperty(material=IsotropicMaterial(name="plate", E=spec["E"], nu=spec["nu"], rho=1000.0), thickness=spec["h"])
    lam, residual, _w, _xyz, _ = P.mitc4_plate_buckling(nx, ny, spec["a"], spec["b"], "xx", n_modes=4, prop=prop)
    ncr = float(lam[0] * P.SIGMA0 * spec["h"])
    return {"level": level, "nx": nx, "ny": ny, "lambda_lowest4": [float(v) for v in lam], "N_cr": ncr, "closed_form": ref, "rel_error": ncr / ref - 1.0, "residual": float(residual[0])}


def edge_forces(nx: int, ny: int, a: float, b: float, load: str, ratio: float, node: dict) -> dict:
    """Consistent nodal edge forces ``{(node id, dof): force}`` of the plate loads (``P_REF`` N/m): compression on the two x edges, or the shear flow on the four edges plus the tension ``ratio * P_REF`` on the x edges."""
    wy, wx = C.edge_nodal_weights(ny, b), C.edge_nodal_weights(nx, a)
    f: dict = {}

    def add(n, dof, v):
        f[(n, dof)] = f.get((n, dof), 0.0) + v

    for j in range(2 * ny + 1):
        if load == "compression":
            add(node[(0, j)], 1, P_REF * wy[j])
            add(node[(2 * nx, j)], 1, -P_REF * wy[j])
        else:
            add(node[(0, j)], 1, -ratio * P_REF * wy[j])
            add(node[(2 * nx, j)], 1, ratio * P_REF * wy[j])
            add(node[(0, j)], 2, -P_REF * wy[j])
            add(node[(2 * nx, j)], 2, P_REF * wy[j])
    if load == "shear":
        for i in range(2 * nx + 1):
            add(node[(i, 0)], 1, -P_REF * wx[i])
            add(node[(i, 2 * ny)], 1, P_REF * wx[i])
    return f


def ccx_plate_deck(spec: dict, nx: int, ny: int, recipe: str, load: str = "compression", ratio: float = 0.0) -> str:
    """CalculiX deck of the S8R plate (corner and mid-side nodes of an ``nx`` x ``ny`` grid, no element-centre nodes)."""
    a, b = spec["a"], spec["b"]
    node = {}
    lines = ["*NODE"]
    for j in range(2 * ny + 1):
        for i in range(2 * nx + 1):
            if i % 2 == 1 and j % 2 == 1:
                continue
            node[(i, j)] = len(node) + 1
            lines.append(f"{node[(i, j)]}, {a * i / (2 * nx):.12g}, {b * j / (2 * ny):.12g}, 0.0")
    lines.append("*ELEMENT, TYPE=S8R, ELSET=EALL")
    k = 0
    for ey in range(ny):
        for ex in range(nx):
            k += 1
            i, j = 2 * ex, 2 * ey
            ids = [node[(i, j)], node[(i + 2, j)], node[(i + 2, j + 2)], node[(i, j + 2)], node[(i + 1, j)], node[(i + 2, j + 1)], node[(i + 1, j + 2)], node[(i, j + 1)]]
            lines.append(f"{k}, " + ", ".join(str(v) for v in ids))
    edge = sorted(n for (i, j), n in node.items() if i in (0, 2 * nx) or j in (0, 2 * ny))
    lines += ["*NSET, NSET=EDGE"] + [", ".join(str(n) for n in edge[p : p + 12]) for p in range(0, len(edge), 12)]
    lines += ["*MATERIAL, NAME=PL", "*ELASTIC", f"{spec['E']:.10g}, {spec['nu']}", f"*SHELL SECTION, ELSET=EALL, MATERIAL=PL", f"{spec['h']:.10g}"]
    lines += ["*BOUNDARY", "EDGE, 3, 3", f"{node[(0, 0)]}, 1, 2", f"{node[(2 * nx, 0)]}, 2, 2"]
    cload = ["*CLOAD"] + [f"{n}, {d}, {v:.12g}" for (n, d), v in sorted(edge_forces(nx, ny, a, b, load, ratio, node).items())]
    step2 = "\n".join(cload) if recipe == "both_steps" else ""
    lines += ["*STEP", "*STATIC", *cload, "*NODE FILE,OUTPUT=2D", "U", "*END STEP", "*STEP", "*BUCKLE", "4", *([step2] if step2 else []), "*END STEP"]
    return "\n".join(lines) + "\n"


def ccx_level(spec: dict, level: int, recipe: str, ccx_bin: str, threads: int, load: str = "compression", ratio: float = 0.0) -> dict:
    nx, ny = spec["n_long"] * level, spec["n_short"] * level
    with tempfile.TemporaryDirectory(prefix=f"t60plate_{level}_{recipe}_", dir=os.environ.get("TMPDIR")) as d:
        Path(d, "p.inp").write_text(ccx_plate_deck(spec, nx, ny, recipe, load, ratio))
        env = {**os.environ, "OMP_NUM_THREADS": str(threads), "CCX_NPROC_EQUATION_SOLVER": str(threads)}
        run = subprocess.run([ccx_bin, "p"], cwd=d, env=env, capture_output=True, text=True, check=False)
        (Path(d) / "p.stdout").write_text(run.stdout + run.stderr)
        if run.returncode or "*ERROR" in run.stdout:
            return {"level": level, "recipe": recipe, "nx": nx, "ny": ny, "error": (run.stdout + run.stderr)[-600:]}
        lam = T40.buckling_factors(Path(d, "p.dat"))
    ref = closed_form(spec, load, ratio)
    ncr = float(lam[0] * P_REF)
    return {"level": level, "recipe": recipe, "nx": nx, "ny": ny, "lambda_lowest": [float(v) for v in lam], "N_cr": ncr, "closed_form": ref, "rel_error": ncr / ref - 1.0}


def cmd_spec(a) -> int:
    spec = spec_from_modes(a.modes)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(spec, indent=1) + "\n")
    print(json.dumps({k: spec[k] for k in ("a", "b", "h", "E", "n_long", "n_short", "aspect", "closed_form_Kirchhoff_N_per_m", "shear_term")}, indent=1))
    return 0


def cmd_run(a) -> int:
    t0 = time.time()
    spec = json.loads(a.spec.read_text())
    ratio = (a.ratio if a.ratio is not None else spec["tension_over_shear_z95"]) if a.load == "shear" else 0.0
    doc = {"spec": spec, "load": a.load, "ratio": ratio, "levels": list(a.levels), "ours": [], "ccx": {"both_steps": [], "static_only": []}}
    if a.load == "shear":
        doc["galerkin_24_32_terms"] = [shear_closed_form(spec, ratio, 24), shear_closed_form(spec, ratio, 32)]
        if abs(doc["galerkin_24_32_terms"][0] / doc["galerkin_24_32_terms"][1] - 1.0) > 1e-3:
            raise RuntimeError(f"the Galerkin series has not converged to 3 digits: {doc['galerkin_24_32_terms']}")

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")

    for lv in a.levels:
        doc["ours"].append(ours_level(spec, lv, a.load, ratio))
        print(f"[{time.time() - t0:6.0f}s] ours level {lv}: error {doc['ours'][-1]['rel_error'] * 100:+.3f} %", flush=True)
        save()
    if a.ccx_bin:
        for recipe in (("both_steps", "static_only") if a.load == "compression" else ("both_steps",)):
            for lv in a.levels:
                r = ccx_level(spec, lv, recipe, a.ccx_bin, a.threads, a.load, ratio)
                doc["ccx"][recipe].append(r)
                print(f"[{time.time() - t0:6.0f}s] ccx {recipe} level {lv}: " + (f"error {r['rel_error'] * 100:+.3f} %" if "rel_error" in r else "FAILED " + r["error"][-200:]), flush=True)
                save()
    doc["reading"] = {"ours": C.plate_reading({r["level"]: r["rel_error"] for r in doc["ours"]})}
    for recipe, rows in doc["ccx"].items():
        ok = {r["level"]: r["rel_error"] for r in rows if "rel_error" in r}
        if len(ok) >= 2:
            doc["reading"][f"ccx_{recipe}"] = C.plate_reading(ok)
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("spec")
    s.add_argument("--modes", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_spec)
    r = sub.add_parser("run")
    r.add_argument("--spec", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--levels", type=int, nargs="+", default=list(DEFAULT_LEVELS))
    r.add_argument("--ccx-bin", default=None)
    r.add_argument("--load", choices=("compression", "shear"), default="compression")
    r.add_argument("--ratio", type=float, default=None, help="shear case: N_x / N_xy (default: the median N_ss / N_sc of the TE region at z 94.5-96 in the N20 modes file of the spec)")
    r.add_argument("--threads", type=int, default=4)
    r.set_defaults(fn=cmd_run)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
