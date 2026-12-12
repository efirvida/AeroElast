"""L5 two-way T40 (S5 S6 S10 S15): an independent arbiter for the central claims of T39 (``tools/l5tw_t39_prestress.py``).

T39 found that the production K_G (centrifugal prestress: tension + shear) puts the TE panel of the L5 blade at 65-71 % of its linear buckling load (lambda_cr 1.545 / 1.490 / 1.415 on N20 / N30 / N40
at z 95.3-95.4 m) and the web free end at lambda 1.31 / 1.23 / 0.598 (the N40 negative pivot).  Everything rests on our own MITC4 K_G.  Earlier work on the same question
(odd/tasks/rotating-local-tip-modes.md L12-L17, L35-L39: CalculiX S8R gave 2.29 where MITC4 gave 0.52; the composite transverse-shear input of MITC4 is the face-governed A55) is the precedent.

``ccx``      (SLURM) CalculiX S8R on the SAME shell mesh (the run's own coned mesh, ``write_ccx_mesh`` as T10 / T6): ``*STATIC`` with ``*DLOAD CENTRIF`` at 7.56 rpm (point (0, 0, -hub), axis +y, clamped
             root), the global-frame ply-level stresses printed (``*EL PRINT, GLOBAL=YES``), then ``*BUCKLE`` with the same CENTRIF (the load factor scales the centrifugal load, as in
             ``tools/t6_ccx_centrifugal_buckling.py``).  The membrane resultant of each element (sum over plies of the ply-mean stress times the ply thickness) is compared with ours
             (``compute_prestress_field`` x h) element by element in z 88-100 m, and through the SAME section-force estimator of T39; the buckling factors and the mode locations are read from the
             ``.dat`` / ``.frd``.  Ours in the same job with A = K only (CalculiX has no spin softening in a linear step) on the same sets.
``plate``    (login node) the closed-form check of the production ``assemble_geometric_k`` path for in-plane SHEAR and tension + shear: a simply supported square Kirchhoff plate, Galerkin double-sine
             reference (an independent solve: the energy of the plate with N_x, N_xy, no FE) against MITC4 on three meshes; the shear-free limit (compression) is the existing anchor
             ``tests/validation/element/test_plate_buckling_analytic.py``.
``webend``   (SLURM, shell only) the web free end: ``web_min_thickness`` floor 0.001 / 0.002 / 0.005, buckling factors and the wavelength of the web-end mode in units of the element size.
``yamlweb``  (login node) the web laminate of the windIO yaml along the span.
``table``    (login node) ``table.md``.

    ccx     --run <run dir with case/> --tag <n20|n30> [--ccx-bin <path>] --workdir <dir>
    webend  --run <run dir with case/> --tag <n20|n30|n40> --floor <m>
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402
import l5tw_t39_prestress as T39P  # noqa: E402

T40 = REPO / "logs/l5_twoway/t40"
NEV = 20
CCX_DEFAULT = "/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso"


def centrif_card(omega2: float, hub: float) -> str:
    """``*DLOAD`` CENTRIF on every element (``T40ALL``): omega^2 [rad^2/s^2], a point of the rotation axis, the axis direction (+y)."""
    return f"*DLOAD\nT40ALL, CENTRIF, {omega2:.16g}, 0, 0, {-hub:.9g}, 0, 1, 0\n"


def ccx_deck(prefix: str, n_elements: int, omega2: float, hub: float, nev: int) -> str:
    """Model data + root clamp + the static CENTRIF step (ply stresses in the global frame, displacements) + the buckling step with the same CENTRIF."""
    card = centrif_card(omega2, hub)
    return (prefix + f"*ELSET,ELSET=T40ALL,GENERATE\n1,{n_elements},1\n**\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n"
            + "*STEP\n*STATIC\n" + card + "*EL PRINT,ELSET=T40ALL,GLOBAL=YES\nS\n*NODE FILE,OUTPUT=2D\nU\n*END STEP\n"
            + f"*STEP\n*BUCKLE\n{nev}\n" + card + "*EL PRINT,ELSET=T40ALL,FREQUENCY=0\nS\n*NODE FILE,OUTPUT=2D\nU\n*END STEP\n")


def parse_ply_resultants(dat: Path, plies: dict[int, list[float]]) -> dict[int, np.ndarray]:
    """First stress block of the ``.dat`` (the static step): per element label, ``N = sum_ply t_ply mean_ip(sigma)`` as a 3 x 3 tensor in the global frame (N/m).  Integration points are listed
    ply after ply; every ply holds the same number of points."""
    pts: dict[int, list[np.ndarray]] = {}
    active = False
    with dat.open() as handle:
        for line in handle:
            if "stresses (elem, integ.pnt." in line:
                if active:
                    break
                active = True
            elif active:
                f = line.split()
                if len(f) == 8 and f[0].isdigit() and f[1].isdigit():
                    pts.setdefault(int(f[0]), []).append(np.array([float(x.replace("D", "E")) for x in f[2:]]))
                elif pts and line.strip():
                    break
    out = {}
    for label, rows in pts.items():
        t = plies[label]
        if len(rows) % len(t):
            raise RuntimeError(f"element {label}: {len(rows)} integration points for {len(t)} plies")
        per = len(rows) // len(t)
        s = np.asarray(rows).reshape(len(t), per, 6).mean(axis=1)  # sxx syy szz sxy sxz syz per ply
        n6 = (np.asarray(t)[:, None] * s).sum(axis=0)
        out[label] = np.array([[n6[0], n6[3], n6[4]], [n6[3], n6[1], n6[5]], [n6[4], n6[5], n6[2]]])
    return out


def buckling_factors(dat: Path) -> np.ndarray:
    """Buckling load factors of the ``.dat`` of a ``*BUCKLE`` step."""
    values, active = [], False
    for line in dat.read_text(errors="replace").splitlines():
        if "B U C K L I N G" in line:
            active = True
        elif active and "E I G E N V A L U E" in line:
            break
        elif active and re.match(r"^\s*\d+\s+[+-]?[\d.]+[EDed][+-]?\d+\s*$", line):
            values.append(float(line.split()[1].replace("D", "E")))
    if not values:
        raise RuntimeError(f"no buckling factors in {dat}")
    return np.asarray(values)


def corr(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 2 and a.std() > 0 and b.std() > 0 else float("nan")


def compare_tables(ours: dict, ccx: dict) -> dict:
    """Per z bin and region: the median of N_ss / N_cc / N_sc [kN/m] of both codes, their ratio (ccx / ours of the medians), the element-by-element correlation and the median relative difference."""
    out = {}
    for lo, hi in T39P.BINS:
        for reg in ("te", "cap", "le", "web"):
            m = (ours["z"] >= lo) & (ours["z"] < hi) & (ours["region"] == reg)
            if not m.any():
                continue
            row = {"n": int(m.sum())}
            for name, key in (("N_ss", "sigma_ss"), ("N_cc", "sigma_cc"), ("N_sc", "sigma_sc")):
                a, b = ours[key][m] * ours["h"][m], ccx[key][m] * ccx["h"][m]
                row[name] = {"ours_kN_per_m_median": float(np.median(a) * 1e-3), "ccx_kN_per_m_median": float(np.median(b) * 1e-3), "corr": corr(a, b),
                             "median_abs_diff_over_median_abs": float(np.median(np.abs(a - b)) / max(np.median(np.abs(a)), 1e-30))}
            out[f"{lo:.0f}-{hi:.0f} {reg}"] = row
    return out


def mode_location(shape: np.ndarray, lc, te_nodes: np.ndarray, te_pos: np.ndarray) -> dict:
    """Location of a CalculiX buckling shape (corner-node displacements): the same measures as ``l5tw_t39_prestress.mode_report``."""
    full = np.zeros((lc.Xc.shape[0], 6))
    full[:, :3] = np.nan_to_num(shape)
    return T39P.mode_report(full.ravel(), np.arange(full.size), lc, te_nodes, te_pos, 6)


def ours_prestress(asm, mesh, lc, Xc: np.ndarray, span: np.ndarray):
    """The production centrifugal prestress of T39: K, K_G (assembled), the free dofs, the nodal centrifugal load, the element ``[sxx, syy, sxy]`` field of the static solution, the outer-shell nodes,
    their span positions and the slab frames."""
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5

    K, Kg, _Ksp, _K_eff, free, _ = T39P.operators(asm, mesh)
    f_cf = asm.assemble_centrifugal_load(bp.OMEGA, bp.AXIS, np.array([0.0, 0.0, -X5.HUB]))
    u_pre = T36M.Solver(asm, K, free).solve(f_cf)
    sigma = np.asarray(asm._rust.compute_prestress_field(u_pre))
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    return K, Kg, free, f_cf, sigma, outer, zn, T39P.slab_frames(lc, outer, zn[outer])


def cmd_ccx(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions
    from aeroelast.core.mesh.io.writers import write_ccx_mesh
    from aeroelast.models.blade.model import build_rust_properties
    from l5tw_t10_core import cut_before_boundary, frd_disp_blocks

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    dpn, Xc = asm.dofs_per_node, np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    stamp(f"{info['describe']} -> shell nodes {info['nodes']} elements {info['elements']}")
    a.workdir.mkdir(parents=True, exist_ok=True)
    deck = a.workdir / "model.inp"
    write_ccx_mesh(mesh, str(deck), properties=build_rust_properties(mesh.numad_mesh_data), boundary_nodeset="RootNodes", solver_type="Modal", num_modes=12, quadratic=True,
                   span_direction=tuple(float(v) for v in span), through_thickness="plane_stress")
    n_el = len(mesh.elements)
    (a.workdir / "t40.inp").write_text(ccx_deck(cut_before_boundary(deck.read_text()), n_el, bp.OMEGA**2, X5.HUB, a.nev))
    env = {**os.environ, "OMP_NUM_THREADS": str(a.threads), "CCX_NPROC_EQUATION_SOLVER": str(a.threads), "OPENBLAS_NUM_THREADS": "1"}
    stamp(f"deck written ({n_el} elements); ccx {a.ccx_bin}")
    if a.reuse:
        stamp("ccx results of the previous run reused")
    else:
        run = subprocess.run([a.ccx_bin, "t40"], cwd=a.workdir, env=env, capture_output=True, text=True, check=False)
        (a.workdir / "t40.stdout").write_text(run.stdout + run.stderr)
        if run.returncode or "*ERROR" in run.stdout:
            raise RuntimeError(f"ccx rc={run.returncode}; see {a.workdir / 't40.stdout'}")
        stamp("ccx finished")
    plies = {k + 1: [float(t) for _, t, _ in sec] for k, sec in enumerate(_layups(mesh))}
    resultants = parse_ply_resultants(a.workdir / "t40.dat", plies)
    label_of = {e.id: k + 1 for k, e in enumerate(mesh.elements)}
    K, Kg, free, f_cf, sigma, outer, zn, frames = ours_prestress(asm, mesh, lc, Xc, span)
    ours = T39P.element_stress_table(lc, asm, mesh, T39P.local_resultant(sigma), frames)
    theirs = T39P.element_stress_table(lc, asm, mesh, lambda i, _e1, _e2, _h: resultants[label_of[asm.elements[i].id]], frames)
    doc = {"tag": a.tag, "mesh": info, "ccx_bin": a.ccx_bin, "elements": compare_tables(ours, theirs),
           "closure": {"ours": T39P.prestress_report(ours, f_cf, lc, dpn, mesh)["closure"], "ccx": T39P.prestress_report(theirs, f_cf, lc, dpn, mesh)["closure"]}}
    stamp("prestress compared")
    # buckling: ccx
    lam_ccx = buckling_factors(a.workdir / "t40.dat")
    blocks = frd_disp_blocks((a.workdir / "t40.frd").read_text().splitlines(), len(Xc))
    shapes = blocks[-len(lam_ccx) :]
    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    doc["ccx_buckling"] = [{"lambda": float(v), **mode_location(s, lc, te_nodes, te_pos)} for v, s in zip(lam_ccx, shapes, strict=True)]
    stamp(f"ccx buckling factors {np.round(lam_ccx, 3).tolist()}")
    (T40 / f"ccx_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    # buckling: ours, A = K (no spin softening), same sets
    doc["ours_buckling_K_only"] = T39P.buckling_sets(K, Kg, free, lc, te_nodes, te_pos, zn, dpn, stamp, lambda b: None)
    doc["elapsed_s"] = time.time() - t0
    (T40 / f"ccx_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def cmd_closure(a) -> int:
    """Login / SLURM stage without ccx: ours only, the closure of the production prestress with the exact cut-force estimator (any mesh, here N40)."""
    t0 = time.time()
    T33.use_snapshot(a.snap)
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    _K, _Kg, _free, f_cf, sigma, _outer, _zn, frames = ours_prestress(asm, mesh, lc, Xc, span)
    ours = T39P.element_stress_table(lc, asm, mesh, T39P.local_resultant(sigma), frames)
    doc = {"tag": a.tag, "mesh": info, "closure": T39P.prestress_report(ours, f_cf, lc, asm.dofs_per_node, mesh)["closure"], "elapsed_s": time.time() - t0}
    (T40 / f"closure_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def _layups(mesh):
    """Per element of ``mesh.elements`` (in order): the layup ``[(material, thickness, angle), ...]`` of its section."""
    by_id = {}
    for sec in mesh.numad_mesh_data["sections"]:
        for el in mesh.element_sets[sec["elementSet"]].elements:
            by_id.setdefault(el.id, sec["layup"])
    return [by_id[e.id] for e in mesh.elements]


# ---------------------------------------------------------------------------------------------------------------
# plate: shear and tension + shear
# ---------------------------------------------------------------------------------------------------------------
PLATE_E, PLATE_NU, PLATE_H, PLATE_L = 210e9, 0.3, 0.01, 1.0
PLATE_TAU = 1.0e6  # Pa, the shear stress of the prescribed field (the load factor scales it)


def galerkin_lambda(n_t: float, n_s: float, a: float = PLATE_L, b: float = PLATE_L, terms: int = 16) -> float:
    """Smallest positive load factor of a simply supported Kirchhoff plate under the proportional membrane resultants ``N_x = lambda n_t``, ``N_xy = lambda n_s`` (N/m, tension positive),
    by the Galerkin double-sine series ``w = sum A_mn sin(m pi x / a) sin(n pi y / b)`` (``(K + lambda G) A = 0``; nothing of the FE enters)."""
    from scipy.linalg import eig

    d = PLATE_E * PLATE_H**3 / (12.0 * (1.0 - PLATE_NU**2))
    idx = np.arange(1, terms + 1)
    # integrals computed by Gauss-Legendre quadrature (exact for these trigonometric products at this order), one dimension at a time
    xg, wg = np.polynomial.legendre.leggauss(4 * terms)

    def integrals(length: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        x = 0.5 * length * (xg + 1.0)
        w = 0.5 * length * wg
        s = np.sin(np.outer(idx, x) * np.pi / length)
        ds = np.cos(np.outer(idx, x) * np.pi / length) * (idx[:, None] * np.pi / length)
        return (s * w) @ s.T, (ds * w) @ s.T, (ds * w) @ ds.T  # int s s, int s' s, int s' s'

    s_x, b_x, c_x = integrals(a)
    s_y, b_y, c_y = integrals(b)
    kx, ky = idx * np.pi / a, idx * np.pi / b
    bend = d * np.diag(((kx[:, None] ** 2 + ky[None, :] ** 2) ** 2 * (a * b / 4.0)).ravel())
    geo = n_t * np.kron(c_x, s_y) + n_s * (np.kron(b_x, b_y.T) + np.kron(b_x.T, b_y))
    lam = eig(bend, -geo, right=False)
    lam = lam[np.isfinite(lam) & (np.abs(lam.imag) < 1e-9 * np.abs(lam.real).clip(1e-30))].real
    return float(lam[lam > 0].min())


def mitc4_lambda(nx: int, ny: int, voigt: list[float]) -> float:
    """Smallest positive load factor of the MITC4 plate (the anchor test's model: hard simple support, drilling and rigid modes removed) under the prescribed element stress ``voigt`` [Pa] =
    ``[sxx, syy, sxy]`` through the production ``assemble_geometric_k`` path; ``N = lambda sigma h``."""
    from scipy.sparse.linalg import LinearOperator, eigs, splu

    from tests.validation.element import test_plate_buckling_analytic as P

    mesh = P._plate_mesh(nx, ny, PLATE_L, PLATE_L)
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    prop = ShellProperty(material=IsotropicMaterial(name="steel", E=PLATE_E, nu=PLATE_NU, rho=7800.0), thickness=PLATE_H)
    asm = MeshAssembler(mesh=mesh, model={"elements": {"element_family": ElementFamily.SHELL, "properties": {"plate": prop}}})
    dpn, tol = asm.dofs_per_node, 1e-9 * PLATE_L
    fixed = set()
    for node in asm.nodes:
        i = asm.node_id_to_index[node.id]
        x, y, _ = node.coords
        on_x, on_y = abs(x) < tol or abs(x - PLATE_L) < tol, abs(y) < tol or abs(y - PLATE_L) < tol
        dofs = {5} | ({2} if on_x or on_y else set()) | ({3} if on_x else set()) | ({4} if on_y else set()) | ({0} if abs(x) < tol else set()) | ({1} if abs(y) < tol else set())
        fixed.update(i * dpn + d for d in dofs)
    free = np.array(sorted(set(range(asm.dofs_count)) - fixed), dtype=np.int64)
    stress = {el.id: np.array(voigt) for el in asm.elements}
    K = P._to_scipy(asm.assemble_stiffness_matrix())[free][:, free].tocsc()
    G = P._to_scipy(asm.assemble_geometric_stiffness(stress_field=stress))[free][:, free].tocsr()
    lu = splu(K)
    # (K + lambda G) phi = 0  <=>  K^-1 (-G) phi = (1 / lambda) phi ; the smallest positive lambda is the largest positive real eigenvalue
    nu = eigs(LinearOperator(K.shape, matvec=lambda v: lu.solve(-(G @ v))), k=6, which="LR", tol=1e-10, v0=np.random.default_rng(0).normal(size=len(free)), return_eigenvectors=False)
    return float(1.0 / nu.real[nu.real > 0].max())


def cmd_plate(a) -> int:
    cases = {"shear": (0.0, PLATE_TAU), "tension_x = 1 x shear": (PLATE_TAU, PLATE_TAU), "tension_x = 4 x shear": (4.0 * PLATE_TAU, PLATE_TAU)}
    d = PLATE_E * PLATE_H**3 / (12.0 * (1.0 - PLATE_NU**2))
    doc = {"plate": {"a": PLATE_L, "b": PLATE_L, "h": PLATE_H, "E": PLATE_E, "nu": PLATE_NU, "D": d}, "cases": {}}
    for name, (sx, tau) in cases.items():
        ref = galerkin_lambda(sx * PLATE_H, tau * PLATE_H)
        ref16, ref24 = galerkin_lambda(sx * PLATE_H, tau * PLATE_H, terms=24), galerkin_lambda(sx * PLATE_H, tau * PLATE_H, terms=32)
        row = {"galerkin_16_24_32_terms": [ref, ref16, ref24], "tau_cr_Pa": ref24 * tau, "k_s": ref24 * tau * PLATE_H * PLATE_L**2 / (np.pi**2 * d), "mitc4": {}}
        for n in (8, 16, 32):
            lam = mitc4_lambda(n, n, [sx, 0.0, tau])
            row["mitc4"][str(n)] = {"lambda": lam, "rel_error": lam / ref24 - 1.0}
            print(name, n, lam, lam / ref24 - 1.0, flush=True)
        doc["cases"][name] = row
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# the web free end
# ---------------------------------------------------------------------------------------------------------------
def edge_wavelength(mode: np.ndarray, lc, mesh, dpn: int, z_end: float) -> dict:
    """Nodes per wavelength of a mode, from the element edges of the zone z_end - 2 .. z_end + 3 m whose two nodes both carry more than 5 % of the largest translation: for a sinusoid sampled with p nodes
    per wavelength a fraction 2 / p of the edges changes the sign of the displacement component normal to the surface, so ``p = 2 / fraction`` (a mesh checkerboard has p = 2).  Edges are split into
    along the span (|edge . span| > 0.7 |edge|) and across; the normal is the element normal of the shell."""
    span = lc.prod._span_dir
    t = mode.reshape(-1, dpn)[:, :3]
    big = np.linalg.norm(t, axis=1) > 0.05 * np.linalg.norm(t, axis=1).max()
    along, across = [], []
    for e in mesh.elements:
        ids = [mesh.node_id_to_index[n] for n in e.node_ids]
        P = lc.Xc[ids]
        zc = float(P.mean(axis=0) @ span)
        if not (z_end - 2.0 <= zc <= z_end + 3.0) or not big[ids].all():
            continue
        nrm = np.cross(P[2] - P[0], P[3] - P[1]) if len(ids) == 4 else np.cross(P[1] - P[0], P[2] - P[0])
        nrm /= np.linalg.norm(nrm)
        un = t[ids] @ nrm
        for k in range(len(ids)):
            d = P[(k + 1) % len(ids)] - P[k]
            (along if abs(d @ span) > 0.7 * np.linalg.norm(d) else across).append(un[k] * un[(k + 1) % len(ids)] < 0)
    out = {}
    for name, flips in (("along_span", along), ("across", across)):
        f = float(np.mean(flips)) if flips else None
        out[name] = {"edges": len(flips), "sign_change_fraction": f, "nodes_per_wavelength": 2.0 / f if f else None}
    return out


def cmd_webwave(a) -> int:
    """Login stage: nodes per wavelength of the modes saved by ``webend`` (``modes/<tag>_floor<f>.npz``) for a result file that predates the metric: rebuilds the mesh of that run and patches the JSON."""
    T33.use_snapshot(a.snap)
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    key = f"{a.tag}_floor{a.floor if a.floor is not None else 'run'}"
    doc = json.loads((T40 / f"webend_{key}.json").read_text())
    case = T40 / "cases" / key / "case" / "solid.yaml"
    if not case.exists():
        raise FileNotFoundError(case)
    mesh, asm, _info = X5F.build_shell_from_run_case(case, X5F.CONE)
    Xc = np.asarray(mesh.coords_array, float)
    lc = T39P.light_case(mesh, asm, Xc, np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float))
    modes = np.load(T40 / "modes" / f"{key}.npz")["modes"]
    for row, mode in zip(doc["modes"], modes, strict=True):
        for stale in ("row_spacing_m", "ring_nodes", "sign_changes_around_the_ring", "nodes_per_wavelength", "rows_in_zone", "sign_changes_along_the_span", "rows_per_wavelength", "z_of_peak_ring"):
            row.pop(stale, None)
        row.update(edge_wavelength(mode, lc, mesh, asm.dofs_per_node, doc["web_end_z_m"]))
    (T40 / f"webend_{key}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def cmd_webend(a) -> int:
    import yaml

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    T33.use_snapshot(a.snap)
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    cfg = yaml.safe_load((a.run / "case/solid.yaml").read_text())
    if a.floor is not None:
        cfg["mesh"]["generator"]["params"]["web_min_thickness"] = a.floor
    case_dir = T40 / "cases" / f"{a.tag}_floor{a.floor if a.floor is not None else 'run'}" / "case"
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "solid.yaml").write_text(yaml.safe_dump(cfg))
    mesh, asm, info = X5F.build_shell_from_run_case(case_dir / "solid.yaml", X5F.CONE)
    dpn, Xc = asm.dofs_per_node, np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    lc = T39P.light_case(mesh, asm, Xc, span)
    stamp(f"{info['describe']} -> shell nodes {info['nodes']}")
    K, Kg, Ksp, _K_eff, free, _ = T39P.operators(asm, mesh)
    A = (K + Ksp).tocsr()
    zn = Xc @ span
    doc = {"tag": a.tag, "floor_m": a.floor, "mesh": info, "web_end_z_m": None, "modes": []}
    modes: list[np.ndarray] = []
    sol = T36M.Solver(asm, A, free)
    doc["negative_pivots_K_plus_K_SP"] = sol.negative_pivots
    del sol
    sol = T36M.Solver(asm, (A + Kg).tocsr(), free)
    doc["negative_pivots_K_eff"] = sol.negative_pivots
    del sol
    web_nodes = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allWebEls"].elements for n in e.node_ids])
    doc["web_end_z_m"] = float(zn[web_nodes].max())
    sub = np.intersect1d(free, (np.flatnonzero(zn >= 105.0)[:, None] * dpn + np.arange(dpn)).ravel())
    from petsc4py import PETSc
    from slepc4py import SLEPc

    Ap, Bp = T39P.to_petsc(((A[sub][:, sub] + A[sub][:, sub].T) * 0.5).tocsr()), T39P.to_petsc(((Kg[sub][:, sub] + Kg[sub][:, sub].T) * 0.5).tocsr())
    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(Bp, Ap)
    eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.SMALLEST_REAL)
    eps.setDimensions(4, 30)
    eps.setTolerances(1e-7, 800)
    ksp = eps.getST().getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("cholesky")
    ksp.getPC().setFactorSolverType("mumps")
    eps.setFromOptions()
    eps.solve()
    vec = Ap.createVecs()[0]
    for i in range(min(eps.getConverged(), 4)):
        nu = eps.getEigenvalue(i).real
        eps.getEigenvector(i, vec)
        full = np.zeros(Xc.shape[0] * dpn)
        full[sub] = vec.getArray()
        t = (full.reshape(-1, dpn)[:, :3] ** 2).sum(axis=1)
        row = {"nu": nu, "lambda": -1.0 / nu if nu < 0 else None, "z_of_largest_node": float(zn[int(np.argmax(t))]), "z_energy_mean": float((t * zn).sum() / t.sum()), "web_nodes_energy_share": float(t[web_nodes].sum() / t.sum())}
        row.update(edge_wavelength(full, lc, mesh, dpn, doc["web_end_z_m"]))
        doc["modes"].append(row)
        modes.append(full)
        stamp(f"mode {i}: lambda {row['lambda']}, z {row['z_of_largest_node']:.2f}, nodes per wavelength along the span {row['along_span']['nodes_per_wavelength']}, across {row['across']['nodes_per_wavelength']}")
    doc["elapsed_s"] = time.time() - t0
    (T40 / "modes").mkdir(exist_ok=True)
    np.savez(T40 / "modes" / f"{a.tag}_floor{a.floor if a.floor is not None else 'run'}.npz", modes=np.array(modes))
    (T40 / f"webend_{a.tag}_floor{a.floor if a.floor is not None else 'run'}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def cmd_yamlweb(a) -> int:
    import yaml

    y = yaml.safe_load(T39P.YAML.read_text())
    st = y["components"]["blade"]["structure"]
    yl = T39P.yaml_layers()
    arc, length = yl["arc"], yl["length"]
    doc = {"z": {}}
    for z in (100.0, 105.0, 108.0, 110.0, 111.0, 112.0, 112.4, 113.0, 114.0, 116.0, 117.0):
        eta = z / length
        row = {}
        for w in st["webs"]:
            layers = [layer for layer in st["layers"] if layer.get("web") == w["name"]]
            th = {layer["name"]: float(np.interp(eta, layer["thickness"]["grid"], layer["thickness"]["values"])) * 1e3 for layer in layers}
            row[w["name"]] = {"arc_start_end": [arc(w["start_nd_arc"], eta), arc(w["end_nd_arc"], eta)], "total_laminate_mm": sum(th.values()), "layers_mm": th}
        arcs = np.linspace(0.0, 1.0, 521)
        h = np.array([sum(t for _, t in T39P.layup_at(yl, eta, x)) for x in arcs]) * 1e3
        row["shell_thickness_mm"] = {"min": float(h.min()), "median": float(np.median(h)), "max": float(h.max()), "fraction_of_arc_below_2mm": float((h < 2.0).mean()), "fraction_of_arc_below_1mm": float((h < 1.0).mean())}
        doc["z"][str(z)] = row
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def load(path: Path) -> dict | None:
    return json.loads(path.read_text()) if path.exists() else None


def cmd_table(a) -> int:
    out = ["# L5 T40: an independent arbiter for T39 (tools/l5tw_t40_arbiter.py table; S5 S6 S10 S15)", ""]
    ccx = {t: load(T40 / f"ccx_{t}.json") for t in ("n20", "n30")}
    ccx = {t: d for t, d in ccx.items() if d}
    out += ["## 1. CalculiX S8R on the same mesh: centrifugal prestress, 7.56 rpm (z 88-100 m, element by element; N in kN/m, span `ss` / chord `cc` / shear `sc`)", ""]
    rows = []
    for t, d in ccx.items():
        for k, v in d["elements"].items():
            rows.append([t.upper(), k, v["n"], *[f"{v[n]['ours_kN_per_m_median']:+.2f} / {v[n]['ccx_kN_per_m_median']:+.2f} ({v[n]['corr']:.3f})" for n in ("N_ss", "N_cc", "N_sc")]])
    out += T33.md(rows, ["mesh", "z bin region", "elements", "N_ss ours / ccx medians (corr)", "N_cc", "N_sc"])
    rows = []
    for t, d in ccx.items():
        for z, v in d["closure"]["ours"].items():
            x = d["closure"]["ccx"][z]
            rows.append([t.upper(), z, f"{v['hand_estimate_MN']:.4f}", f"{v['ratio']:.3f} / {x['ratio']:.3f}", f"{v['cut']['ratio']:.4f} / {x['cut']['ratio']:.4f}", v["cut"]["cut_elements"]])
    for t in ("n40",):
        d = load(T40 / f"closure_{t}.json")
        for z, v in (d["closure"].items() if d else []):
            rows.append([t.upper(), z, f"{v['hand_estimate_MN']:.4f}", f"{v['ratio']:.3f} / -", f"{v['cut']['ratio']:.4f} / -", v["cut"]["cut_elements"]])
    caption = ("Section force / centrifugal pull of the mass outboard of the cut, ours / ccx: slab-centroid estimator of T39 (elements with the centroid within 0.25 m of the cut, N A / 0.5 m) and the cut-force estimator "
               "(the plane meets each cut element in a segment; force = segment length x span . N nu)")
    out += [caption, "", *T33.md(rows, ["mesh", "cut z [m]", "pull [MN]", "slab estimator (T39) ours / ccx", "cut-force estimator ours / ccx", "cut elements"]), ""]
    out += ["## 2. Buckling factors: CalculiX (centrifugal CENTRIF, no spin softening) and ours with A = K only", ""]
    for t, d in ccx.items():
        rows = [[i + 1, f"{m['lambda']:.3f}", f"{m['z_of_largest_node']:.1f}", f"{m['z_energy_mean']:.1f}", f"{m['band_share']:.2f}", f"{m['beyond_110_m_share']:.2f}", f"{m['te_nodes_share']:.2f}"] for i, m in enumerate(d["ccx_buckling"])]
        out += [f"### {t.upper()} CalculiX modes", "", *T33.md(rows, ["mode", "lambda", "z of the largest node [m]", "energy-weighted z", "energy in z 88-100", "energy beyond 110 m", "energy in the TE nodes of the band"])]
        rows = [[k, v["dofs"], " ".join(f"{x:.3f}" for x in v["lambda_cr"][:4])] for k, v in d["ours_buckling_K_only"].items()]
        out += [f"### {t.upper()} ours, K only", "", *T33.md(rows, ["set", "dofs", "lambda_cr first four"])]
    pl = load(T40 / "plate.json")
    if pl:
        out += ["## 3. Closed-form check of the production K_G for in-plane shear and tension + shear (simply supported square steel plate, b / h = 100, MITC4 through `assemble_geometric_k`)", "",
                f"Reference: Galerkin double-sine series of the Kirchhoff plate (16 / 24 / 32 terms); D = {pl['plate']['D']:.1f} N m; k_s = tau_cr h b^2 / (pi^2 D).", ""]
        rows = [[name, " / ".join(f"{x:.4f}" for x in c["galerkin_16_24_32_terms"]), f"{c['tau_cr_Pa'] * 1e-6:.1f}", f"{c['k_s']:.3f}", *[f"{c['mitc4'][n]['lambda']:.2f} ({100 * c['mitc4'][n]['rel_error']:+.2f} %)" for n in ("8", "16", "32")]]
                for name, c in pl["cases"].items()]
        out += T33.md(rows, ["case", "Galerkin lambda (16 / 24 / 32 terms)", "tau_cr [MPa]", "k_s", "MITC4 8 x 8", "16 x 16", "32 x 32"])
    web = {p.stem.removeprefix("webend_"): load(p) for p in sorted(T40.glob("webend_*.json"))}
    if web:
        out += ["## 4. The web free end: lambda_cr of the z >= 105 m block, the mode and its wavelength in units of the web element size", ""]
        rows = []
        for k, d in web.items():
            for i, m in enumerate(d["modes"]):
                w = m.get("along_span")
                f1 = lambda x: "none (one lobe)" if x is None else f"{x:.0f}"  # noqa: E731
                rows.append([k, f"{d['web_end_z_m']:.2f}", d["negative_pivots_K_eff"], i + 1, f"{m['lambda']:.3f}" if m["lambda"] else "-", f"{m['z_of_largest_node']:.2f}", f"{m['web_nodes_energy_share']:.2f}",
                             w["edges"] if w else "-", f1(w["nodes_per_wavelength"]) if w else "-", f1(m["across"]["nodes_per_wavelength"]) if w else "-"])
        out += T33.md(rows, ["mesh_floor", "web end z [m]", "neg. pivots K_eff", "mode", "lambda", "z of max [m]", "energy in web nodes", "edges of the zone carrying > 5 % of the peak", "nodes per wavelength along the span", "across"])
    yw = load(T40 / "yamlweb.json")
    if yw:
        out += ["## 5. The web laminate of the yaml (total of the web layers, mm) and the web arcs", ""]
        rows = [[z, *[f"{v['total_laminate_mm']:.2f} (arcs {v['arc_start_end'][0]:.3f}-{v['arc_start_end'][1]:.3f})" for k, v in row.items() if k != "shell_thickness_mm"],
                  f"{row['shell_thickness_mm']['min']:.2f} / {row['shell_thickness_mm']['median']:.2f} / {row['shell_thickness_mm']['max']:.2f}", f"{row['shell_thickness_mm']['fraction_of_arc_below_2mm']:.3f}"] for z, row in yw["z"].items()]
        out += T33.md(rows, ["z [m]", *[k for k in next(iter(yw["z"].values())) if k != "shell_thickness_mm"], "shell (all arcs) min / median / max [mm]", "arc fraction below 2 mm"])
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("ccx", help="SLURM stage: CalculiX centrifugal prestress and buckling of one mesh")
    c.add_argument("--run", type=Path, required=True)
    c.add_argument("--tag", choices=("n20", "n30"), required=True)
    c.add_argument("--workdir", type=Path, required=True)
    c.add_argument("--ccx-bin", default=os.environ.get("CCX_BIN", CCX_DEFAULT))
    c.add_argument("--threads", type=int, default=8)
    c.add_argument("--nev", type=int, default=NEV, help="number of buckling modes asked of ccx")
    c.add_argument("--reuse", action="store_true", help="read the t40.dat / t40.frd already in the workdir instead of running ccx")
    c.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    c.set_defaults(fn=cmd_ccx)
    q = sub.add_parser("closure", help="SLURM stage: the closure of our prestress with the cut-force estimator")
    q.add_argument("--run", type=Path, required=True)
    q.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    q.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    q.set_defaults(fn=cmd_closure)
    w = sub.add_parser("webend", help="SLURM stage: the web free end with a web_min_thickness floor")
    w.add_argument("--run", type=Path, required=True)
    w.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    w.add_argument("--floor", type=float, default=None)
    w.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    w.set_defaults(fn=cmd_webend)
    q = sub.add_parser("webwave", help="login stage: nodes per wavelength of saved web-end modes")
    q.add_argument("--run", type=Path)
    q.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    q.add_argument("--floor", type=float, default=None)
    q.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    q.set_defaults(fn=cmd_webwave)
    for name, fn in (("plate", cmd_plate), ("yamlweb", cmd_yamlweb), ("table", cmd_table)):
        q = sub.add_parser(name)
        q.add_argument("--out", type=Path, required=True)
        q.set_defaults(fn=fn)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
