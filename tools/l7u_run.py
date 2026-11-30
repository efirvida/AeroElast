"""L3 v2 closure S53 b (T77, o1 = P7-8, L91): the ring-at-strip-centre vs deck-station-r twist datum, at the rated production load.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7u_run.py logs/l3v2/p7u77/l7u_N20.json

What P7-8 says (L91): the production section rotation of strip k is read on the physical ring nearest the strip's mesh-datum
centre (``BEMFSIParticipant._find_strip_rings``, ring centroid z ``z_ring_k``) but is assigned, as the BEM twist, to the deck
station radius ``r_k`` (``z_deck_k = r_k - r_0 + z_min``, the datum ``ForceProjector`` puts the strips on); the two datums are
up to 0.6 m apart and the twist profile has a slope, so the strip carries the rotation of a section ``z_deck_k - z_ring_k`` away.
L91's estimate was <= 0.07 deg.  This tool measures it.

Configuration = ``tools/l7a_run.py`` ``base`` unchanged (same ``build_structure``, ``rotating_keff``, ``solve_static``, load
recipe ``l7a_common.mean_load``): official windIO v2 yaml, gmsh chord-scaled N20 AR 1 ``skin_reference: mid`` shell + the L5
coupling mesh of ``cases/l5_oneway_rated/fluid/fluid.yaml``, rated 7.56 rpm K + K_G + K_SP about mesh +y through (0, 0, -3.97),
gravity off, structure without precone, S40 load frame, skin wall-length ring weights; both realisations (min-norm = production
default, wall-flow = the generator's property map).  Nothing in ``src/`` is touched; it is read-only on the participant.

Per realisation, the twist of strip k (mesh sense, rad, about global +z) is

* ``ring``: the production read, ``_section_rotation`` on the strip's ring (what L5 feeds the BEM);
* ``interp`` (primary, declared before the run): the ring reads interpolated linearly in z AT the deck station,
  ``theta(z_deck_k)`` from the pairs ``(z_ring_j, theta_j)`` over every strip with a read (clamped at the ends, counted);
* ``slope`` (cross-check without ring-to-ring roughness): ``theta_ring_k + theta'_k (z_deck_k - z_ring_k)`` with ``theta'_k`` the
  least-squares slope of the 5 nearest ring reads.

each turned into a BEM twist with the production sense and fed to the production BEM solver on the production geometry
(53 stations, windIO polars, tilt -6, precone -4) in the two feedback cases of ``l7a_run`` ('deformed': r_def and twist,
'twist_only': reference r, twist), with the rigid evaluation as the datum.  Reported: the per-strip datum offset and the twist
shift (deg, against the 0.07 deg of L91), thrust / torque / power relative to rigid for each read, their differences in pp, and the
tip twist (last strip, mesh sense and BEM sense).
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_run as R  # noqa: E402  (forces V2_BLADE_CHORD_DIVISIONS=20, V2_BLADE_MESHER=gmsh at import)

c = R.c
bp = c.bp
tp = R.tp
REPO = c.REPO
WINDOW = 5
L91_BOUND_DEG = 0.07
QUANTITIES = ("thrust", "torque", "power")
FEEDBACKS = ("deformed", "twist_only")


def reads_at_deck(z_ring, theta, z_deck, window=WINDOW):
    """``(interp, shifted, n_clamped)``: the ring reads re-assigned to the deck stations (arrays over strips, rad).

    ``interp``: linear interpolation of the reads at ``z_deck`` (end values held outside the ring range, ``n_clamped``
    counts those strips).  ``shifted``: each strip's own read moved by ``slope * (z_deck - z_ring)``, the slope being the
    least-squares line through the ``window`` nearest reads (NaN where a strip has no read).
    """
    ok = np.isfinite(theta)
    zr, th = z_ring[ok], theta[ok]
    order = np.argsort(zr)
    zr, th = zr[order], th[order]
    interp = np.interp(z_deck, zr, th)
    n_clamped = int(np.sum((z_deck < zr[0]) | (z_deck > zr[-1])))
    shifted = np.full(len(z_ring), np.nan)
    for k in range(len(z_ring)):
        if not np.isfinite(theta[k]):
            continue
        near = np.argsort(np.abs(zr - z_ring[k]))[:window]
        slope = np.polyfit(zr[near], th[near], 1)[0]
        shifted[k] = theta[k] + slope * (z_deck[k] - z_ring[k])
    return interp, shifted, n_clamped


def evaluate(prod, r_def, theta_by_read):
    """BEM thrust/torque/power for every read in the two feedback cases, plus the rigid datum."""
    r_ref, tw_ref = prod._ref_r, prod._ref_twist
    out = {"rigid": c.bem_eval(prod, r_ref, tw_ref)}
    for name, theta in theta_by_read.items():
        tw = c.twist_to_bem(prod, theta)
        out[name] = {"deformed": c.bem_eval(prod, r_def, tw), "twist_only": c.bem_eval(prod, r_ref, tw)}
    return out


def analyse(tag, prod, idx, u_full):
    U = np.column_stack([u_full[d::6] for d in range(3)])
    Uc = U[idx]
    c.enable_feedback(prod)
    r_def, tw_def = prod._compute_deformed_geometry(Uc)
    theta_ring = c.production_twist(prod, Uc)
    assert np.max(np.abs(tw_def - c.twist_to_bem(prod, theta_ring))) < 1e-12  # the production read, reproduced

    z_ring = c.ring_z(prod)
    z_min = float(np.min(prod._mesh_span))
    z_deck = np.asarray(prod._ref_r, float) - float(prod._ref_r[0]) + z_min
    z_centre = np.asarray(prod._strip_centres, float)
    theta_interp, theta_slope, n_clamped = reads_at_deck(z_ring, theta_ring, z_deck)
    reads = {"ring": theta_ring, "interp": theta_interp, "slope": theta_slope}
    cases = evaluate(prod, r_def, {k: np.nan_to_num(v) for k, v in reads.items()})
    rigid = cases["rigid"]
    rel = {name: {fb: {q: cases[name][fb][q] / rigid[q] - 1.0 for q in QUANTITIES} for fb in FEEDBACKS} for name in reads}
    d_pp = {name: {fb: {q: 100.0 * (rel[name][fb][q] - rel["ring"][fb][q]) for q in QUANTITIES} for fb in FEEDBACKS}
            for name in ("interp", "slope")}
    dtheta = {name: np.rad2deg(reads[name] - theta_ring) for name in ("interp", "slope")}
    sense = float(prod._twist_mesh_to_bem)
    return {
        "tag": tag,
        "n_strips": int(len(z_ring)),
        "n_no_read": int(np.sum(~np.isfinite(theta_ring))),
        "n_deck_outside_ring_range": n_clamped,
        "twist_sense_mesh_to_bem": sense,
        "z_ring": z_ring.tolist(), "z_deck": z_deck.tolist(), "z_strip_centre": z_centre.tolist(),
        "datum_offset_ring_minus_deck_m": (z_ring - z_deck).tolist(),
        "datum_offset_centre_minus_deck_m": (z_centre - z_deck).tolist(),
        "theta_deg": {k: np.rad2deg(v).tolist() for k, v in reads.items()},
        "dtheta_deg": {k: v.tolist() for k, v in dtheta.items()},
        "cases": cases,
        "cases_rel_to_rigid": rel,
        "delta_vs_ring_pp": d_pp,
        "tip_twist_mesh_deg": {k: float(np.rad2deg(v[-1])) for k, v in reads.items()},
        "tip_twist_bem_deg": {k: float(np.rad2deg(sense * v[-1])) for k, v in reads.items()},
        "max_abs_dtheta_deg": {k: float(np.nanmax(np.abs(v))) for k, v in dtheta.items()},
        "L91_bound_deg": L91_BOUND_DEG,
    }


def main():
    out_path = Path(sys.argv[1])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    import aeroelast

    print(f"aeroelast.__file__ = {aeroelast.__file__}", flush=True)
    mesh, props, asm = R.build_structure("base")
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    stamp(f"shell mesh {ident}")
    cfg, cmesh, viz, ep_avail = c.load_coupling()
    params = cfg["mesh"]["generator"]["params"]
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes, {len(cmesh.elements)} elements; chord_divisions "
          f"{params['chord_divisions']}, skin_reference {params['skin_reference']}, span_aspect {params['span_aspect']}")
    ep_use = c.restrict_props(props, cmesh)
    hub = bp.tp.HUB_RADIUS
    assert abs(hub - float(cfg["bem"]["hub_radius"])) < 1e-9, (hub, cfg["bem"]["hub_radius"])
    omega = bp.OMEGA
    K, free = bp.rotating_keff(asm, mesh, omega, hub)
    stamp("K_eff assembled")
    from run_s5_oneway import solve_static  # noqa: PLC0415

    doc = {"mesh": ident, "n_nodes": int(mesh.node_count), "n_coupling_nodes": len(cmesh.nodes), "rpm": bp.RPM_RATED,
           "hub_radius": hub, "tilt": cfg["bem"]["tilt"], "precone": cfg["bem"]["precone"], "window": WINDOW,
           "revision": tp.revision(REPO), "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"),
           "realisations": {}}
    for tag, ep in (("min_norm", None), ("wall_flow", ep_avail or ep_use)):
        prod = c.make_participant(cfg, cmesh, viz, ep)
        idx = c.coupling_index(prod, mesh)
        f_cpl, _ = c.mean_load(prod)
        f3 = c.to_full(f_cpl, idx, mesh.node_count)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::asm.dofs_per_node] = f3[:, d]
        u = solve_static(asm, K, free, f)
        stamp(f"{tag}: shell solved, F = {f_cpl.sum(0)}")
        doc["realisations"][tag] = analyse(tag, prod, idx, u)
        r = doc["realisations"][tag]
        stamp(f"{tag}: max|dtheta| interp {r['max_abs_dtheta_deg']['interp']:.3f} deg, slope {r['max_abs_dtheta_deg']['slope']:.3f} deg; "
              f"tip twist mesh {r['tip_twist_mesh_deg']['ring']:+.3f} / {r['tip_twist_mesh_deg']['interp']:+.3f} deg")
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
