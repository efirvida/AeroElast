#!/usr/bin/env python3
"""FSI analytic ladder, case 3: build and analyse one two-process (preCICE) run of the torsional-divergence wing.

``setup``   writes a case directory: the box mesh (wing.h5), solid.yaml / fluid.yaml / precice-config.xml from
            ``tools/ladder_case3_cases``, ``case.json`` (every number of the run) and ``static.json`` (the preCICE-free
            reference of the same configuration: production projector + read + feedback, static K solve).
``analyse`` reads a finished case directory and prints/writes ``result.json``: settled twist profile of the two-process run
            against the closed form (measured GJ), the strip-discretised closed form and the static fixed point.

The metric, the reference and the tolerance of every comparison are printed with the number; the tolerances are fixed in
``tests/validation/fsi_analytic/case3_helpers.py`` (``TOLERANCE_*``) and were written before the two-process runs.

Frames: mesh frame, span ``+z``, leading edge ``+x``; ``theta`` is the nose-up twist (rotation about ``+z``), see
``case3_helpers.py``.
"""

import argparse
import json
import logging
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
CASES = REPO / "tools" / "ladder_case3_cases"


def _fill(template: Path, mapping: dict) -> str:
    text = template.read_text()
    for key, value in mapping.items():
        text = text.replace(f"@{key}@", str(value))
    left = re.findall(r"@[A-Z_0-9]+@", text)
    if left:
        raise ValueError(f"{template.name}: unsubstituted markers {sorted(set(left))}")
    return text


def setup(args) -> Path:
    from aeroelast.core.mesh.entities import NodeSet

    from tests.validation.fsi_analytic import case3_helpers as h

    logging.disable(logging.WARNING)
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    ns, nw = args.mesh
    case = h.build_wing(ns, nw)
    structure = h.WingStructure(case)
    gj = h.torsion_rigidity(structure)["gj_slope"]
    centre = h.shear_centre(structure)
    e_nominal = (
        (0.5 - args.ac) * h.CHORD
    )  # AC ahead of the section centre (the double-symmetric box's axis), +x = leading edge
    e = e_nominal - centre["x_sc"]
    div = h.Divergence(gj, h.SPAN, h.CHORD, e, h.LIFT_SLOPE, args.alpha0)
    q_ref = h.Divergence(
        gj, h.SPAN, h.CHORD, abs(e), h.LIFT_SLOPE, args.alpha0
    ).q_divergence  # pi^2 GJ / (4 l^2 |e| c a)
    q = args.ratio * q_ref
    two_way = not args.one_way
    wall_flow = bool(args.wall_flow)

    # the mesh file both processes load (the solid's coupling set is every node: AllNodes)
    mesh = case[1]
    mesh.add_node_set(NodeSet("AllNodes", set(mesh.nodes)))
    mesh.save(str(out / "wing.h5"), format="hdf5")

    v = float(np.sqrt(2.0 * q / h.RHO_AIR))
    n_windows = int(round(args.max_time / args.dt))
    solid = _fill(
        CASES / "solid.yaml.in",
        {
            "WING_MESH": out / "wing.h5",
            "E": h.E,
            "NU": h.NU,
            "RHO": h.RHO,
            "WALL": h.WALL,
            "ZETA": args.zeta,
            "RAMP": args.ramp,
            "KG": str(args.rotor_terms).lower(),
        },
    )
    fluid = _fill(
        CASES / "fluid.yaml.in",
        {
            "WING_MESH": out / "wing.h5",
            "V": repr(v),
            "Q": f"{q:.6g}",
            "DEFORMED_TWIST": str(two_way).lower(),
            "WALL_FLOW": str(wall_flow).lower(),
            "LIFT_SLOPE": repr(h.LIFT_SLOPE),
            "ALPHA0": repr(args.alpha0),
            "CHORD": h.CHORD,
            "SPAN": h.SPAN,
            "N_STRIPS": args.strips,
            "AC": args.ac,
            "WEIGHTS": args.weights,
            "DUMP_EVERY": args.dump_every,
            "E": h.E,
            "NU": h.NU,
            "RHO": h.RHO,
            "WALL": h.WALL,
        },
    )
    precice = _fill(
        CASES / "precice-config.xml.in", {"DT": args.dt, "MAXT": args.max_time, "SPAN": h.SPAN}
    )
    (out / "solid.yaml").write_text(solid)
    (out / "precice-config.xml").write_text(precice)
    (out / "fluid.yaml").write_text(fluid)

    # the preCICE-free reference of the same configuration (production projector, read and feedback; static K solve).
    # T140 (2026-12-27): it reads the estimator the GENERATED case asks for, taken from the fluid.yaml just written (one source: the
    # template, pinned to ring by T136).  Before, this participant was key-less and read the default (flat_cut since T127, b1778715)
    # while the coupled run read the template's ring: with --weights equal the two halves of `analyse` were two estimators.
    import yaml

    estimator = yaml.safe_load(fluid)["bem"].get("twist_estimator")
    if estimator is None:
        raise ValueError(f"{CASES / 'fluid.yaml.in'} carries no bem.twist_estimator: the static reference and the coupled run would each read a default")
    participant = h.wing_participant(
        mesh,
        twist_estimator=estimator,
        q=q,
        alpha0=args.alpha0,
        n_strips=args.strips,
        aerodynamic_center=args.ac,
        deformed_twist=two_way,
        section_weights=args.weights,
        wall_flow=wall_flow,
        output_folder=out / "static_output",
    )
    static = h.static_flow(structure, participant)
    z = h.strip_stations(participant)
    ref = div.theta(z, q) if two_way else div.theta_oneway(z, q)
    disc = div.theta_at(z, q, args.strips, feedback=two_way)
    info = {
        "tag": args.tag,
        "mesh": [ns, nw],
        "nodes": int(structure.coords.shape[0]),
        "n_strips": args.strips,
        "ratio": args.ratio,
        "two_way": two_way,
        "ac": args.ac,
        "e": e,
        "x_sc": centre["x_sc"],
        "gj": gj,
        "gj_over_bredt": gj / h.bredt_gj(),
        "q": q,
        "q_ref": q_ref,
        "v_inf": v,
        "alpha0": args.alpha0,
        "dt": args.dt,
        "max_time": args.max_time,
        "n_windows": n_windows,
        "weights": args.weights,
        "section_weights_mode": participant.section_weights_mode,
        "twist_estimator": estimator,
        "twist_estimator_effective": getattr(participant, "twist_estimator_effective", None),
        "wall_flow": wall_flow,
        "twist_mesh_to_bem": participant._twist_mesh_to_bem,
        "z": z.tolist(),
        "closed_form": ref.tolist(),
        "discrete_strips": disc.tolist(),
        "tip_amplification_closed": div.tip_amplification(q) if e != 0 else None,
    }
    (out / "case.json").write_text(json.dumps(info, indent=1))
    (out / "static.json").write_text(
        json.dumps(
            {
                "twist": static["twist"].tolist(),
                "iterations": static["iterations"],
                "converged": static["converged"],
            },
            indent=1,
        )
    )
    print(
        f"[setup {args.tag}] mesh=({ns},{nw}) strips={args.strips} GJ/Bredt={gj / h.bredt_gj():.5f} x_sc={centre['x_sc']:.2e} "
        f"e={e:+.4f} q/q_ref={args.ratio} q={q:.6g} Pa two_way={two_way} weights={participant.section_weights_mode} twist_estimator={estimator} wall_flow={wall_flow} "
        f"static tip={static['twist'][-1]:.6e} ({static['iterations']} it) closed tip={ref[-1]:.6e}"
    )
    return out


def _read_csv(path: Path) -> dict:
    with open(path) as f:
        header = f.readline().strip().split(",")
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    return {name: data[:, i] for i, name in enumerate(header)}


def iteration_counts(log: Path) -> dict:
    """preCICE iterations per window from the fluid log lines ``coupling iter: window=W iteration=I``."""
    per_window: dict[int, int] = {}
    pattern = re.compile(r"coupling iter: window=(\d+) iteration=(\d+)")
    for line in log.read_text(errors="replace").splitlines():
        m = pattern.search(line)
        if m:
            w, i = int(m.group(1)), int(m.group(2))
            per_window[w] = max(per_window.get(w, 0), i + 1)
    counts = np.array([per_window[w] for w in sorted(per_window)])
    if counts.size == 0:
        return {}
    tail = counts[-100:]
    return {
        "windows": int(counts.size),
        "first_10_mean": float(counts[:10].mean()),
        "first_10_max": int(counts[:10].max()),
        "mean": float(counts.mean()),
        "max": int(counts.max()),
        "last_100_mean": float(tail.mean()),
        "last_100_max": int(tail.max()),
        "windows_at_cap": int(np.sum(counts >= 30)),
    }


def analyse(args) -> dict:
    from tests.validation.fsi_analytic import case3_helpers as h

    run = Path(args.dir).resolve()
    info = json.loads((run / "case.json").read_text())
    static = json.loads((run / "static.json").read_text())
    z = np.array(info["z"])
    closed = np.array(info["closed_form"])
    disc = np.array(info["discrete_strips"])
    static_twist = np.array(static["twist"])
    sense = info["twist_mesh_to_bem"]

    folder = run / "bem_fsi_results"
    windows = sorted((d for d in folder.iterdir() if d.is_dir()), key=lambda d: float(d.name))
    last = windows[-1]
    sect = _read_csv(last / "bem_sectional.csv")
    # BEM twist of the last window = reference (0) + sense * omega_z, deg; theta (nose-up) = omega_z
    theta_loop = np.deg2rad(sect["twist[deg]"]) / sense
    report = _read_csv(folder / "bem_report.csv")
    tip_y = report["Tip Disp Y [m]"]
    n = len(tip_y)
    settle = (
        float(abs(tip_y[-1] - tip_y[-101]) / abs(tip_y[-1]))
        if n > 101 and tip_y[-1] != 0.0
        else float("nan")
    )

    result = {
        "tag": info["tag"],
        "last_window": last.name,
        "windows_written": n,
        "settle_tip_y_rel_last_100": settle,
        "tip_y_final": float(tip_y[-1]),
        "iterations": iteration_counts(run / "fluid.log") if (run / "fluid.log").exists() else {},
    }
    tip = z.argmax()

    def rel(a, b):
        return float(a[tip] / b[tip] - 1.0)

    def prof(a, b):
        return float(np.max(np.abs(a - b)) / abs(b[tip]))

    def compare(theta):
        return {
            "tip_theta": float(theta[tip]),
            "closed_tip": float(closed[tip]),
            "tip_vs_closed": rel(theta, closed),
            "profile_vs_closed": prof(theta, closed),
            "tip_vs_discrete": rel(theta, disc),
            "profile_vs_discrete": prof(theta, disc),
            "tip_vs_static": rel(theta, static_twist),
            "profile_vs_static": prof(theta, static_twist),
            "static_tip": float(static_twist[tip]),
        }

    # the production read of the final converged displacement (state dump), the estimator the loop feeds back; with feedback off
    # the BEM twist of bem_sectional.csv is the reference twist, so the dump is the only place the one-way twist exists
    dumps = sorted(folder.glob("state_*.npz"))
    theta_main = theta_loop if info["two_way"] else None
    if dumps:
        import logging as _l

        _l.disable(_l.WARNING)
        from aeroelast.core.mesh.model import MeshModel

        mesh = MeshModel.load(str(run / "wing.h5"), format="hdf5")
        d = np.load(dumps[-1])["displacements"]
        for label, weights in (("production", "production"), ("equal", "equal")):
            p = h.wing_participant(
                mesh,
                q=info["q"],
                alpha0=info["alpha0"],
                n_strips=info["n_strips"],
                aerodynamic_center=info["ac"],
                deformed_twist=False,
                section_weights=weights,
                wall_flow=info["wall_flow"],
                output_folder=run / "reread",
            )
            th = h.read_twist(p, d)
            result[f"reread_{label}"] = {
                **compare(th),
                "weights": p.section_weights_mode,
                "theta": th.tolist(),
            }
            if label == info["weights"]:  # the estimator the run itself fed back
                theta_main = th
        result["dump"] = dumps[-1].name
    if theta_main is None:
        raise SystemExit("one-way run without a state dump: no twist to read")
    result["loop_read"] = compare(theta_main)
    if info["two_way"]:
        result["sectional_csv_last_window"] = compare(theta_loop)
    result["theta_loop"] = theta_main.tolist()
    (run / "result.json").write_text(json.dumps(result, indent=1))
    lr = result["loop_read"]
    print(
        f"[{info['tag']}] last window {last.name} s, settle(tip y, last 100 windows) {settle:.2e}; iterations {result['iterations']}\n"
        f"  tip theta {lr['tip_theta']:.6e} rad | closed {lr['closed_tip']:.6e} ({lr['tip_vs_closed']:+.3%}, profile {lr['profile_vs_closed']:.3%}) "
        f"| discrete {lr['tip_vs_discrete']:+.3%} | static fixed point {lr['static_tip']:.6e} ({lr['tip_vs_static']:+.4%}, profile {lr['profile_vs_static']:.4%})"
    )
    return result


def summary(args) -> None:
    """One table row per finished run: measured, references, tolerance, verdict (tolerances: ``case3_helpers``)."""
    from tests.validation.fsi_analytic import case3_helpers as h

    print(
        "| tag | q/q_ref | e [m] | feedback | weights / load | tip theta (loop read) | closed form | err tip | err profile | band | "
        "static fixed point | dyn vs static (tip / profile) | iterations first10 / steady mean (max) |"
    )
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for d in args.dirs:
        run = Path(d)
        info = json.loads((run / "case.json").read_text())
        res = json.loads((run / "result.json").read_text())
        lr = res["loop_read"]
        behind = info["e"] < 0.0
        band = (
            h.tolerance_two_way(info["ratio"], behind) if info["two_way"] else h.TOLERANCE_ONE_WAY
        )
        verdict = "within" if lr["profile_vs_closed"] <= band else "OUTSIDE"
        dyn = "within" if lr["profile_vs_static"] <= h.TOLERANCE_DYNAMIC_VS_STATIC else "OUTSIDE"
        it = res.get("iterations", {})
        print(
            f"| {info['tag']} | {info['ratio']} | {info['e']:+.3f} | {'two-way' if info['two_way'] else 'one-way'} | "
            f"{info['section_weights_mode']} / {'wall flow' if info['wall_flow'] else 'min-norm'} | {lr['tip_theta']:.5e} | "
            f"{lr['closed_tip']:.5e} | {lr['tip_vs_closed']:+.3%} | {lr['profile_vs_closed']:.3%} | {band:.2%} ({verdict}) | "
            f"{lr['static_tip']:.5e} | {lr['tip_vs_static']:+.4%} / {lr['profile_vs_static']:.4%} ({dyn}, band {h.TOLERANCE_DYNAMIC_VS_STATIC:.1%}) | "
            f"{it.get('first_10_mean', float('nan')):.1f} / {it.get('last_100_mean', float('nan')):.2f} ({it.get('last_100_max', '-')}) |"
        )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("setup")
    s.add_argument("--out", required=True)
    s.add_argument("--tag", required=True)
    s.add_argument(
        "--ratio", type=float, required=True, help="q / q_ref, q_ref = pi^2 GJ / (4 l^2 |e| c a)"
    )
    s.add_argument(
        "--ac",
        type=float,
        default=0.25,
        help="aerodynamic centre, fraction of chord from the leading edge (0.25: e = +0.25 c)",
    )
    s.add_argument("--one-way", action="store_true", help="twist feedback off")
    s.add_argument("--weights", default="production", choices=["production", "equal"])
    s.add_argument("--wall-flow", action="store_true", help="bem.wall_flow_realisation true")
    s.add_argument("--mesh", type=int, nargs=2, default=[160, 8], metavar=("NSPAN", "NWALL"))
    s.add_argument("--strips", type=int, default=20)
    s.add_argument("--alpha0", type=float, default=1.0e-3)
    s.add_argument("--max-time", type=float, default=12.0)
    s.add_argument("--dt", type=float, default=0.01)
    s.add_argument("--zeta", type=float, default=0.7)
    s.add_argument(
        "--rotor-terms",
        action="store_true",
        help="K_G, K_SP and the deformed-coordinate K_G rebuild on (all zero at omega = 0, ~10x slower)",
    )
    s.add_argument("--ramp", type=float, default=2.0)
    s.add_argument("--dump-every", type=int, default=100)
    a = sub.add_parser("analyse")
    a.add_argument("dir")
    t = sub.add_parser("summary")
    t.add_argument("dirs", nargs="+")
    args = parser.parse_args(argv)
    if args.cmd == "setup":
        setup(args)
    elif args.cmd == "summary":
        summary(args)
    else:
        analyse(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
