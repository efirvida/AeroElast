"""L5 T127 (odd/tasks/l5-two-way.md T127, L281; pre-set logs/l5_twoway/t127/README.md): ``flat_cut`` as the default of ``bem.twist_estimator``.  Evidence only, nothing is solved.

    python tools/l5tw_t127.py compare xml_head xml_after --set A|B --out FILE.json          # M1: per-test outcome and captured output, the junit folders of scripts/slurm/l5_t127.sbatch
    python tools/l5tw_t127.py mesh --n 20 --out DIR; ... reads --n 20 --case ring|cut --mesh DIR --out DIR      # M3 / M4: every read of the participants of the T126 cases with the imported ``aeroelast``
    python tools/l5tw_t127.py equal --n 20 --new DIR --old DIR --out FILE.json          # M3 / M4 gates (np.array_equal)

``mesh`` builds the coupling mesh of ``cases/l5_twoway_rated/t126_ring_n<N>`` once and pickles it: the node order of a freshly built one differs from process to process (README, revision 1).
``reads`` builds on that mesh, from the T126 case files, the participants ``absent`` (the ring case with the key
``bem.twist_estimator`` REMOVED in memory: since the D5 fix of T127 the ring cases carry ``twist_estimator: ring``; a ring case still without the key is accepted too and is then the file byte for byte),
``cut`` (the cut case: explicit ``flat_cut``) and ``ring`` (the ring case with ``twist_estimator: ring``).  The field is the shell displacement of the last output of run cut_n<N> of T126, as stored
(inertial axes at that instant), and its rotation back to the blade frame by the run's own angle: two fields, both real.  Run it with the working tree's ``aeroelast`` and with the
0c821d7f export's; the file says which.
"""

from __future__ import annotations

import argparse
import json
import os
import pickle
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

REPO = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
RUNS = {20: "cut_n20-11800099", 30: "cut_n30-11800097"}


# --- M1 --------------------------------------------------------------------------------------------------------
def _mask(text: str) -> str:
    text = re.sub(r"/scratch/\S+", "<path>", text or "")
    text = re.sub(r"0x[0-9a-f]+", "<addr>", text)
    text = re.sub(r"\.py:\d+", ".py:<line>", text)
    text = re.sub(r"-(0\.0+)(?![0-9])", r"+\1", text)  # the sign of a printed zero
    text = re.sub(r"(?s)-{20,}\s+(WARNING: There (is|was)|By default, for Open MPI).*?-{20,}", "<openmpi>", text)
    text = re.sub(r"\d\d:\d\d:\d\d(,\d+)?", "<clock>", text)
    return re.sub(r"\d+(\.\d+)? ?(s|ms|seconds)\b", "<time>", text)


def cases(path: Path) -> dict:
    out = {}
    for tc in ET.parse(path).getroot().iter("testcase"):
        state, message = "passed", ""
        for tag in ("failure", "error", "skipped"):
            for e in tc.findall(tag):
                state = {"failure": "failed", "error": "error", "skipped": "xfail" if e.get("type") == "pytest.xfail" else "skipped"}[tag]
                message += (e.get("message") or "") + "\n"
        printed = "\n".join(e.text or "" for tag in ("system-out", "system-err") for e in tc.findall(tag))
        out[f"{tc.get('classname')}::{tc.get('name')}"] = {"state": state, "message": _mask(message), "printed": _mask(printed)}
    return out


def compare(a) -> int:
    b, n = ({k: v for x in sorted(folder.glob(f"{a.set}_*.xml")) for k, v in cases(x).items()} for folder in (a.before, a.after))
    count = lambda d: {s: sum(v["state"] == s for v in d.values()) for s in sorted({v["state"] for v in d.values()})}  # noqa: E731
    both = sorted(b.keys() & n.keys())
    moved = [{"test": t, "before": b[t]["state"], "after": n[t]["state"], "message_before": b[t]["message"][:1500], "message_after": n[t]["message"][:1500]} for t in both if b[t]["state"] != n[t]["state"]]
    text = [{"test": t, "state": b[t]["state"], **{f"{k}_{w}": d[t][k][:3000] for k in ("message", "printed") for w, d in (("before", b), ("after", n)) if b[t][k] != n[t][k]}}
            for t in both if b[t]["state"] == n[t]["state"] and (b[t]["message"], b[t]["printed"]) != (n[t]["message"], n[t]["printed"])]
    doc = {"before": count(b), "after": count(n), "common": len(both), "same_outcome": len(both) - len(moved), "outcome_moved": moved, "same_outcome_text_differs": text,
           "only_before": sorted(b.keys() - n.keys()), "only_after": {t: n[t]["state"] for t in sorted(n.keys() - b.keys())}, "red_before": sorted(t for t in b if b[t]["state"] in ("failed", "error")),
           "red_after": sorted(t for t in n if n[t]["state"] in ("failed", "error"))}
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"before": doc["before"], "after": doc["after"], "common": len(both), "same_outcome": doc["same_outcome"], "outcome_moved": [(m["test"], m["before"], m["after"]) for m in moved],
                      "text_differs": [t["test"] for t in text], "only_before": doc["only_before"], "only_after": doc["only_after"]}, indent=1))
    return 0


# --- M3 / M4 ---------------------------------------------------------------------------------------------------
def fields(n: int, ref_coords: np.ndarray) -> dict[str, np.ndarray]:
    """The displacement of the run's last output on the coupling nodes: as stored, and rotated back by the run's angle."""
    import meshio
    from scipy.spatial import cKDTree

    from aeroelast.solvers.bem.fsi_participant import _to_rotating

    folder = Path(os.environ["SCRATCH"]) / "l5_twoway/t126" / RUNS[n] / "results/60"
    m = meshio.read(folder / "fields.vtu")
    u = np.asarray(m.point_data["U"], float)
    dist, idx = cKDTree(np.asarray(m.points, float) - u).query(ref_coords)
    print(f"field {folder}: {len(u)} shell nodes, coupling nodes matched within {dist.max():.2e} m")
    if dist.max() > 1e-4 or len(np.unique(idx)) != len(ref_coords):
        raise RuntimeError("the coupling mesh is not a vertex subset of the run's mesh")
    stored = u[idx]
    return {"stored": stored, "unrotated": _to_rotating(stored, [0.0, 1.0, 0.0], float(np.load(folder / "state.npz")["theta"]))}


def mesh(a) -> int:
    import yaml

    from aeroelast.cli.run_bem_fsi import _build_mesh

    sys.setrecursionlimit(100000)
    path, cut = (REPO / f"cases/l5_twoway_rated/t126_{c}_n{a.n}/fluid.yaml" for c in ("ring", "cut"))
    if yaml.safe_load(path.read_text())["mesh"] != yaml.safe_load(cut.read_text())["mesh"]:
        raise RuntimeError("the two case files do not ask for the same mesh")
    cmesh, viz, _ = _build_mesh(yaml.safe_load(path.read_text()), path)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / f"mesh_n{a.n}.pkl").write_bytes(pickle.dumps((cmesh, viz)))
    print("wrote", len(cmesh.nodes), "coupling nodes,", len(viz.nodes), "shell nodes")
    return 0


def reads(a) -> int:
    import yaml

    import aeroelast
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    sys.setrecursionlimit(100000)

    out: dict = {"aeroelast": str(Path(aeroelast.__file__).resolve())}
    path = REPO / f"cases/l5_twoway_rated/t126_{a.case}_n{a.n}/fluid.yaml"
    base = yaml.safe_load(path.read_text())
    if base["bem"].get("twist_estimator") not in {"ring": (None, "ring"), "cut": ("flat_cut",)}[a.case]:
        raise RuntimeError("the T126 cases are not what the pre-set says")
    if a.case == "ring":  # "absent" is built from the ring case without the key, whether or not the file carries it
        base = {**base, "bem": {k: v for k, v in base["bem"].items() if k != "twist_estimator"}}
    cmesh, viz = pickle.loads((a.mesh / f"mesh_n{a.n}.pkl").read_bytes())  # written by ``mesh`` of this tool
    u = None
    for name, key in {"ring": (("absent", {}), ("ring", {"twist_estimator": "ring"})), "cut": (("cut", {}),)}[a.case]:
        p = build_from_config(cmesh, {**base, "bem": {**base["bem"], **key}}, viz_mesh=viz, element_properties=None)
        u = fields(a.n, p._ref_coords) if u is None else u
        out[f"{name}.effective"] = getattr(p, "twist_estimator_effective", "(before T127)")
        out[f"{name}.fallback"] = np.array(p.flat_cut_fallback_strips, dtype=int)
        out[f"{name}.ref_coords"] = p._ref_coords
        ops = p._strip_cut_operators
        for k, op in enumerate(ops or []):
            if op is not None:
                out[f"{name}.nodes.{k}"], out[f"{name}.gains.{k}"] = op
        for tag, disp in u.items():
            table = p._section_kinematics_table(disp)
            out[f"{name}.read.{tag}"] = np.array([np.nan if (w := p._strip_rotation(disp, k, table)) is None else w for k in range(len(p._ref_r))])
            out[f"{name}.r_def.{tag}"], out[f"{name}.twist_def.{tag}"] = p._compute_deformed_geometry(disp)
        print(f"{name}: effective {out[f'{name}.effective']}, cuts {sum(o is not None for o in ops or [])} of {len(p._ref_r)}, fallback {p.flat_cut_fallback_strips}, "
              f"read at the outer strips [deg] {np.degrees(out[f'{name}.read.unrotated'][[38, 39, 45]]).round(6)}")
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez(a.out / f"{a.case}_n{a.n}.npz", **out)
    print("wrote", a.out, "with", out["aeroelast"])
    return 0


def equal(a) -> int:
    def both(folder: Path) -> dict:
        ring, cut = (np.load(folder / f"{c}_n{a.n}.npz") for c in ("ring", "cut"))
        if str(ring["aeroelast"]) != str(cut["aeroelast"]):
            raise RuntimeError(f"{folder}: the two cases were read with different packages")
        return {**dict(ring), **dict(cut)}

    new, old = both(a.new), both(a.old)
    if str(new["aeroelast"]) == str(old["aeroelast"]):
        raise RuntimeError("both sides come from the same package")

    def pair(x, px, y, py, skip=("effective",)) -> dict:
        kx, ky = ({k[len(p) + 1:] for k in f if k.startswith(p + ".")} - set(skip) for f, p in ((x, px), (y, py)))
        bad = sorted(k for k in kx & ky if not np.array_equal(x[f"{px}.{k}"], y[f"{py}.{k}"], equal_nan=True))
        return {"pass": kx == ky and not bad, "arrays": len(kx & ky), "keys_differ": sorted(kx ^ ky), "not_equal": bad}

    cuts = sum(k.startswith("absent.nodes.") for k in new)
    doc = {"new": str(new["aeroelast"]), "old": str(old["aeroelast"]), "effective_new": {k: str(new[f"{k}.effective"]) for k in ("absent", "cut", "ring")}, "cut_strips": cuts, "fallback": new["absent.fallback"].tolist(),
           "M3 absent(new) == explicit flat_cut(new)": pair(new, "absent", new, "cut"), "explicit flat_cut(new) == explicit flat_cut(old)": pair(new, "cut", old, "cut"),
           "M4 ring(new) == ring(old)": pair(new, "ring", old, "ring"), "M4 ring(new) == absent(old)": pair(new, "ring", old, "absent"),
           "control max |absent(new) - absent(old)| read [deg]": float(np.degrees(np.nanmax(np.abs(new["absent.read.unrotated"] - old["absent.read.unrotated"]))))}
    doc["pass"] = cuts > 0 and doc["effective_new"] == {"absent": "flat_cut", "cut": "flat_cut", "ring": "ring"} and all(v["pass"] for v in doc.values() if isinstance(v, dict) and "pass" in v)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc, indent=1))
    return 0 if doc["pass"] else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compare")
    c.add_argument("before", type=Path)
    c.add_argument("after", type=Path)
    c.add_argument("--set", choices=("A", "B"), required=True)
    m = sub.add_parser("mesh")
    m.add_argument("--n", type=int, choices=(20, 30), required=True)
    r = sub.add_parser("reads")
    r.add_argument("--mesh", type=Path, required=True)
    r.add_argument("--n", type=int, choices=(20, 30), required=True)
    r.add_argument("--case", choices=("ring", "cut"), required=True)
    e = sub.add_parser("equal")
    e.add_argument("--n", type=int, choices=(20, 30), required=True)
    e.add_argument("--new", type=Path, required=True)
    e.add_argument("--old", type=Path, required=True)
    for s in (c, m, r, e):
        s.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"compare": compare, "mesh": mesh, "reads": reads, "equal": equal}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
