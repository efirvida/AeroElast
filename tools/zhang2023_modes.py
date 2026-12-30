"""Parked frequencies of the IEA 15 MW blade without its unidirectional edge reinforcement, against Zhang et al. (2023).

    scripts/aeroenv.sh python tools/zhang2023_modes.py base|foam|void N      (N: elements along the chord)
"""
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]


def variant_yaml(kind: str) -> Path:
    import yaml
    from tests.support.v2_blade import DEFAULT_YAML

    if kind == "base":
        return Path(DEFAULT_YAML)
    data = yaml.safe_load(Path(DEFAULT_YAML).read_text())
    blade = data["components"]["blade"]
    layers = (blade.get("structure") or blade.get("internal_structure_2d_fem"))["layers"]
    changed = [layer for layer in layers if layer["material"] == "glass_uni"]
    assert len(changed) == 3, [layer["name"] for layer in changed]
    if kind == "void":
        foam = next(m for m in data["materials"] if m["name"] == "medium_density_foam")
        data["materials"].append({**foam, "name": "void", "E": 1.0e4, "G": 1.0e4 / 2.64, "rho": 1.0})
    for layer in changed:
        layer["material"] = {"foam": "medium_density_foam", "void": "void"}[kind]
    out = Path(os.environ["SCRATCH"]) / "tmp/zhang2023" / f"{kind}.yaml"
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(f".{os.getpid()}")
    tmp.write_text(yaml.safe_dump(data, sort_keys=False))
    tmp.replace(out)
    return out


def main(kind: str, n: float) -> None:
    from run_s4_rotating_modal import assemble_rotating, classify_modes

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    mesh, properties = build_v2_blade(yaml_file=variant_yaml(kind), chord_divisions=n, skin_reference="mid")
    print(mesh_identity(mesh), flush=True)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": properties}}
    freqs, modes, free = assemble_rotating(MeshAssembler(mesh, model), mesh, 0.0, n_modes=12)
    rec = {"variant": kind, "chord_divisions": n, "nodes": mesh.node_count, "hz": [float(f) for f in freqs], "label": [str(x) for x in classify_modes(mesh, modes, free)]}
    (REPO / f"logs/zhang2023/{kind}_n{n:g}.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(rec, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]))
