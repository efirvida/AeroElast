"""V-02 mesh study: official IEA 15 MW blade, clamped-root shell modal frequencies vs element size.

Same construction as tests/validation/blade/v2/test_v2_iea15mw_v02_natural_frequencies.py: GmshBladeMesh +
build_rust_properties, root fixed, parked (omega = 0 through ``run_s4_rotating_modal.assemble_rotating``), and the modes
**identified by shape** with ``classify_modes``.  Until the L3 v2 closure this tool printed the frequency *nearest the
reference value*, which for 2F was a different mode (1.5539 Hz at es 0.25 against the shape-identified 1.4807 Hz,
odd/tasks/l3-v2-closure.md L26, L39); the "converged 6.33 %" it produced is withdrawn.  Run through scripts/aeroenv.sh on
a compute node; es=0.125 needs ~12 GB.
"""
import sys
from pathlib import Path


REF = {"1F": 0.5585, "1E": 0.6406, "2F": 1.659, "2E": 2.167}
YAML = Path("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")


FAMILIES = {"1F": ("flap", 1), "1E": ("edge", 1), "2F": ("flap", 2), "2E": ("edge", 2)}


def modal(es: float) -> dict:
    """Shape-identified parked family frequencies [Hz] at element size ``es`` (NaN when a family is not found)."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties
    from run_s4_rotating_modal import assemble_rotating, classify_modes

    from v2_blade_mesh import blade_generator

    gen = blade_generator(YAML, es)
    mesh = gen.generate(renumber="rcm")
    props = build_rust_properties(gen.numad_mesh_data)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
    freqs, modes, free = assemble_rotating(MeshAssembler(mesh, model), mesh, 0.0, n_modes=16)
    labels = classify_modes(mesh, modes, free)
    print(f"es={es} f[Hz]=" + " ".join(f"{x:.5f}:{lab}" for x, lab in zip(freqs, labels, strict=False)), flush=True)
    out = {}
    for name, (direction, order) in FAMILIES.items():
        cands = sorted(f for f, lab in zip(freqs, labels, strict=False) if lab == direction)
        out[name] = float(cands[order - 1]) if len(cands) >= order else float("nan")
    return out


if __name__ == "__main__":
    for es in (float(x) for x in sys.argv[1:]):
        fam = modal(es)
        for k, r in REF.items():
            v = fam[k]
            print(f"RESULT es={es} {k} {v:.6f} Hz (identified by shape) vs {r} err {100 * (v - r) / r:+.4f} %", flush=True)
