"""L3 v2 phase 7b, S36(a): the mode table behind the S-4 numbers on the current mesh (read-only, nothing asserted).

Builds the assembly exactly as ``tests/validation/blade/v2/test_v2_iea15mw_s4_rotating_modal.py::_build_assembly`` does
(``build_v2_blade(0.25, skin_reference="mid")``; ``V2_BLADE_CHORD_DIVISIONS`` selects the chord-scaled mesh), prints the mesh identity
and, parked and at 7.56 rpm, the 12 lowest modes with the label ``classify_modes`` gives them, the beam-projected fraction and the
family energies, so a reader sees which modes the 1F / 1E / 2F of the test are and what the classifier left out.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l7b_s4_labels.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT))

from run_s4_rotating_modal import (  # noqa: E402
    assemble_rotating,
    beam_projection,
    classify_modes,
    nodal_translations,
    omega_from_rpm,
)

RPM_RATED = 7.56
N_MODES = 12


def main() -> int:
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    mesh, props = build_v2_blade(0.25, skin_reference="mid")
    print(mesh_identity(mesh), flush=True)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
    asm = MeshAssembler(mesh, model)
    xyz = np.asarray([n.coords for n in mesh.nodes], dtype=np.float64)
    for rpm in (0.0, RPM_RATED):
        freqs, modes, free = assemble_rotating(asm, mesh, omega_from_rpm(rpm), n_modes=N_MODES)
        labels = classify_modes(mesh, modes, free)
        print(f"\n{rpm} rpm: {len(freqs)} modes")
        print("  #   f [Hz]   label    beam frac   family energies")
        seen: dict[str, int] = {}
        for k, (f, lab) in enumerate(zip(freqs, labels, strict=False)):
            u = nodal_translations(modes[k], free, len(xyz), 6)
            frac, energy, _ = beam_projection(xyz, u)
            seen[lab] = seen.get(lab, 0) + 1
            tag = {"flap": {1: "1F", 2: "2F"}, "edge": {1: "1E"}}.get(lab, {}).get(seen[lab], "")
            print(f"  {k + 1:>2} {f:9.5f}  {lab:<8} {frac:8.4f}   "
                  + " ".join(f"{fam} {e:.3g}" for fam, e in energy.items()) + (f"   <- {tag}" if tag else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
