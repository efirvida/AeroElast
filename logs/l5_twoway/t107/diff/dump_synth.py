"""Scratch (never committed): nodal loads of the projector on the synthetic prebent blade with the option-off calls, dumped for a bitwise differential HEAD copy vs working tree."""
import dataclasses, hashlib, sys
import numpy as np
sys.path.insert(0, "/scratch/leahk/eduardo.donestevez/fem-shell")
import aeroelast
from aeroelast.core.mesh.cone import cone_directions, cone_mesh
from aeroelast.solvers.bem.force_projection import ForceProjector
from tests.validation.bem.test_force_projection import _make_rectangular_mesh, _make_uniform_bem_result
from tests.validation.bem.test_load_frame_local_tangent import PRECONE_DEG, PREBEND_TIP, SPAN, _prebent_blade
print("IMPORT PROOF", aeroelast.__file__)
out = {}
for tip in (PREBEND_TIP, 0.0):
    blade = _prebent_blade(tip)
    mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
    span, normal = cone_directions(PRECONE_DEG)
    cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
    p = ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)
    n = len(blade.stations)
    for tag, mp in (("Mp", np.full(n, -800.0)), ("noMp", None)):
        bem = dataclasses.replace(_make_uniform_bem_result(blade, 1000.0, 300.0), Mp=mp)
        a = np.asarray(p._strip_prebend_cone, float)
        out[f"{tip}/{tag}/default"] = p.project(bem)
        out[f"{tip}/{tag}/cone_ref"] = p.project(bem, prebend_cone=a.copy())
        out[f"{tip}/{tag}/cone_def"] = p.project(bem, prebend_cone=a + 0.07)
        out[f"{tip}/{tag}/lengths"] = p.project(bem, strip_lengths=np.full(n, 0.4))
np.savez(sys.argv[1], **{k.replace("/", "__"): v for k, v in out.items()})
print({k: hashlib.sha256(v.tobytes()).hexdigest()[:12] for k, v in out.items()})
