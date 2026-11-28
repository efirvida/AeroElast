"""T62: the one failure outside the allowed surfaces, ``tests/validation/rotor/test_bem_fsi_deformed_geometry.py::
test_frozen_projection_conserves_the_deformed_strip_load``, pins the OLD frame (applied = sum F . n_rotor vs sum Np dr).
This reads the same fixture and prints the applied normal force against the old expectation and the S40 one,
``sum Np dr cos(a_k)`` (``a_k = projector._strip_prebend_cone``).  Read-only; does not edit the test.
"""
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import tests.validation.rotor.test_bem_fsi_deformed_geometry as m  # noqa: E402

raw = m.fsi
raw = getattr(raw, "__wrapped__", None) or getattr(raw, "_get_wrapped_function", lambda: raw)()
fx = raw()
part = fx["participant"]
forces, bem = part._compute_forces(fx["displacements"])
w = m._strip_rule_widths(bem.r)
n0 = part._projector._rotor_normal_dir
a = np.asarray(part._projector._strip_prebend_cone)
applied = float((forces @ n0).sum())
old = float(np.sum(np.asarray(bem.Np, float) * w))
new = float(np.sum(np.asarray(bem.Np, float) * w * np.cos(a)))
print(f"applied {applied:.4f} N; old expectation {old:.4f} ({applied / old - 1:+.4%}); S40 expectation sum Np dr cos(a_k) {new:.4f} ({applied / new - 1:+.3e})")
