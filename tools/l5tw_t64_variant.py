"""L5 T64 attribution plugin (pytest ``-p l5tw_t64_variant``, ``PYTHONPATH=tools``): swaps ``ForceProjector.integration_lengths`` for a named variant of the integration rule, to split a moved number into its length part and its end-rule part.

``T64_VARIANT`` = ``new`` (the corrected rule, a sanity run), ``old`` (the radial strip widths of ``strip_widths``: the rule before T64), ``length_only`` (the old widths scaled station by station by the ratio of CCBlade's path weight to its radial-trapezoid
weight: the length factor ``ds / dr`` with the OLD mirrored end cells), ``end_only`` (the radial trapezoid with CCBlade's end rule, no ``ds / dr`` factor).  Measurement aid only; nothing in ``src/`` is touched.
"""

import os

import numpy as np

from aeroelast.solvers.bem import force_projection as fpm

VARIANT = os.environ.get("T64_VARIANT", "new")
_ORIG = fpm.ForceProjector.integration_lengths


def variant_lengths(old: np.ndarray, new: np.ndarray, radial: np.ndarray, variant: str) -> np.ndarray:
    """The four rules from the three arrays: ``old`` radial widths, ``new`` CCBlade path weights, ``radial`` CCBlade's trapezoid weights on the radii alone."""
    if variant == "new":
        return new
    if variant == "old":
        return old
    if variant == "length_only":
        return old * new / radial
    if variant == "end_only":
        return radial
    raise ValueError(f"unknown T64_VARIANT {variant!r}")


def _patched(self, bem_result, strip_lengths=None):
    new = _ORIG(self, bem_result, strip_lengths)
    if VARIANT == "new":
        return new
    r = np.asarray(bem_result.r, dtype=float)
    radial = fpm.ccblade_strip_lengths(r, np.zeros_like(r), None, self._reference_hub_radius, self._reference_tip_radius)
    return variant_lengths(self.strip_widths(bem_result), new, radial, VARIANT)


fpm.ForceProjector.integration_lengths = _patched
print(f"[T64 variant] integration lengths = {VARIANT}")
