"""L5 T64 attribution plugin (pytest ``-p l5tw_t64_variant``, ``PYTHONPATH=tools``): swaps ``ForceProjector.integration_lengths`` for a named variant of the integration rule, to split a moved number into its length part and its end-rule part.

``T64_VARIANT`` = ``new`` (the corrected rule, a sanity run), ``old`` (the radial strip widths of ``strip_widths``: the rule before T64), ``length_only`` (the old widths scaled station by station by the ratio of CCBlade's path weight to its radial-trapezoid
weight: the length factor ``ds / dr`` with the OLD mirrored end cells), ``end_only`` (the radial trapezoid with CCBlade's end rule, no ``ds / dr`` factor).  Measurement aid only; nothing in ``src/`` is touched.

Importing the module patches nothing: the swap is made by ``pytest_configure`` (the hook pytest calls on a ``-p`` plugin) and undone by ``pytest_unconfigure``.
"""

import os

import numpy as np

from aeroelast.solvers.bem import force_projection as fpm

VARIANT = "new"  # set from T64_VARIANT by pytest_configure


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
    new = _patched._t64_orig(self, bem_result, strip_lengths)
    if VARIANT == "new":
        return new
    r = np.asarray(bem_result.r, dtype=float)
    radial = fpm.ccblade_strip_lengths(r, np.zeros_like(r), None, self._reference_hub_radius, self._reference_tip_radius)
    return variant_lengths(self.strip_widths(bem_result), new, radial, VARIANT)


def pytest_configure(config):
    """Swap in the variant; idempotent (an already patched method is unwrapped first, so a second call or a reload never double-wraps)."""
    global VARIANT
    VARIANT = os.environ.get("T64_VARIANT", "new")
    current = fpm.ForceProjector.integration_lengths
    _patched._t64_orig = getattr(current, "_t64_orig", current)
    fpm.ForceProjector.integration_lengths = _patched
    print(f"[T64 variant] integration lengths = {VARIANT}")


def pytest_unconfigure(config):
    """Put the original method back, if this plugin's patch is the one in place."""
    current = fpm.ForceProjector.integration_lengths
    if hasattr(current, "_t64_orig"):
        fpm.ForceProjector.integration_lengths = current._t64_orig
