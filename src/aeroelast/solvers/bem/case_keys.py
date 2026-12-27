"""The keys of an ``aeroelast-bem-fsi`` fluid case that the code reads, and the check that names every other key (L5 T139).

A key that sits outside the block that reads it, or that no code reads, used to be ignored without a word: three "feedback
off" cases carried ``deformed_twist: false`` at the top level of the yaml, where nothing reads it, and ran with the feedback on
(``odd/tasks/l5-two-way.md`` L322).  The check here changes nothing a case does: it only names such keys, in one WARNING.

``READ_KEYS`` is the single registry: block -> the keys read in it.  It is kept equal to the code by
``tests/bem/test_unread_case_keys.py``, which scans the three files that read the fluid yaml
(``solvers/bem/fsi_participant.py``, ``cli/run_bem_fsi.py``, ``core/mesh/cone.py``) and fails when a key is read without being
registered, or registered without being read.  ``mesh.generator.params`` is handed whole to the mesh generators, each with its
own keys: it is not checked.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Mapping

TOP = ""  # the block name of the top level of the yaml

READ_KEYS: dict[str, frozenset[str]] = {
    TOP: frozenset(
        {
            "bem",
            "blade_file",
            "config_file",
            "coupling_mesh",
            "displacement_data",
            "force_data",
            "mesh",
            "output",
            "participant",
            "velocity_data",
        }
    ),
    "bem": frozenset(
        {
            "air_density",
            "azimuth",
            "cone_structure",
            "default_re",
            "deformed_load_direction",
            "deformed_moment_axis",
            "deformed_precurve",
            "deformed_presweep",
            "deformed_radius",
            "deformed_twist",
            "dynamic_viscosity",
            "hub_height",
            "hub_radius",
            "n_blades",
            "neuralfoil_model",
            "normal_direction",
            "omega",
            "partner_frame",
            "pitch",
            "precone",
            "rotation_axis",
            "shear_exp",
            "span_direction",
            "structural_velocity",
            "tangential_direction",
            "tilt",
            "twist_estimator",
            "twist_feedback_scale",
            "viterna_ar",
            "viterna_confidence_threshold",
            "wall_flow_realisation",
            "wind_speed",
            "yaw",
        }
    ),
    "bem.omega": frozenset({"data", "initial", "mesh", "theta_data", "vertex"}),
    "output": frozenset({"folder", "log_interval", "write_vtu"}),
    "mesh": frozenset({"export_parts", "file", "generator", "output_file", "source"}),
    "mesh.file": frozenset({"format", "path"}),
    "mesh.generator": frozenset({"coupling_node_set", "params", "type"}),
    "mesh.export_parts": frozenset({"enabled", "format", "output_dir"}),
}

# Keys that were read once and are read by nothing today, with what the code does instead.
RETIRED_KEYS: dict[str, str] = {
    "include_pitching_moment": (
        "read at the top level from 2026-09-23 (5234b489) until the merge 26ffe6ee (2026-10-04) dropped it; "
        "the projector always applies the pitching moment Mp when the BEM result carries one"
    ),
}


def block_label(block: str) -> str:
    return block if block else "top level"


def _block(cfg: object, block: str) -> Mapping | None:
    """The mapping at ``block`` (dotted path), ``None`` when absent or not a mapping (left to the code that reads it)."""
    node = cfg
    for part in block.split(".") if block else ():
        if not isinstance(node, Mapping):
            return None
        node = node.get(part)
    return node if isinstance(node, Mapping) else None


def unread_case_keys(cfg: object, blocks: Iterable[str] | None = None) -> dict[str, list[str]]:
    """Block -> sorted keys present in the case that no code reads; blocks with none are absent.  Never raises."""
    unread: dict[str, list[str]] = {}
    for block in READ_KEYS if blocks is None else blocks:
        node = _block(cfg, block)
        if node is None:
            continue
        extra = sorted(str(key) for key in node if key not in READ_KEYS[block])
        if extra:
            unread[block] = extra
    return unread


def unread_messages(unread: Mapping[str, list[str]]) -> list[str]:
    """One sentence per unread key, with the block that DOES read a key of that name when there is one."""
    lines = []
    for block, keys in unread.items():
        for key in keys:
            where = (
                f"`{key}` at top level is not read" if not block else f"`{block}.{key}` is not read"
            )
            readers = [
                f"`{b}.{key}`" if b else f"`{key}` at top level"
                for b, known in READ_KEYS.items()
                if key in known
            ]
            if readers:
                lines.append(f"{where}; the participant reads {' and '.join(readers)}")
            else:
                reason = RETIRED_KEYS.get(key)
                lines.append(
                    f"{where}; no block reads a key of that name"
                    + (f" ({reason})" if reason else "")
                )
    return lines


def warn_unread_case_keys(
    cfg: object, log: logging.Logger, blocks: Iterable[str] | None = None
) -> dict[str, list[str]]:
    """Log ONE warning naming the unread keys of ``cfg`` (nothing when there is none) and return them."""
    unread = unread_case_keys(cfg, blocks)
    if unread:
        log.warning(
            "[BEM-FSI] %d case key(s) that no code reads, IGNORED (the case runs as if they were absent): %s",
            sum(len(keys) for keys in unread.values()),
            " | ".join(unread_messages(unread)),
        )
    return unread
