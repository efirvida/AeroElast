"""L5 T136 (odd/tasks/l5-two-way.md T136, L319): the ring pin of a STORED run's key-less ``case/fluid.yaml``.

Since T127 (commit b1778715, user decision L281) an absent ``bem.twist_estimator`` means ``flat_cut``.  A coupled run stored before that
commit has no key in its case file and read the ring (the only read there was before T61, the default until T127).  Its case file lives on
scratch and is evidence: it is not edited.  A tool that rebuilds the participant from it on today's tree would therefore read the flat cut,
which the run never read.  This module is the one place where such a tool resolves the absent key to ``ring``, explicitly and out loud.

Rule (``pin_ring``):

* the key is present (``flat_cut``, ``box_skin``, ``ring``): nothing is touched (``KEY``);
* the key is absent: ``bem.twist_estimator = "ring"`` is set in the in-memory dictionary (``PINNED``).  This holds with ``deformed_twist``
  false or absent too (``ring`` with the feedback off is legal in production, ``fsi_participant.twist_estimator_mode``).

Rule (``load_case``), on top of it: a key-less run that carries the participant's own record ``bem_twist_estimator.json`` (written at run
start since T127) was run by code at or after T127 and read that code's default, not the ring by omission: it is left as it ran
(``RECORDED``).  No stored run had such a record when this was written (2026-12-27: the runs of T129 / T131 / T135 carry an explicit key);
the branch exists so that the pin can never rewrite a post-T127 read.

Nothing here is a production default; ``src/`` is not involved.
"""

from __future__ import annotations

import sys
from pathlib import Path

RING = "ring"
RECORD = "bem_twist_estimator.json"
#: what ``pin_ring`` / ``load_case`` did: the key was there; the key was absent and is now ``ring``; key absent but the run carries the record
KEY, PINNED, RECORDED = "key", "pinned", "recorded"


def pin_ring(cfg: dict) -> str:
    """Set ``cfg["bem"]["twist_estimator"] = "ring"`` when the key is absent; never touch a key that is present.  Returns ``KEY`` or ``PINNED``."""
    bem = cfg["bem"]
    if "twist_estimator" in bem:
        return KEY
    bem["twist_estimator"] = RING
    return PINNED


def find_record(run: Path, cfg: dict | None = None) -> Path | None:
    """The participant's ``bem_twist_estimator.json`` of a stored run, or ``None``: looked for in the run, its ``results``, its ``case`` and the case's output folder."""
    run = Path(run)
    folders = [run, run / "results", run / "case"]
    out = ((cfg or {}).get("output") or {}).get("folder")
    for name in ([out] if out else []) + ["bem_fsi_results"]:
        folders += [run / "case" / name, run / name]
    for folder in folders:
        if (folder / RECORD).is_file():
            return (folder / RECORD).resolve()
    return None


def load_case(run: Path) -> tuple[dict, Path]:
    """``(cfg, cfg_path)`` of ``<run>/case/fluid.yaml`` with the relative paths resolved and the absent estimator key pinned to ``ring`` (module docstring)."""
    import yaml

    cfg_path = Path(run) / "case" / "fluid.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    for key in ("config_file", "blade_file"):
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((cfg_path.parent / cfg[key]).resolve())
    said = pin_stored(cfg, run)
    print(f"T136 twist_estimator of {cfg_path}: {said}", file=sys.stderr)
    return cfg, cfg_path


def pin_stored(cfg: dict, run: Path) -> str:
    """Apply the stored-run rule to an already loaded ``cfg`` of ``run``; returns the sentence that says what was done."""
    if "twist_estimator" in cfg["bem"]:
        return f"{KEY}: case file says {cfg['bem']['twist_estimator']!r}, untouched"
    record = find_record(run, cfg)
    if record is not None:
        return f"{RECORDED}: key absent, the run carries {record} (code at or after T127): left as it ran"
    pin_ring(cfg)
    return f"{PINNED}: key absent and no {RECORD} (a run stored before T127, b1778715): read as 'ring', the read it was made with"


def build_participant(run: Path, build):
    """``build(run)`` with the stored-run pin applied to the case dictionary it loads; ``build`` is ``l5tw_t58_axial.build_participant``.

    Call it as ``PIN.build_participant(a.run, T58.build_participant)``: the attribute is then looked up at call time, so a tool that
    replaces ``T58.build_participant`` by a participant it already built (``l5tw_t107_read``, ``l5tw_t130_terms``) keeps its participant
    and nothing is pinned.  The real function loads ``<run>/case/fluid.yaml`` itself and hands the dictionary to
    ``fsi_participant.build_from_config``: for the duration of the call that name is wrapped, the wrapper applies ``pin_stored`` to the
    dictionary (in place, so the returned ``cfg`` shows the key the participant was built with) and calls the original.
    """
    from unittest import mock

    from aeroelast.solvers.bem import fsi_participant as fp

    original = fp.build_from_config

    def pinned(mesh, cfg, *args, **kwargs):
        print(
            f"T136 twist_estimator of {Path(run) / 'case' / 'fluid.yaml'}: {pin_stored(cfg, run)}",
            file=sys.stderr,
        )
        return original(mesh, cfg, *args, **kwargs)

    with mock.patch.object(fp, "build_from_config", pinned):
        return build(run)
