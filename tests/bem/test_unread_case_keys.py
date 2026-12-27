"""A key of a BEM-FSI fluid case that no code reads is named, not silently ignored (L5 T139).

Three things are held here:

1. the registry ``aeroelast.solvers.bem.case_keys.READ_KEYS`` equals, block by block, the literal keys the code really reads
   (an AST scan of the three files that read the fluid yaml), so a ``cfg.get("<new key>")`` added without registering the key
   fails, and so does a registered key that nothing reads;
2. the pure function ``unread_case_keys`` and the hint it gives when the key name IS read in another block;
3. the participant says it at construction (WARNING), says nothing for a clean case, and changes no number.

Limits of (1), stated: the scan sees literal keys on the config variables named in ``_SOURCES``; a config dict bound to a new
variable name is caught only if the name ends in ``cfg`` / ``config`` (the scan then fails as "unmapped"); a key read through a
computed name is not seen.  ``mesh.generator.params`` is handed to the mesh generators and is not checked (opaque).
"""

from __future__ import annotations

import ast
import logging
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]

# file -> {expression that holds a config dict: block it holds}.  ``None`` = a dict this guard does not check.
_SOURCES: dict[str, dict[str, str | None]] = {
    "src/aeroelast/solvers/bem/fsi_participant.py": {
        "cfg": "",
        "bem_cfg": "bem",
        "bem_config": "bem",
        "self._bem_cfg": "bem",
        "omega_cfg": "bem.omega",
        "output_cfg": "output",
    },
    "src/aeroelast/cli/run_bem_fsi.py": {
        "cfg": "",
        "bem_cfg_": "bem",
        "mesh_cfg": "mesh",
        "file_cfg": "mesh.file",
        "gen_cfg": "mesh.generator",
        "export_parts_cfg": "mesh.export_parts",
    },
    "src/aeroelast/core/mesh/cone.py": {"bem_cfg": "bem"},
}
_OPAQUE = {"mesh.generator.params"}


def _block_of(node: ast.expr, names: dict[str, str | None]) -> str | None:
    """The block the expression holds, ``None`` when it is not a config dict; ``KeyError`` when it looks like one and is unmapped."""
    text = ast.unparse(node)
    if text in names:
        return names[text]
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "get"
        and node.args
    ):
        parent = _block_of(node.func.value, names)  # cfg.get("bem", {}).get(...)
        key = node.args[0]
        if parent is not None and isinstance(key, ast.Constant) and isinstance(key.value, str):
            return f"{parent}.{key.value}".lstrip(".")
        return None
    if text.endswith(("cfg", "config", "cfg_")):
        raise KeyError(text)
    return None


def _scan() -> tuple[dict[str, set[str]], list[str]]:
    read: dict[str, set[str]] = {}
    unmapped: list[str] = []

    def note(holder: ast.expr, key: ast.expr, names: dict, where: str) -> None:
        if not (isinstance(key, ast.Constant) and isinstance(key.value, str)):
            return
        try:
            block = _block_of(holder, names)
        except KeyError as exc:
            unmapped.append(f"{where}: {exc.args[0]}[{key.value!r}]")
            return
        if block is not None and block not in _OPAQUE:
            read.setdefault(block, set()).add(key.value)

    for rel, names in _SOURCES.items():
        tree = ast.parse((REPO / rel).read_text())
        for node in ast.walk(tree):
            where = f"{rel}:{getattr(node, 'lineno', 0)}"
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "get"
                and node.args
            ):
                note(node.func.value, node.args[0], names, where)
            elif isinstance(node, ast.Subscript):
                note(node.value, node.slice, names, where)
            elif (
                isinstance(node, ast.Compare)
                and len(node.ops) == 1
                and isinstance(node.ops[0], (ast.In, ast.NotIn))
            ):
                note(node.comparators[0], node.left, names, where)
    return read, unmapped


def test_registry_equals_the_keys_the_code_reads():
    from aeroelast.solvers.bem.case_keys import READ_KEYS

    read, unmapped = _scan()
    assert not unmapped, (
        f"config dicts under a name this guard does not know (add it to _SOURCES): {unmapped}"
    )
    registered = {block: set(keys) for block, keys in READ_KEYS.items()}
    for block in sorted(set(read) | set(registered)):
        got, reg = read.get(block, set()), registered.get(block, set())
        assert got - reg == set(), (
            f"block {block or 'top level'!r}: read by the code, not registered: {sorted(got - reg)}"
        )
        assert reg - got == set(), (
            f"block {block or 'top level'!r}: registered, read by no code: {sorted(reg - got)}"
        )


def test_scan_catches_an_unregistered_get(monkeypatch):
    """The guard is not vacuous: a read of an unknown key in one of the scanned files is seen."""
    real = Path.read_text

    def fake(self, *a, **k):
        text = real(self, *a, **k)
        if self.name == "cone.py":
            text += '\n\ndef _probe(bem_cfg):\n    return bem_cfg.get("t139_probe_key")\n'
        return text

    monkeypatch.setattr(Path, "read_text", fake)
    read, _ = _scan()
    assert "t139_probe_key" in read["bem"]


def test_include_pitching_moment_is_not_a_read_key():
    from aeroelast.solvers.bem.case_keys import READ_KEYS

    assert all("include_pitching_moment" not in keys for keys in READ_KEYS.values())


# ---------------------------------------------------------------------------------------------------------------------
# 2. the pure function
# ---------------------------------------------------------------------------------------------------------------------

_CLEAN = {
    "participant": "Fluid",
    "config_file": "precice-config.xml",
    "blade_file": "blade.yaml",
    "bem": {
        "wind_speed": 10.59,
        "omega": {"initial": 0.79, "mesh": "GlobalFluidMesh"},
        "deformed_twist": False,
    },
    "mesh": {
        "source": "generator",
        "generator": {"type": "BladeMesh", "params": {"anything": 1, "goes": 2}},
    },
    "output": {"folder": "bem_fsi_results", "log_interval": 10, "write_vtu": False},
}


def _case(**top):
    cfg = {k: (dict(v) if isinstance(v, dict) else v) for k, v in _CLEAN.items()}
    cfg.update(top)
    return cfg


def test_clean_case_has_no_unread_key():
    from aeroelast.solvers.bem.case_keys import unread_case_keys

    assert unread_case_keys(_CLEAN) == {}


def test_top_level_feedback_keys_are_named_with_the_block_that_reads_them():
    """The shape of ``tests/exp_feedback_off/both_off``: the two toggles at the top level, where nothing reads them."""
    from aeroelast.solvers.bem.case_keys import unread_case_keys, unread_messages

    unread = unread_case_keys(_case(deformed_twist=False, deformed_radius=False))
    assert unread == {"": ["deformed_radius", "deformed_twist"]}
    text = " | ".join(unread_messages(unread))
    assert (
        "`deformed_twist` at top level is not read; the participant reads `bem.deformed_twist`"
        in text
    )
    assert (
        "`deformed_radius` at top level is not read; the participant reads `bem.deformed_radius`"
        in text
    )


def test_a_key_no_block_reads_says_so():
    from aeroelast.solvers.bem.case_keys import unread_case_keys, unread_messages

    cfg = _case(include_pitching_moment=False)
    cfg["bem"]["include_pitching_moment"] = True
    cfg["output"]["write_vtk"] = True
    cfg["bem"]["omega"] = {"initial": 0.79, "meshh": "typo"}
    unread = unread_case_keys(cfg)
    assert unread == {
        "": ["include_pitching_moment"],
        "bem": ["include_pitching_moment"],
        "bem.omega": ["meshh"],
        "output": ["write_vtk"],
    }
    lines = unread_messages(unread)
    assert len(lines) == 4
    assert any(
        line.startswith("`bem.include_pitching_moment` is not read") and "no block" in line
        for line in lines
    )
    assert any("pitching moment" in line and "always" in line for line in lines), (
        "the retired key carries its reason"
    )
    assert all("participant reads" not in line for line in lines)


def test_blocks_argument_restricts_the_check():
    from aeroelast.solvers.bem.case_keys import unread_case_keys

    cfg = _case(deformed_twist=False)
    cfg["bem"]["nope"] = 1
    assert unread_case_keys(cfg, blocks=("bem",)) == {"bem": ["nope"]}
    assert unread_case_keys(cfg, blocks=("", "output")) == {"": ["deformed_twist"]}


def test_malformed_blocks_do_not_raise():
    """The check never turns a case that ran into one that does not: a block that is not a mapping is left to the code that reads it."""
    from aeroelast.solvers.bem.case_keys import unread_case_keys

    assert (
        unread_case_keys({"bem": None, "output": 3, "mesh": {"generator": None}, "blade_file": "b"})
        == {}
    )
    assert unread_case_keys(None) == {}


# ---------------------------------------------------------------------------------------------------------------------
# 3. the participant says it, and nothing else changes
# ---------------------------------------------------------------------------------------------------------------------


class _Recorder:
    """Stands for ``BEMFSIParticipant`` in the factory: records what the factory hands over."""

    def __init__(self, **kwargs):
        self.kwargs = kwargs
        self._unread_case_keys = {}


def _factory(monkeypatch, cfg):
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    monkeypatch.setattr(fp, "load_blade_aero", lambda *a, **k: "aero")
    monkeypatch.setattr(fp, "BEMFSIParticipant", _Recorder)
    return fp.build_from_config(None, cfg)


def _warnings(caplog):
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelno == logging.WARNING and "no code reads" in r.getMessage()
    ]


def test_factory_warns_once_and_hands_over_the_same_arguments(monkeypatch, caplog):
    caplog.set_level(logging.INFO)
    clean = _factory(monkeypatch, _case())
    assert _warnings(caplog) == [], "a case with no unread key logs nothing new"
    assert clean._unread_case_keys == {}

    caplog.clear()
    dirty_cfg = _case(deformed_twist=False, include_pitching_moment=False)
    dirty_cfg["output"]["write_vtk"] = True
    dirty = _factory(monkeypatch, dirty_cfg)
    messages = _warnings(caplog)
    assert len(messages) == 1, messages
    assert (
        "`deformed_twist` at top level is not read; the participant reads `bem.deformed_twist`"
        in messages[0]
    )
    assert "`include_pitching_moment` at top level" in messages[0]
    assert "`output.write_vtk`" in messages[0]
    assert dirty._unread_case_keys == {
        "": ["deformed_twist", "include_pitching_moment"],
        "output": ["write_vtk"],
    }
    assert dirty.kwargs == clean.kwargs, (
        "an unread key changes nothing the participant is built with"
    )


def test_constructor_warns_on_the_bem_block_before_anything_else(caplog):
    """A participant built directly (tools, tests) says it too.  ``mesh=None`` stops the constructor right after the check."""
    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    caplog.set_level(logging.INFO)
    with pytest.raises(Exception):  # noqa: B017, PT011 - any failure past the check: there is no mesh
        fp.BEMFSIParticipant(
            mesh=None, blade_aero=None, bem_config={"omega": 0.79, "include_pitching_moment": True}
        )
    messages = _warnings(caplog)
    assert len(messages) == 1, messages
    assert "`bem.include_pitching_moment` is not read" in messages[0]

    caplog.clear()
    with pytest.raises(Exception):  # noqa: B017, PT011
        fp.BEMFSIParticipant(
            mesh=None, blade_aero=None, bem_config={"omega": 0.79, "deformed_twist": False}
        )
    assert _warnings(caplog) == []


def test_run_start_record_is_written_only_when_there_is_something_to_say(tmp_path):
    import json

    fp = pytest.importorskip("aeroelast.solvers.bem.fsi_participant")
    p = object.__new__(fp.BEMFSIParticipant)
    p._output_folder = tmp_path
    p._write_unread_case_keys_record()  # a stub without the attribute: nothing
    p._unread_case_keys = {}
    p._write_unread_case_keys_record()
    assert list(tmp_path.iterdir()) == []
    p._unread_case_keys = {"": ["deformed_twist"]}
    p._write_unread_case_keys_record()
    record = json.loads((tmp_path / "bem_unread_case_keys.json").read_text())
    assert record["unread"] == {"top level": ["deformed_twist"]}
    assert record["messages"] == [
        "`deformed_twist` at top level is not read; the participant reads `bem.deformed_twist`"
    ]


@pytest.mark.parametrize(
    ("rel", "expected"),
    [
        ("tests/exp_feedback_off/twist_off/fluid_yaw_0.yaml", {"": ["deformed_twist"]}),
        ("tests/exp_feedback_off/radius_off/fluid_yaw_0.yaml", {"": ["deformed_radius"]}),
        (
            "tests/exp_feedback_off/both_off/fluid_yaw_0.yaml",
            {"": ["deformed_radius", "deformed_twist"]},
        ),
        ("tests/smoke_fix/mp_off/fluid_yaw_0.yaml", {"": ["include_pitching_moment"]}),
        ("tests/exp_twist_feedback_off/yaw_0/fluid_yaw_0.yaml", {}),
    ],
)
def test_the_known_cases(rel, expected):
    """What the check finds on the tracked cases of L322; ``exp_twist_feedback_off`` carries no unread key (it has no toggle at all)."""
    import yaml

    from aeroelast.solvers.bem.case_keys import unread_case_keys

    assert unread_case_keys(yaml.safe_load((REPO / rel).read_text())) == expected
