"""Shared fixtures for the tool's own tests.

The validation store under `docs/validation` is validated data, not a fixture. A test that
needs the shipped store reads it, or works on a copy (`real_store_copy`); it never writes it.
`store_is_never_written` holds every test in this directory to that rule (#32).
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
REAL_STORE = REPO_ROOT / "docs" / "validation"

# The tools read the IEA-15 OpenFAST deck from IEA15_DECK_DIR; their built-in default is a scratch path that no longer exists
# (15 tests failed or errored for that reason alone, L5 T143). Set at import, before any tool module reads it.
DECK_DIR = (
    REPO_ROOT
    / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
)

# Many tools also set variables when they are imported, which happens while pytest collects this directory. In a run together
# with tests/ those values reached every blade test there, which then ran silently on another mesh (job 11802883). They are
# therefore in force only while a test of this directory runs.
TOOL_PREFIXES = ("V2_BLADE_", "W6_", "IEA15_")


def _tool_environment() -> dict[str, str]:
    return {k: v for k, v in os.environ.items() if k.startswith(TOOL_PREFIXES)}


def _set_tool_environment(wanted: dict[str, str]) -> None:
    for key in _tool_environment().keys() - wanted.keys():
        del os.environ[key]
    os.environ.update(wanted)


_ENV_BEFORE = _tool_environment()
_ENV_TOOLS: dict[str, str] = {}
os.environ.setdefault("IEA15_DECK_DIR", str(DECK_DIR))


def pytest_collection_finish() -> None:
    _ENV_TOOLS.update(_tool_environment())
    _set_tool_environment(_ENV_BEFORE)


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_protocol(item):
    """Module fixtures are set up inside this hook. pytest calls it for every test of the run, so the directory is checked here."""
    if Path(__file__).parent not in item.path.parents:
        yield
        return
    outside = _tool_environment()
    _set_tool_environment({**outside, **_ENV_TOOLS})
    yield
    _set_tool_environment(outside)


def snapshot(root: Path) -> dict[str, bytes]:
    """Every file under `root`, keyed by its relative path, with its bytes."""
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file() and "__pycache__" not in path.parts
    }


def changes(before: dict[str, bytes], after: dict[str, bytes]) -> list[str]:
    """The paths that were added, removed or rewritten with different bytes."""
    lines = [f"added    {path}" for path in sorted(after.keys() - before.keys())]
    lines += [f"removed  {path}" for path in sorted(before.keys() - after.keys())]
    lines += [
        f"modified {path}"
        for path in sorted(before.keys() & after.keys())
        if before[path] != after[path]
    ]
    return lines


def restore(root: Path, before: dict[str, bytes], after: dict[str, bytes]) -> None:
    """Put `root` back to `before`, so a violating test does not leave damage in the tree."""
    for path in after.keys() - before.keys():
        (root / path).unlink()
    for path, data in before.items():
        if after.get(path) != data:
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            (root / path).write_bytes(data)


@pytest.fixture(autouse=True)
def store_is_never_written() -> object:
    """Fail any test that changes the shipped store, and undo the change."""
    before = snapshot(REAL_STORE)
    yield
    after = snapshot(REAL_STORE)
    changed = changes(before, after)
    if changed:
        restore(REAL_STORE, before, after)
        pytest.fail(
            "the test wrote the real store (restored); run against a copy instead:\n  "
            + "\n  ".join(changed),
            pytrace=False,
        )


@pytest.fixture
def real_store_copy(tmp_path: Path) -> Path:
    """A private copy of the shipped store, for commands that write (`coherence`, `--write`)."""
    store = tmp_path / "store"
    shutil.copytree(REAL_STORE, store)
    return store
