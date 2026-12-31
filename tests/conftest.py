"""Shared pytest fixtures for the fem-shell test suite."""

import ctypes
import os
import shutil

import pytest

# Directories under tests/ that are NOT pytest test packages (papers,
# external repo clones, data collections).  Without this, pytest recurses
# into them and errors during collection.
#
# NOTE: test_vol_mesh.py is stale against the removed cap_mesh module (same
# category as test_blade_mesh.py) — exclude it on the CLI:
#   --ignore=tests/test_vol_mesh.py
collect_ignore = [
    "IEA15MW/validation papers",
]


# ---------------------------------------------------------------------------
# CalculiX (ccx) executable resolution
# ---------------------------------------------------------------------------
# Legacy HPC path, kept only as a last-resort fallback.  ``CCX_BIN`` and
# ``PATH`` take precedence, so a local install is found first.
_LEGACY_CCX_BIN = "/scratch/leahk/eduardo.donestevez/venv/bin/ccx"


def ccx_bin_or_skip() -> str:
    """Return a usable CalculiX (ccx) executable, or skip the calling test.

    Resolution order:

    1. ``CCX_BIN`` environment variable, when it points at an existing file.
    2. ``ccx`` on ``PATH``.
    3. ``CalculiX`` on ``PATH``.
    4. Legacy HPC fallback ``/scratch/leahk/eduardo.donestevez/venv/bin/ccx``.
    """
    candidates = []
    env_bin = os.environ.get("CCX_BIN")
    if env_bin:
        candidates.append(env_bin)
    candidates.append(shutil.which("ccx"))
    candidates.append(shutil.which("CalculiX"))
    candidates.append(_LEGACY_CCX_BIN)

    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return candidate

    pytest.skip("CalculiX (ccx) not found; set CCX_BIN or install calculix")


def _prepend_ld_library_path(path: str) -> None:
    current = os.environ.get("LD_LIBRARY_PATH", "")
    entries = [entry for entry in current.split(":") if entry]
    if path not in entries:
        os.environ["LD_LIBRARY_PATH"] = f"{path}:{current}" if current else path


def _ensure_shared_lib(lib_name: str, lib_dir: str) -> None:
    try:
        ctypes.CDLL(lib_name, mode=ctypes.RTLD_GLOBAL)
        return
    except OSError:
        _prepend_ld_library_path(lib_dir)

    try:
        ctypes.CDLL(os.path.join(lib_dir, lib_name), mode=ctypes.RTLD_GLOBAL)
    except OSError:
        pass


# ---------------------------------------------------------------------------
# GCC runtime — required by preCICE / _aeroelast on this cluster
# ---------------------------------------------------------------------------
_GCC14_LIB_PATH = "/petrobr/app_sequana/gcc/14.2.0/lib64"
_ensure_shared_lib("libstdc++.so.6", _GCC14_LIB_PATH)

# ---------------------------------------------------------------------------
# Large-deflection beam reference (shell-vs-beam nonlinear validation)
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Environment variables that select the blade mesh
# ---------------------------------------------------------------------------
# Many files under tools/ set these when they are imported. A test that loads such a tool must not change the mesh of the
# test files that run after it: in job 11803747 test_maes_beams.py left the N = 20 mesh on for every test of blade/v2.
_MESH_PREFIXES = ("V2_BLADE_", "W6_")


def _mesh_environment() -> dict[str, str]:
    return {k: v for k, v in os.environ.items() if k.startswith(_MESH_PREFIXES)}


def _restore_mesh_environment(wanted: dict[str, str]) -> None:
    for key in _mesh_environment().keys() - wanted.keys():
        del os.environ[key]
    os.environ.update(wanted)


_MESH_ENV_AT_START = _mesh_environment()


@pytest.hookimpl(trylast=True)  # after tools/tests/conftest.py, which keeps these values for its own tests
def pytest_collection_finish() -> None:
    _restore_mesh_environment(_MESH_ENV_AT_START)


@pytest.fixture(scope="module", autouse=True)
def _mesh_environment_ends_with_the_module():
    """Each test file leaves the mesh variables as it found them."""
    before = _mesh_environment()
    yield
    _restore_mesh_environment(before)


# ---------------------------------------------------------------------------
# Entity id counters
# ---------------------------------------------------------------------------
@pytest.fixture(autouse=True)
def _reset_mesh_entity_id_counters():
    """Start every test with the mesh entity id counters at zero.

    ``Node`` and ``MeshElement`` keep process-global counters and nothing resets
    them, so entity ids drift with the test order.  Anything that equates an id
    with an index -- the CCX writer's connectivity, ``_build_angle_bucket_sets``,
    the FRD parsers, the NSET/ELSET labels -- then silently reads a different
    entity, and the failures are order-dependent, which makes them expensive to
    find.  Four such defects were chased one by one in this suite; resetting here
    removes the family.

    Within a test the counter keeps running, so meshes built by the same test
    still get distinct ids.
    """
    from aeroelast.core.mesh.entities import MeshElement, Node

    Node._id_counter = 0
    MeshElement._id_counter = 0
    yield


# ---------------------------------------------------------------------------
# CalculiX reference values
# ---------------------------------------------------------------------------
def elastica_cantilever_tip_deflection(P, L, b, h, E) -> float:
    """Geometrically nonlinear tip deflection of an end-loaded cantilever.

    Integrates the exact elastica ODE for a cantilever bent by a vertical tip
    load ``P``:

        EI * theta''(s) = -P * cos(theta(s)),   theta(0) = 0,  theta'(L) = 0

    where ``s`` is the arc length from the clamp, ``theta`` is the tangent
    angle from the undeflected axis and ``EI`` is the bending stiffness.  The
    tip deflection is ``integral_0^L sin(theta) ds``.  This is the Bisshopp &
    Drucker (1945) large-deflection beam solution, independent of the shell
    element under test.
    """
    import numpy as np
    from scipy.integrate import solve_bvp

    inertia = b * h**3 / 12.0
    ei = E * inertia

    def ode(s, y):
        return np.vstack([y[1], -(P / ei) * np.cos(y[0])])

    def bc(ya, yb):
        return np.array([ya[0], yb[1]])

    s = np.linspace(0.0, float(L), 4001)
    y0 = np.zeros((2, s.size))
    # Linear-beam initial guess: theta(s) = P (2 L s - s^2) / (2 EI).
    y0[0] = (P / (2.0 * ei)) * (2.0 * L * s - s**2)
    y0[1] = (P / ei) * (L - s)

    sol = solve_bvp(ode, bc, s, y0, tol=1e-10, max_nodes=20000)
    if sol.status != 0:
        raise RuntimeError(f"elastica BVP did not converge: {sol.message}")

    theta = sol.sol(s)[0]
    return float(np.trapezoid(np.sin(theta), s))


# ---------------------------------------------------------------------------
# GLU library — required by gmsh (equivalent to `module load glu`)
# ---------------------------------------------------------------------------
_GLU_LIB_PATH = "/scratch/app/glu/9.0.2_gnu/lib"
_ensure_shared_lib("libGLU.so.1", _GLU_LIB_PATH)

# ---------------------------------------------------------------------------
# Blade YAML fixture
# ---------------------------------------------------------------------------
# The official windIO v2 IEA-15-240-RWT file (upstream copy). The former v1
# candidate list (tests/, examples/, ../simulations) is retired.
_OFFICIAL_BLADE_YAML = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        "IEA15MW",
        "reference",
        "upstream",
        "IEA-15-240-RWT.yaml",
    )
)


def _find_blade_yaml():
    return _OFFICIAL_BLADE_YAML if os.path.isfile(_OFFICIAL_BLADE_YAML) else None


@pytest.fixture(scope="session")
def iea_blade_yaml():
    """Return the path to the official windIO v2 IEA-15-240-RWT.yaml or skip."""
    path = _find_blade_yaml()
    if path is None:
        pytest.skip(f"official IEA-15-240-RWT.yaml not found at {_OFFICIAL_BLADE_YAML}")
    return path
