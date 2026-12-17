"""States and recorder of the CCBlade frame hand-off tests (L5 T42 / T45, S18 S5).

The IEA-15 rated case (10.59 m/s, 7.56 rpm, pitch 0, tilt -6 / precone -4, shear 0, hub 150 m: the arguments of
``cases/l5_oneway_rated/fluid/fluid.yaml``), built through the production engine API in three blade states:

* ``rigid``: ``BEMSolver(blade_aero, **KW).compute(...)``;
* ``deformed_precurve``: the participant's own rebuild (``_compute_deformed_geometry`` ->
  ``_compute_deformed_prebend`` -> ``_rebuild_bem_solver(..., prebend=)``, i.e. ``_compute_forces`` with
  ``bem.deformed_precurve`` on) on a smooth flap + axial displacement field (one node per strip, as the stub of
  ``tests/validation/bem/test_deformed_precurve.py``);
* ``structural_velocity``: the rigid blade with a non-zero ``(v_n, v_t)`` profile, ``compute(structural_velocity=)``.

``python tests/bem/ccblade_frame_handoff_states.py --record`` writes the PRESERVE reference
(``tests/bem/data/ccblade_frame_handoff_reference.json``).  It was recorded once on the code BEFORE the hand-off fix
(commit id inside the file) and is not re-recorded afterwards: the differential tests compare the fixed engine against it.
Bootstrap: ``scripts/aeroenv.sh python tests/bem/ccblade_frame_handoff_states.py --record``.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:  # run as a script
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from aeroelast.models.blade.aerodynamics import load_blade_aero  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402

from tests.support.paths import V2_BLADE_YAML  # noqa: E402

REFERENCE = Path(__file__).resolve().parent / "data" / "ccblade_frame_handoff_reference.json"

V_RATED, RPM_RATED, PITCH = 10.59, 7.56, 0.0
OMEGA_RADS = RPM_RATED * 2.0 * np.pi / 60.0
#: Deck convention (OpenFAST / windIO: negative = upwind), exactly the L5 fluid.yaml values.
KW = {
    "rho": 1.225,
    "mu": 1.81206e-5,
    "precone": -4.0,
    "tilt": -6.0,
    "yaw": 0.0,
    "hub_height": 150.0,
    "shear_exp": 0.0,
}
STATES = ("rigid", "deformed_precurve", "structural_velocity")
#: Azimuths of the per-azimuth records (closed under psi -> -psi) and of the strip means (10 deg grid, also closed).
PSI8 = tuple(float(p) for p in range(0, 360, 45))
PSI36 = tuple(float(p) for p in range(0, 360, 10))
ROOT_Z = -1.0  # clamped root node of the stub, 1 m inside the first strip
TIP_FLAP_M = 17.5  # quadratic flap profile, + downwind: the blade leans downwind at the tip (c_u about -7 deg at 0.96 R)
TIP_AXIAL_M = -0.4  # axial (span) shortening, quadratic: feeds r_def, not the precurve


def rated_blade():
    """The official windIO v2 IEA-15 blade through the production loader (the L5 case's blade)."""
    return load_blade_aero(str(V2_BLADE_YAML))


class _Projector:
    def project(self, bem_result, **kwargs):  # T64: the participant also hands ``strip_lengths``
        return np.zeros((1, 3))


def deformation_field(ba) -> np.ndarray:
    """Nodal displacements of the stub: flap along +y (downwind), shortening along z, one node per strip + the root."""
    n = len(ba.stations)
    z = ba.r - ba.hub_radius
    s = (z / z[-1]) ** 2
    u = np.zeros((n + 1, 3))
    u[:n, 1] = TIP_FLAP_M * s
    u[:n, 2] = TIP_AXIAL_M * s
    return u


def participant(ba):
    """A participant with exactly the state ``_compute_forces`` reads (one node per strip on the reference axis)."""
    n = len(ba.stations)
    z = ba.r - ba.hub_radius
    y0 = np.asarray(ba.prebend, dtype=float)  # mesh y = prebend: windIO x, negative upwind, y positive downwind
    coords = np.vstack([np.column_stack([np.zeros(n), y0, z]), [0.0, 0.0, ROOT_Z]])
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = {
        "wind_speed": V_RATED,
        "omega": OMEGA_RADS,
        "pitch": PITCH,
        "deformed_twist": False,
        "deformed_precurve": True,
        # the recorded states are the flap / structural-velocity / rigid ones, and the stub projector has no edge direction:
        # the edge channel (default true since 2026-12-15) is pinned off here and is tests/validation/bem/test_deformed_presweep.py's subject
        "deformed_presweep": False,
    }
    p._blade_aero = ba
    p._bem_solver_kwargs = dict(KW)
    p._bem_solver = BEMSolver(ba, **KW)
    p._projector = _Projector()
    p._span_dir = np.array([0.0, 0.0, 1.0])
    p._normal_dir = np.array([0.0, 1.0, 0.0])
    p._ref_coords = coords
    p._strip_node_indices = [np.array([k]) for k in range(n)]
    p._strip_ring_indices = [np.array([k]) for k in range(n)]
    p._ref_r = np.asarray(ba.r, dtype=float).copy()
    p._ref_twist = np.asarray(ba.twist, dtype=float).copy()
    p._twist_mesh_to_bem = -1.0
    p._strip_span = z.copy()
    p._root_span = ROOT_Z
    p._current_omega = OMEGA_RADS
    p._azimuth_offset = 0.0
    p._partner_theta = 0.0
    return p


def structural_velocity_profile(ba) -> tuple[np.ndarray, np.ndarray]:
    """``(v_n, v_t)`` [m/s] per station: downwind flap velocity and velocity along the sense of rotation."""
    s = (ba.r - ba.hub_radius) / (ba.r[-1] - ba.hub_radius)
    return 0.5 * s**2, 0.2 * s


class State:
    """One blade state behind one call: ``loads(psi)`` is the production ``BEMResult`` at azimuth ``psi`` [deg]."""

    def __init__(self, name: str, ba=None):
        self.name = name
        self.ba = rated_blade() if ba is None else ba
        self._p = None
        self._sv = None
        if name == "rigid":
            self.solver = BEMSolver(self.ba, **KW)
        elif name == "structural_velocity":
            self.solver = BEMSolver(self.ba, **KW)
            self._sv = structural_velocity_profile(self.ba)
        elif name == "deformed_precurve":
            self._p = participant(self.ba)
            self._u = deformation_field(self.ba)
            r_def, twist_def = self._p._compute_deformed_geometry(self._u)
            pre = self._p._compute_deformed_prebend(self._u)
            self.solver, _ = self._p._rebuild_bem_solver(r_def, twist_def, prebend=pre)
        else:
            raise ValueError(name)

    def loads(self, psi: float):
        if self._p is not None:  # the participant's own path (azimuth from the structure angle)
            self._p._partner_theta = np.radians(psi)
            return self._p._compute_forces(self._u)[1]
        kw = {} if self._sv is None else {"structural_velocity": self._sv}
        return self.solver.compute(V_RATED, RPM_RATED, PITCH, azimuth=psi, **kw)


def blade_thrust(solver, Np, Tp) -> float:
    """One-blade thrust [N] of a per-azimuth load set, CCBlade's own integral."""
    from ccblade import _bem  # pyright: ignore[reportMissingImports]

    rot = solver.rotor
    T, *_ = _bem.thrusttorque(Np, Tp, rot.r, rot.precurve, rot.presweep, rot.precone, rot.Rhub, rot.Rtip, rot.precurveTip, rot.presweepTip)
    return float(T)


def scan(state: State, psi) -> tuple[np.ndarray, np.ndarray, list]:
    """``Np``, ``Tp`` as ``(len(psi), n_strips)`` plus the per-azimuth ``BEMResult`` list."""
    res = [state.loads(p) for p in psi]
    return np.array([r.Np for r in res]), np.array([r.Tp for r in res]), res


def harmonic_1p(psi_deg, x) -> tuple[float, float, float]:
    """``(a0, A, phi_deg)`` of the least-squares ``x = a0 + A cos(psi - phi)``; ``phi`` in (-180, 180]."""
    psi = np.radians(np.asarray(psi_deg, float))
    x = np.asarray(x, float)
    M = np.column_stack([np.ones_like(psi), np.cos(psi), np.sin(psi)])
    a0, a, b = np.linalg.lstsq(M, x, rcond=None)[0]
    return float(a0), float(np.hypot(a, b)), float(np.degrees(np.arctan2(b, a)))


def record() -> dict:
    """The PRESERVE reference of the three states on the engine as it is when this runs."""
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    status = subprocess.run(["git", "status", "--short", "--", "src", "crates"], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    doc: dict = {
        "provenance": {
            "recorded_at_commit": commit,
            "src_and_crates_dirty": status or "clean (git status --short -- src crates is empty)",
            "code": "PRE-FIX engine: precone / tilt / precurve = -prebend handed to CCBlade in the deck (OpenFAST) sign",
            "command": "scripts/aeroenv.sh python tests/bem/ccblade_frame_handoff_states.py --record",
            "case": "IEA-15 rated, 10.59 m/s, 7.56 rpm, pitch 0, tilt -6 / precone -4, shear 0, hub 150 m, windIO v2 blade (tests/IEA15MW/reference/upstream)",
            "psi8_deg": list(PSI8),
            "psi36_deg": list(PSI36),
            "fields": {
                "integrals": "thrust, torque, power of BEMResult (CCBlade evaluate: azimuth mean over its sectors)",
                "strip_mean_{Np,Tp}": "mean over psi36 of the per-azimuth strip loads",
                "psi8_{Np,Tp}[i]": "per-azimuth strip loads at psi8[i]",
                "psi8_blade_thrust": "one-blade thrust of the psi8 loads (ccblade thrusttorque)",
            },
        },
        "states": {},
    }
    for name in STATES:
        st = State(name)
        Np36, Tp36, res36 = scan(st, PSI36)
        first = res36[0]
        Np8, Tp8, _ = scan(st, PSI8)
        doc["states"][name] = {
            "r": np.asarray(first.r).tolist(),
            "thrust": first.thrust,
            "torque": first.torque,
            "power": first.power,
            "strip_mean_Np": Np36.mean(axis=0).tolist(),
            "strip_mean_Tp": Tp36.mean(axis=0).tolist(),
            "psi8_Np": Np8.tolist(),
            "psi8_Tp": Tp8.tolist(),
            "psi8_blade_thrust": [blade_thrust(st.solver, Np8[i], Tp8[i]) for i in range(len(PSI8))],
        }
        # the integrals are azimuth-independent: every call must return the same ones
        assert all(r.thrust == first.thrust and r.torque == first.torque for r in res36)
    return doc


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args != ["--record"]:
        print(__doc__)
        return 2
    if REFERENCE.exists():
        print(f"{REFERENCE} exists: it is the PRE-fix reference (see its provenance) and is not re-recorded on the fixed engine")
        return 2
    doc = record()
    REFERENCE.parent.mkdir(parents=True, exist_ok=True)
    REFERENCE.write_text(json.dumps(doc, indent=0) + "\n")
    print(f"wrote {REFERENCE} ({REFERENCE.stat().st_size} bytes) at {doc['provenance']['recorded_at_commit'][:8]}")
    for name, s in doc["states"].items():
        print(f"{name:20s} T {s['thrust']:.6e}  Q {s['torque']:.6e}  P {s['power']:.6e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
