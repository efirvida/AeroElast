"""BEM aerodynamic solver wrapping CCBlade.

Provides a thin interface between the fem-shell aerodynamic data layer
(``BladeAero``) and the NREL CCBlade BEM solver.
"""

import logging
from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np

from aeroelast.models.blade.aerodynamics import AirfoilAero, BladeAero

#: CCBlade's private wind-component method, as seen from outside the class.
_WIND_COMPONENTS = "_CCBlade__windComponents"

logger = logging.getLogger(__name__)
_UNOBSERVABLE_WARNED = False  # one warning per process (a participant rebuilds the solver every sub-iteration)


@dataclass
class BEMResult:
    """Results from a BEM computation.

    Attributes
    ----------
    r : ndarray
        Radial positions of blade stations (m).
    Np : ndarray
        Normal force per unit length at each station (N/m).
    Tp : ndarray
        Tangential force per unit length at each station (N/m).
    alpha : ndarray
        Angle of attack at each station (deg).
    cl : ndarray
        Lift coefficient at each station.
    cd : ndarray
        Drag coefficient at each station.
    a : ndarray
        Axial induction factor at each station.
    ap : ndarray
        Tangential induction factor at each station.
    thrust : float
        Integrated rotor thrust (N).
    torque : float
        Integrated rotor torque (N*m).
    power : float
        Integrated rotor power (W).
    cm : ndarray or None
        Moment coefficient at each station.
    Mp : ndarray or None
        Pitching moment per unit span at each station (N*m/m),
        about the aerodynamic centre.  Computed from
        ``Cm * q_c * chord`` where ``q_c`` is the dynamic
        pressure per unit span back-calculated from *Np*, *Tp*,
        *Cl*, and *Cd*.
    """

    r: np.ndarray
    Np: np.ndarray
    Tp: np.ndarray
    alpha: np.ndarray
    cl: np.ndarray
    cd: np.ndarray
    a: np.ndarray
    ap: np.ndarray
    thrust: float
    torque: float
    power: float
    # -- extended fields (industrial BEM standard) -------------------------
    cm: np.ndarray | None = None
    Mp: np.ndarray | None = None
    # Normal / tangential force coefficients
    cn: np.ndarray | None = None
    ct: np.ndarray | None = None
    # Relative inflow velocity (m/s) and chord Reynolds number
    W: np.ndarray | None = None
    Re: np.ndarray | None = None
    # Reference geometry per station (from the (possibly deformed) blade_aero)
    chord: np.ndarray | None = None
    twist_deg: np.ndarray | None = None
    # Integrated non-dimensional performance coefficients
    CP: float | None = None
    CT: float | None = None
    CQ: float | None = None
    # Blade root flap bending moment (N*m)
    Mb: float | None = None
    # CCBlade root-search failures (T66): strips whose inflow-angle search raised.  CCBlade loads such a strip at ``phi = 0`` (zeroed with ``NaNs at``
    # printed when that load is NaN, finite otherwise); the loads are NOT changed, these fields only say which strips it happened to.
    # ``failed_strips``: the real-azimuth call (the loads that are projected); ``failed_sector_strips``: the other calls of the same ``compute``
    # (the sector calls of ``evaluate`` feeding ``thrust`` / ``torque`` / ``power``), sorted union; ``n_failed_evaluations``: (call, strip) pairs
    # over all calls (>= the ``NaNs at`` lines CCBlade prints).
    # ``root_search_observable`` False = the hook could not see CCBlade's root search (no module-level ``brentq`` to spy on, or the spy was never called):
    # the three fields are then ``None`` (UNAVAILABLE, not "no failure") and CCBlade's loads are returned as they are.
    failed_strips: tuple[int, ...] | None = ()
    failed_sector_strips: tuple[int, ...] | None = ()
    n_failed_evaluations: int | None = 0
    root_search_observable: bool = True


POLAR_INTERP_MODES = ("linear", "spline", "smoothed")


def _make_table_airfoil_class():
    """Return the CCAirfoil subclass that evaluates the table without smoothing.

    CCBlade's own ``CCAirfoil`` fits ``RectBivariateSpline(..., s=0.1)`` (Cl), ``s=0.001`` (Cd)
    and ``s=0.0001`` (Cm): a *smoothing* spline that does not pass through the table nodes
    (Cl off by 0.007-0.013 outboard on the IEA 15 MW blade, odd/tasks/l4-bem-rigid-closure.md L7).
    """
    from ccblade.ccblade import CCAirfoil  # pyright: ignore[reportMissingImports]
    from scipy.interpolate import RectBivariateSpline

    class _TableAirfoil(CCAirfoil):
        """CCAirfoil whose lookup returns the table exactly at the nodes.

        ``mode="linear"``: piecewise-linear in alpha and in Reynolds number.
        ``mode="spline"``: interpolating (``s=0``) cubic spline in alpha, linear in Reynolds number.
        """

        def __init__(
            self, alpha_deg, Re, cl, cd, cm=(), x=(), y=(), AFName="DEFAULTAF", mode="linear"
        ):
            super().__init__(alpha_deg, Re, cl, cd, cm=cm, x=x, y=y, AFName=AFName)
            self.interp_mode = mode
            # Re-fit through the nodes (CCAirfoil.__init__ has already padded a single Re).
            re_nodes = np.array([1e1, 1e15]) if self.one_Re else np.asarray(Re, dtype=float)
            cl = np.asarray(cl, dtype=float).reshape(len(alpha_deg), -1)
            cd = np.asarray(cd, dtype=float).reshape(len(alpha_deg), -1)
            cm_arr = (
                np.asarray(cm, dtype=float).reshape(len(alpha_deg), -1) if self.use_cm else None
            )
            if self.one_Re:
                cl, cd = np.c_[cl, cl], np.c_[cd, cd]
                cm_arr = np.c_[cm_arr, cm_arr] if cm_arr is not None else None
            self._re_nodes = re_nodes
            self._tables = {"cl": cl, "cd": cd}
            if cm_arr is not None:
                self._tables["cm"] = cm_arr
            if mode == "spline":
                kx = min(len(self.alpha) - 1, 3)
                ky = min(len(re_nodes) - 1, 1)
                self.cl_spline = RectBivariateSpline(self.alpha, re_nodes, cl, kx=kx, ky=ky, s=0.0)
                self.cd_spline = RectBivariateSpline(self.alpha, re_nodes, cd, kx=kx, ky=ky, s=0.0)
                if cm_arr is not None:
                    self.cm_spline = RectBivariateSpline(
                        self.alpha, re_nodes, cm_arr, kx=kx, ky=ky, s=0.0
                    )

        def _linear(self, name, alpha, Re):
            """Bilinear lookup: linear in alpha, linear in Re (clamped to the table)."""
            table = self._tables[name]
            re_nodes = self._re_nodes
            if np.ndim(alpha) == 0 and np.ndim(Re) == 0:
                re = min(max(float(Re), re_nodes[0]), re_nodes[-1])
                j1 = min(max(int(np.searchsorted(re_nodes, re)), 1), len(re_nodes) - 1)
                w = (re - re_nodes[j1 - 1]) / (re_nodes[j1] - re_nodes[j1 - 1])
                v0 = np.interp(float(alpha), self.alpha, table[:, j1 - 1])
                v1 = np.interp(float(alpha), self.alpha, table[:, j1])
                return (1.0 - w) * v0 + w * v1
            alpha = np.asarray(alpha, dtype=float)
            re = np.clip(np.asarray(Re, dtype=float), re_nodes[0], re_nodes[-1])
            j1 = np.clip(np.searchsorted(re_nodes, re), 1, len(re_nodes) - 1)
            w = (re - re_nodes[j1 - 1]) / (re_nodes[j1] - re_nodes[j1 - 1])
            a, j1, w = np.broadcast_arrays(alpha, j1, w)
            out = np.empty(a.shape)
            for k in np.ndindex(a.shape):
                v0 = np.interp(a[k], self.alpha, table[:, j1[k] - 1])
                v1 = np.interp(a[k], self.alpha, table[:, j1[k]])
                out[k] = (1.0 - w[k]) * v0 + w[k] * v1
            return out if out.ndim else float(out)

        def evaluate(self, alpha, Re, return_cm=False):
            if self.interp_mode == "linear":
                cl = self._linear("cl", alpha, Re)
                cd = self._linear("cd", alpha, Re)
                if self.use_cm and return_cm:
                    return cl, cd, self._linear("cm", alpha, Re)
                return cl, cd
            return super().evaluate(alpha, Re, return_cm=return_cm)

    return _TableAirfoil


def _build_ccairfoil(airfoil: AirfoilAero, interp: str = "linear"):
    """Convert an ``AirfoilAero`` to a CCBlade airfoil.

    ``interp`` selects the table lookup: ``"linear"`` / ``"spline"`` pass through the table
    nodes exactly (see :func:`_make_table_airfoil_class`); ``"smoothed"`` is CCBlade's stock
    smoothing spline.
    """
    from ccblade.ccblade import CCAirfoil  # pyright: ignore[reportMissingImports]

    if interp not in POLAR_INTERP_MODES:
        raise ValueError(f"polar_interp must be one of {POLAR_INTERP_MODES}, got {interp!r}")

    polars_sorted = sorted(airfoil.polars, key=lambda p: p.re)
    re_list = [p.re for p in polars_sorted]
    alpha_deg = np.rad2deg(polars_sorted[0].alpha)

    if len(polars_sorted) == 1:
        p = polars_sorted[0]
        cl = p.cl.reshape(-1, 1)
        cd = p.cd.reshape(-1, 1)
        cm = p.cm.reshape(-1, 1)
    else:
        cl = np.column_stack([p.cl for p in polars_sorted])
        cd = np.column_stack([p.cd for p in polars_sorted])
        cm = np.column_stack([p.cm for p in polars_sorted])

    coords = airfoil.coordinates
    x = coords[:, 0] if coords is not None and len(coords) > 0 else []
    y = coords[:, 1] if coords is not None and len(coords) > 0 else []

    if interp == "smoothed":
        return CCAirfoil(alpha_deg, re_list, cl, cd, cm=cm, x=x, y=y, AFName=airfoil.name)
    return _make_table_airfoil_class()(
        alpha_deg, re_list, cl, cd, cm=cm, x=x, y=y, AFName=airfoil.name, mode=interp
    )


class BEMSolver:
    """BEM solver wrapping CCBlade.

    Parameters
    ----------
    blade_aero : BladeAero
        Complete blade aerodynamic definition.
    rho : float
        Air density (kg/m^3).
    mu : float
        Dynamic viscosity (kg/(m*s)).
    precone : float
        Hub precone angle (deg), **deck convention** (OpenFAST ``PreCone``, the case YAML ``bem.precone``):
        negative = blade tip upwind.  CCBlade's own frame has the opposite sign (see below).
    tilt : float
        Shaft tilt angle (deg), **deck convention** (OpenFAST ``ShftTilt``, ``bem.tilt``): negative = rotor
        up for an upwind machine.  CCBlade's own sign is the opposite.
    yaw : float
        Nacelle yaw misalignment angle (deg).  Positive rotates the rotor
        clockwise when viewed from above (i.e. wind comes from the left).
    hub_height : float
        Hub height (m), used for wind shear calculation.
    shear_exp : float
        Wind shear exponent for power-law profile.
    use_prebend : bool
        Pass the blade's out-of-plane prebend (``blade_aero.prebend``, metres,
        negative = upwind: the windIO ``reference_axis.x`` and AeroDyn ``BlCrvAC``
        convention) to CCBlade as ``precurve``.  Default ``True``; it has no effect
        on a blade with zero prebend.  ``False`` runs the blade straight (sensitivity).
        The AeroDyn cant-twist term
        ``pitch*(1/cos(cant) - 1)`` is NOT modelled (not in the AeroDyn theory
        manual; residual in odd/tasks/l4-bem-rigid-closure.md L8).
    use_presweep : bool
        Pass the blade's in-plane sweep (``blade_aero.sweep``, metres, ``+y`` toward the trailing edge, the AeroDyn
        ``BlSwpAC`` sense) to CCBlade as ``presweep`` (``presweepTip`` = the last station), as ``use_prebend`` does
        for the precurve.  Default ``False``: CCBlade then receives no ``presweep`` argument at all, exactly as
        before the option existed, and the engine ignores ``blade_aero.sweep`` (L5 T50).  With ``True`` and an
        all-zero sweep the arguments are the same as with ``False``.  The engine default stays ``False`` (a direct
        caller, the rigid and standalone BEM, is not changed); the coupled participant passes ``True`` unless its
        ``bem.deformed_presweep`` is ``false`` (key default ``true``, user decision 2026-12-15).
    polar_interp : {"spline", "linear", "smoothed"}
        Polar table lookup.  ``"spline"`` (default: interpolating cubic, ``s=0``; AeroDyn's
        ``InterpOrd`` default is 3, cubic spline, as the deck's polar files state) and
        ``"linear"`` return the table exactly at its nodes; ``"smoothed"`` is CCBlade's
        stock smoothing spline (``s=0.1`` on Cl), kept as an option.  On the IEA 15 MW deck
        ``spline`` and ``linear`` agree with each other to 0.001 in thrust/torque error.

    Frame hand-off (L5 T42 / T45)
    -----------------------------
    Every input keeps its documented deck convention (``precone`` / ``tilt`` negative = upwind, ``prebend``
    negative = upwind, as the decks, the windIO yaml and the case YAMLs write them).  CCBlade's own frame has
    ``x`` downwind: ``x_az = -r sin(precone) + precurve cos(precone)`` (``bem.f90:187``), so there ``precone > 0``
    and ``tilt > 0`` mean tip upwind / rotor up (``bem.f90:252``) and ``precurve > 0`` means downwind.  This
    constructor is the single place where the two meet; it hands CCBlade

    ``precone_ccblade = -precone``,  ``tilt_ccblade = -tilt``,  ``precurve_ccblade = +prebend``

    so that the machine CCBlade runs is the machine of the deck (the IEA 15 MW tip sits at ``x_az = -12.43 m``,
    upwind), not its x-mirror.  The old hand-off passed the deck values as they were and ran the mirror: the
    azimuth means of thrust, torque and power and of every strip load are mirror-invariant (3e-16), but the
    per-azimuth load at ``psi`` was the physical load at ``-psi`` (the ``sin(psi)`` part of the tilt 1P
    reversed, 3 % of the local mean outboard) and the sweep term ``-Omega y sin(cone)`` had the wrong sign
    (``logs/l5_twoway/t42/README.md``).  ``yaw`` is unchanged: the mirror leaves it where it is.  The structural
    velocity offsets of :meth:`compute` are along the blade normal (``+Np``) and the sense of rotation (``+Tp``),
    which both frames share, and need no sign change.  ``blade_aero.prebend`` is not modified, and
    ``self.precurve`` is the array CCBlade holds (``= +prebend``), in CCBlade's frame.  ``presweep`` needs no
    conversion either: the blade ``+y`` is toward the trailing edge in CCBlade and in AeroDyn (``BlSwpAC``), and the
    mirror leaves it where it is, so ``presweep_ccblade = +sweep`` (only handed over with ``use_presweep``).
    """

    def __init__(
        self,
        blade_aero: BladeAero,
        rho: float = 1.225,
        mu: float = 1.81206e-5,
        precone: float = 0.0,
        tilt: float = 0.0,
        yaw: float = 0.0,
        hub_height: float = 150.0,
        shear_exp: float = 0.2,
        use_prebend: bool = True,
        polar_interp: str = "spline",
        use_presweep: bool = False,
    ):
        from ccblade.ccblade import CCBlade  # pyright: ignore[reportMissingImports]

        self.blade_aero = blade_aero

        # Build CCAirfoil objects (one per unique airfoil)
        af_cache: dict[str, object] = {}
        for airfoil in blade_aero.airfoils:
            if airfoil.name not in af_cache:
                af_cache[airfoil.name] = _build_ccairfoil(airfoil, polar_interp)

        # Per-station airfoil list
        af_list = [af_cache[s.airfoil.name] for s in blade_aero.stations]

        # Extract arrays — CCBlade expects theta in degrees
        r = blade_aero.r
        chord = blade_aero.chord
        theta_deg = np.rad2deg(blade_aero.twist)

        # Prebend: windIO / AeroDyn sign (negative upwind) is CCBlade's precurve as it is (x downwind there);
        # see "Frame hand-off" in the class docstring.
        self.use_prebend = bool(use_prebend)
        self.polar_interp = polar_interp
        prebend = np.asarray(blade_aero.prebend, dtype=float)
        self.precurve: np.ndarray | None = None
        precurve_kw: dict = {}
        if self.use_prebend and prebend.size == r.size and np.any(np.abs(prebend) > 0.0):
            self.precurve = prebend.copy()
            precurve_kw = {"precurve": self.precurve, "precurveTip": float(self.precurve[-1])}

        # Sweep: only when asked for (the deformed edge channel, L5 T50); otherwise CCBlade gets no presweep argument.
        self.use_presweep = bool(use_presweep)
        sweep = np.asarray(blade_aero.sweep, dtype=float)
        self.presweep: np.ndarray | None = None
        presweep_kw: dict = {}
        if self.use_presweep and sweep.size == r.size and np.any(np.abs(sweep) > 0.0):
            self.presweep = sweep.copy()
            presweep_kw = {"presweep": self.presweep, "presweepTip": float(self.presweep[-1])}

        self.rotor = CCBlade(
            r=r,
            chord=chord,
            theta=theta_deg,
            af=af_list,
            Rhub=blade_aero.hub_radius,
            Rtip=blade_aero.tip_radius,
            B=blade_aero.n_blades,
            rho=rho,
            mu=mu,
            precone=-precone,  # deck sign (negative = upwind) -> CCBlade's own (positive = upwind)
            tilt=-tilt,  # deck sign (negative = rotor up) -> CCBlade's own (positive = rotor up)
            yaw=yaw,
            hubHt=hub_height,
            shearExp=shear_exp,
            **precurve_kw,
            **presweep_kw,
        )

    def polar(self, station: int, alpha, re: float = 1.0e7):
        """Evaluate the (cl, cd, cm) the BEM uses at ``station`` for ``alpha`` (rad)."""
        af = self.rotor.af[station]
        alpha = np.asarray(alpha, dtype=float)
        if getattr(af, "use_cm", False):
            cl, cd, cm = af.evaluate(alpha, re, return_cm=True)
        else:
            cl, cd = af.evaluate(alpha, re)
            cm = np.zeros_like(np.asarray(cl, dtype=float))
        return np.asarray(cl), np.asarray(cd), np.asarray(cm)

    def compute(
        self,
        v_inf: float,
        omega: float,
        pitch: float,
        azimuth: float = 0.0,
        structural_velocity: tuple[np.ndarray, np.ndarray] | None = None,
    ) -> BEMResult:
        """Run BEM analysis, optionally on the inflow relative to a moving blade.

        ``structural_velocity`` is ``(v_n, v_t)``, two arrays of one value per station (m/s): the blade's
        structural velocity along ``+Np`` (flap, downwind) and along ``+Tp`` (the sense of rotation), in
        the rotating frame (the rigid ``Omega r`` is not part of it).  CCBlade's blade-aligned inflow
        becomes ``Vx - v_n`` and ``Vy + v_t`` for this call only, the relative inflow AeroDyn builds as
        ``DisturbedInflow - BladeMotion%TranslationVel`` (``SetInputsForBEMT``).  The same offset is applied
        at every azimuth sector of the integrated loads.  ``None`` (default) leaves the inflow untouched.
        """
        with self._relative_inflow(structural_velocity):
            return self._compute(v_inf, omega, pitch, azimuth)

    @contextmanager
    def _relative_inflow(self, structural_velocity):
        """Install the ``Vx - v_n`` / ``Vy + v_t`` inflow offset on the CCBlade rotor for the block's duration."""
        if structural_velocity is None:
            yield
            return
        n = self.blade_aero.r.size
        try:
            v_n, v_t = (np.asarray(c, dtype=float) for c in structural_velocity)
        except (TypeError, ValueError) as exc:
            raise ValueError("structural_velocity must be a pair (v_n, v_t) of per-station arrays") from exc
        if v_n.shape != (n,) or v_t.shape != (n,):
            raise ValueError(
                f"structural_velocity arrays must have shape ({n},), got {v_n.shape} and {v_t.shape}"
            )
        if not (np.all(np.isfinite(v_n)) and np.all(np.isfinite(v_t))):
            raise ValueError("structural_velocity holds a non-finite value")
        rotor = self.rotor
        # CCBlade offers no inflow hook; its (name-mangled) wind-component method is the one place Vx / Vy
        # are formed for both the distributed and the integrated loads.
        base = getattr(rotor, _WIND_COMPONENTS, None)
        if base is None:
            raise RuntimeError(f"this CCBlade has no {_WIND_COMPONENTS}; structural_velocity is unsupported")

        def relative(Uinf, Omega, azimuth):
            Vx, Vy, *derivatives = base(Uinf, Omega, azimuth)
            return (Vx - v_n, Vy + v_t, *derivatives)

        setattr(rotor, _WIND_COMPONENTS, relative)
        try:
            yield
        finally:
            delattr(rotor, _WIND_COMPONENTS)  # back to the class method

    @contextmanager
    def _watch_root_searches(self, failed: list):
        """Append, for each ``distributedAeroLoads`` call of the block, the tuple of strips whose root search failed (call order).

        CCBlade solves each strip's inflow angle with ``brentq`` and, when it raises ``ValueError``, loads the strip at ``phi = 0`` and says nothing
        (a ``UserWarning`` once per process); when that load is NaN it zeroes the strip and prints ``NaNs at i/n``.  Both kinds are seen here, by
        spying on ``ccblade.ccblade.brentq`` (re-raising what it raised: CCBlade behaves as before).  ``rotor.evaluate`` calls
        ``self.distributedAeroLoads`` for its azimuth sectors, so an instance attribute sees every call; loads and exceptions are CCBlade's own.
        Both hooks are removed on exit.

        Yields a ``dict`` whose ``"observable"`` entry is read AFTER the block: True iff the spy was installed and was called at least once.  A CCBlade
        without the module-level name (nothing to spy on, nothing installed, the name is not re-created) or that does not call it (a rotor always
        searches every strip, so zero calls means the spy is bypassed) leaves ``failed`` empty by blindness, not by absence of failures: the caller
        must report that as unavailable, never as "no failure".

        Not thread-safe: it swaps a module attribute for the duration of the block.  Acceptable here because nothing calls the engine concurrently: the
        BEM participant runs one preCICE coupling loop in one thread (``BEMFSIParticipant.run`` calls ``_compute_forces`` sequentially, one process per
        participant; ``src/aeroelast/solvers/bem`` starts no thread or pool).  A caller that evaluates two ``BEMSolver`` from two threads would see the
        spy of one count the searches of the other; give each its own process.
        """
        import ccblade.ccblade as ccmod  # pyright: ignore[reportMissingImports]

        rotor = self.rotor
        original = type(rotor).distributedAeroLoads
        real_brentq = getattr(ccmod, "brentq", None)
        current: set[int] = set()
        status = {"observable": False, "brentq_calls": 0}

        def spy(f, a, b, args=(), **kwargs):
            status["brentq_calls"] += 1
            try:
                return real_brentq(f, a, b, args=args, **kwargs)
            except ValueError:
                current.add(int(np.argmin(np.abs(np.asarray(rotor.r) - args[0]))))  # args[0] is rotor.r[i]
                raise

        def watched(*args, **kwargs):
            current.clear()
            try:
                return original(rotor, *args, **kwargs)
            finally:
                failed.append(tuple(sorted(current)))

        if real_brentq is not None:
            ccmod.brentq = spy
        rotor.distributedAeroLoads = watched
        try:
            yield status
        finally:
            del rotor.distributedAeroLoads
            if real_brentq is not None:
                ccmod.brentq = real_brentq
            status["observable"] = real_brentq is not None and status["brentq_calls"] > 0

    @staticmethod
    def _warn_unobservable() -> None:
        """One WARNING per process: the failed-strip fields of ``BEMResult`` are unavailable (``None``) because the ``brentq`` spy saw nothing."""
        global _UNOBSERVABLE_WARNED
        if not _UNOBSERVABLE_WARNED:
            _UNOBSERVABLE_WARNED = True
            logger.warning(
                "CCBlade root search not observable: ccblade.ccblade has no module-level brentq, or it was never called during a compute; "
                "BEMResult.failed_strips / failed_sector_strips / n_failed_evaluations are None (unavailable, NOT 'no failure'). Loads are unchanged."
            )

    def _compute(
        self,
        v_inf: float,
        omega: float,
        pitch: float,
        azimuth: float = 0.0,
    ) -> BEMResult:
        """Run BEM analysis at the specified operating conditions.

        Parameters
        ----------
        v_inf : float
            Hub-height wind speed (m/s).
        omega : float
            Rotor rotational speed (RPM).
        pitch : float
            Blade collective pitch (deg, positive feather).
        azimuth : float
            Blade azimuthal position (deg).

        Returns
        -------
        BEMResult
            Distributed and integrated aerodynamic loads.
        """
        # BEM theory is singular at omega=0 (no tangential velocity).
        # Substitute a tiny rotation so the solver converges while keeping
        # the physics essentially unchanged (tip-speed ratio ~ 0).
        _OMEGA_EPS = 1e-3  # RPM
        omega_bem = omega if abs(omega) > _OMEGA_EPS else _OMEGA_EPS

        failed: list[tuple[int, ...]] = []  # strips whose root search failed, per CCBlade call; call 0 is the real-azimuth one (T66)
        with self._watch_root_searches(failed) as watch:
            # Distributed loads at the given azimuth
            loads, _ = self.rotor.distributedAeroLoads(v_inf, omega_bem, pitch, azimuth)

            # Integrated loads (azimuth-averaged)
            outputs, _ = self.rotor.evaluate([v_inf], [omega_bem], [pitch])

            # Integrated coefficients
            try:
                out_coef, _ = self.rotor.evaluate([v_inf], [omega_bem], [pitch], coefficients=True)
                CP = float(out_coef["CP"][0])
                CT = float(out_coef["CT"][0])
                CQ = float(out_coef["CQ"][0])
            except Exception:
                CP = CT = CQ = None

        observable = watch["observable"]
        if not observable:
            self._warn_unobservable()

        # -- Aerodynamic pitching moment per unit span ----------------------
        # Try to get Cm directly from CCBlade output; fall back to polar
        # evaluation at the computed angle of attack.
        Np = loads["Np"]
        Tp = loads["Tp"]
        cl = loads["Cl"]
        cd = loads["Cd"]
        cn = loads.get("Cn")
        ct = loads.get("Ct")
        W = loads.get("W")
        Re = loads.get("Re")

        Mb = float(outputs["Mb"][0]) if "Mb" in outputs else None

        try:
            cm = loads["Cm"]
        except (KeyError, TypeError):
            alpha_rad = np.deg2rad(loads["alpha"])
            cm = np.array(
                [
                    st.airfoil.get_polar(re=1e7).evaluate(
                        np.atleast_1d(alpha_rad[k]),
                    )[2][0]
                    for k, st in enumerate(self.blade_aero.stations)
                ]
            )

        # Back-calculate dynamic pressure per unit span:
        #   q_c = sqrt(Np² + Tp²) / sqrt(Cl² + Cd²)
        # Then: Mp = q_c · chord · Cm
        cl_cd_norm = np.sqrt(cl**2 + cd**2)
        safe = cl_cd_norm > 1e-12
        q_c = np.where(
            safe,
            np.sqrt(Np**2 + Tp**2) / np.where(safe, cl_cd_norm, 1.0),
            0.0,
        )
        Mp = q_c * self.blade_aero.chord * cm

        return BEMResult(
            r=self.blade_aero.r,
            Np=Np,
            Tp=Tp,
            alpha=loads["alpha"],
            cl=cl,
            cd=cd,
            a=loads["a"],
            ap=loads["ap"],
            thrust=float(outputs["T"][0]),
            torque=float(outputs["Q"][0]),
            power=float(outputs["P"][0]),
            cm=cm,
            Mp=Mp,
            cn=cn,
            ct=ct,
            W=W,
            Re=Re,
            chord=self.blade_aero.chord.copy(),
            twist_deg=np.rad2deg(self.blade_aero.twist),
            CP=CP,
            CT=CT,
            CQ=CQ,
            Mb=Mb,
            failed_strips=failed[0] if observable else None,
            failed_sector_strips=tuple(sorted(set().union(*failed[1:]))) if observable else None,
            n_failed_evaluations=sum(len(f) for f in failed) if observable else None,
            root_search_observable=observable,
        )
