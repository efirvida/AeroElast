"""L5 two-way T38 (S5 S12 S13 S14 S17): how much of the gap to Zhou et al. 2025 is the fluid model (BEM vs vortex wake).

Part A, the same structure and the same code with the fluid model swapped: OpenFAST v5.0.0 (double precision, ``$SCRATCH/openfast-5.0.0-dp``) in the Zhou configuration
(tilt 0, precone 0, pitch 0, 10.59 m/s, 7.56 rpm fixed, tower and wake-of-tower off), BeamDyn SONATA blade (``flex``) or the same blade x1e3 stiff (``rigid``, as T3), AeroDyn with
the BEM (Wake_Mod 1) or the OLAF free vortex wake (Wake_Mod 3), gravity off or on.  Run directory ``$SCRATCH/l5_twoway/t38/<case>/``; OLAF parameters from the OpenFAST 5 guideline
(``docs/source/user/aerodyn-olaf/RunningOLAF.rst``, function ``OLAFParams``), printed in ``manifest.json``.

Commands (repo root; every package command through ``scripts/aeroenv.sh``; SLURM wrapper ``scripts/slurm/l5_t38_run.sbatch``)::

    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py decks                       # write every deck + manifest.json
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py decks --only rigid_bem      # one deck
    sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=t38_bem --export=ALL,CASES="flex_bem flex_bem_g" scripts/slurm/l5_t38_run.sbatch     # OpenFAST cases one after the other (BEM cases ~4 min each)
    sbatch --partition=sequana_cpu --ntasks=11 --time=12:00:00 --job-name=t38_multi --export=ALL,STAGE=multi,CASES="a b ..." scripts/slurm/l5_t38_run.sbatch   # one case per task, continues from the latest checkpoint
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py means                       # last-revolution means of every finished run -> logs/l5_twoway/t38/means.json
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py strips                      # Zhou / ALM-GEBT loads of Fig. 11 on our 53 strips (4 variants) -> logs/l5_twoway/t38/zhou_strips.npz, strips.json
    sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=t38_proxy --export=ALL,STAGE=proxy scripts/slurm/l5_t38_run.sbatch   # static proxy of our shell under each load set -> proxy_<name>.npz, proxy.json
    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t22/snap/src:$PWD python tools/l5tw_t38_fluid_term.py ours-rigid   # our BEM on the rigid blade, Zhou configuration -> ours_rigid.npz (a BEM evaluation of seconds; already written, rerun only inside a SLURM job)
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py span                        # spanwise AoA / chord-frame Np Tp: ours, OpenFAST BEM and OLAF, Zhou (line), ALM-GEBT (circles) -> span.json, span.md
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py wake                        # rigid blade, OLAF wake length / regularisation / time stepping vs BEM -> wake.md
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py converge                    # means.json -> converge.md / converge.json: wake-length series per regularisation set (rigid and twin FLUID term, steps between COMPLETE runs) and the twin-vs-coupled controls
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py scan                        # means.json + proxy.json -> scan.md / scan.json: the OLAF regularisation scan at 6 D (README section 13) and its pre-set verdict per row
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py coupled                     # means.json -> coupled.md / coupled.json: the coupled flexible OLAF at 8 D, the twin-vs-coupled offset and the S17 rows restated (README section 14)
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py table                       # means.json -> table_<wake>.md / .json: the gap to Zhou split into measured terms per quantity (--wake w1 | w2 | wz)
    scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py digitise                    # red line (Zhou "Present") and blue circles (ALM-GEBT) of Fig. 10 / 11 -> logs/l5_twoway/t38/zhou_fig10_11.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
OFD = SCRATCH / "l5_twoway"
T3 = OFD / "t3"
RUNS = OFD / "t38"
OUT = REPO / "logs/l5_twoway/t38"
AD_BASE = OFD / "t5d/of_flex/AeroDyn15.dat"  # the L3 AeroDyn file + node outputs (Alpha, Fn, Ft, ...), as T31
RPM, WIND, R_TIP = D.RPM_RATED, D.WIND, 120.97
T_REV = 60.0 / RPM
DT = 0.01  # glue-code step of every L3 / T3 deck
G = 9.80665  # OpenFAST's own value
DT_FVW = round(6.0 / (6.0 * RPM), 5)  # guideline: DTfvw at 6 deg of rotor azimuth = 0.13228 s
DT_FVW_LC = 13 * DT  # decks with the glue-code step 0.01: DTfvw must be a multiple of it, 0.13 s = 5.89 deg (the guideline rounds to the glue-code step)
OLAF_A, OLAF_ASCALE = 0.3, 1.2  # OLAFParams defaults: Uc = U0 (1 - 1.2 * 0.3)
OLAF_FREE_D = 1.0  # free near wake: at least 1 D (guideline)
OLAF_REG = 0.6  # WakeRegFactor = WingRegFactor (guideline, RegDeterMethod 3)
OLAF_EDDY = 1000  # CoreSpreadEddyVisc (guideline, "modern multi-MW turbines")
WAKE_D = {"w1": 1.0, "w2": 2.0, "w4": 4.0, "w6": 6.0, "w8": 8.0}  # total wake length in rotor diameters (guideline: at least 4 D, near wake at least 8 rotations; w1 is a convergence point BELOW the guideline: no 8-rotation floor)
ZHOU_OLAF = {"n_nw": 720, "reg_wing": 0.7, "reg_wake": 0.4}  # Zhou et al. 2025 Sec. 2: wake 12 rotations at 6 deg (60 panels per rotation), k_blade 0.7, k_wake 0.4 (fractions of the segment length), viscous diffusion delta 1000


def olaf_params(wake_d: float, dt: float, n_nw: int | None = None, rot_floor: bool = True) -> dict:
    """Port of ``OLAFParams`` (OpenFAST docs) for a near wake only (nFWrot 0): ``nNWPanels`` = wake length from the convection speed or 8 revolutions, whichever is larger."""
    omega = RPM * 2 * np.pi / 60
    n_per_rot = int(2 * np.pi / (omega * dt))
    uc = WIND * (1 - OLAF_ASCALE * OLAF_A)
    n_dist = int(wake_d * 2 * R_TIP / (uc * dt))
    n_rot = int(8 * n_per_rot)
    n_nw = n_nw or max(n_dist, n_rot if rot_floor else 0)
    n_free = min(int(OLAF_FREE_D * 2 * R_TIP / (uc * dt)), n_nw)
    return {"DTfvw": dt, "dpsi_deg": float(np.degrees(omega * dt)), "nNWPanels": n_nw, "nNWPanelsFree": n_free, "wake_length_D": n_nw * dt * uc / (2 * R_TIP),
            "wake_revolutions": n_nw * dt / T_REV, "t_min_s": 2 * dt * n_nw, "Uc": uc}


def olaf_file(p: dict, reg_wing: float = OLAF_REG, reg_wake: float = OLAF_REG) -> str:
    """OLAF input of OpenFAST v5 (the keys of ``InputFiles.rst``), regularisation as the guideline: RegDeterMethod 3 (span), WakeRegMethod 3 (age), factors 0.6, eddy viscosity 1000."""
    return f"""--------------------------- FREE WAKE INPUT FILE ----------------------------------------------
T38 IEA 15-240-RWT, OpenFAST 5 OLAF guideline: dpsi {p["dpsi_deg"]:.2f} deg, wake {p["wake_length_D"]:.2f} D ({p["wake_revolutions"]:.1f} rev), near wake only
--------------------------- GENERAL OPTIONS ---------------------------------------------------
default  IntMethod          - Integration method {{1: RK4, 5: Forward Euler 1st order, default: 5}} (switch)
{p["DTfvw"]:.6f}  DTfvw              - Time interval for wake propagation. {{default: dtaero}} (s)
default  FreeWakeStart      - Time when wake is free. (-) value = always free. {{default: 0.0}} (s)
{3 * T_REV:.6f}  FullCircStart      - Time at which full circulation is reached. {{default: 0.0}} (s)
-------------------------- CIRCULATION SPECIFICATIONS ----------------------------------------
default  CircSolvMethod     - Circulation solving method {{1: Cl-Based, 2: No-Flow Through, 3: Prescribed, default: 1 }}(switch)
default  CircSolvConvCrit   - Convergence criteria {{default: 0.001}} [only if CircSolvMethod=1] (-)
default  CircSolvRelaxation - Relaxation factor {{default: 0.1}} [only if CircSolvMethod=1] (-)
default  CircSolvMaxIter    - Maximum number of iterations for circulation solving {{default: 30}} (-)
"NA"     PrescribedCircFile - File containing prescribed circulation [only if CircSolvMethod=3] (quoted string)
===============================================================================================
--------------------------- WAKE OPTIONS ------------------------------------------------------
------------------- WAKE EXTENT AND DISCRETIZATION --------------------------------------------
{p["nNWPanels"]}      nNWPanels           - Number of near-wake panels (-)
{p["nNWPanelsFree"]}      nNWPanelsFree       - Number of free near-wake panels (-) {{default: nNWPanels}}
0      nFWPanels           - Number of far-wake panels (-) {{default: 0}}
0      nFWPanelsFree       - Number of free far-wake panels (-) {{default: nFWPanels}}
default FWShedVorticity    - Include shed vorticity in the far wake {{default: False}}
------------------- WAKE REGULARIZATIONS AND DIFFUSION -----------------------------------------
default DiffusionMethod    - Diffusion method to account for viscous effects {{0: None, 1: Core Spreading, "default": 0}}
3       RegDeterMethod     - Method to determine the regularization parameters {{0:  Manual, 1: Optimized, 2: Chord, 3: Span, default: 0 }}
default RegFunction        - Viscous diffusion function {{0: None, 1: Rankine, 2: LambOseen, 3: Vatistas, 4: Denominator, "default": 3}} (switch)
default WakeRegMethod      - Wake regularization method {{1: Constant, 2: Stretching, 3: Age, default: 3}} (switch)
{reg_wake}     WakeRegFactor      - Wake regularization factor (m or -)
{reg_wing}     WingRegFactor      - Wing regularization factor (m or -)
{OLAF_EDDY}    CoreSpreadEddyVisc - Eddy viscosity in core spreading methods, typical values 1-1000
------------------- WAKE TREATMENT OPTIONS ---------------------------------------------------
False   TwrShadowOnWake    - Include tower flow disturbance effects on wake convection {{default:false}} [only if TwrPotent or TwrShadow]
default ShearModel         - Shear Model {{0: No treatment, 1: Mirrored vorticity, default: 0}}
------------------- SPEEDUP OPTIONS -----------------------------------------------------------
2       VelocityMethod     - Method to determine the velocity {{1:Segment N^2, 2:Particle tree, 3:Particle N^2, 4:Segment tree, default: 2}}
default TreeBranchFactor   - Branch radius fraction above which a multipole calculation is used {{default: 1.5}} [only if VelocityMethod=2,4]
default PartPerSegment     - Number of particles per segment {{default: 1}} [only if VelocityMethod=2,3]
===============================================================================================
--------------------------- OUTPUT OPTIONS  ---------------------------------------------------
0       WrVTk              - Outputs Visualization Toolkit (VTK) (independent of .fst option) {{0: NoVTK, 1: Write VTK at VTK_fps, 2: Write VTK at init and final, default: 0}} (flag)
1       nVTKBlades         - Number of blades for which VTK files are exported {{0: No VTK per blade, n: VTK for blade 1 to n, default: 0}} (-)
1       VTKCoord           - Coordinate system used for VTK export. {{1: Global, 2: Hub, 3: Both, default: 1}}
0       VTK_fps            - Frame rate for VTK output (frames per second) [only if WrVTK=1]
0       nGridOut           - Number of grid outputs
GridName  GridType  TStart   TEnd    DTGrid   XStart  XEnd   nX   YStart   YEnd    nY    ZStart   ZEnd   nZ
(-)         (-)      (s)     (s)      (s)       (m)    (m)   (-)   (m)     (m)    (-)   (m)     (m)    (-)
===============================================================================================
--------------------------- ADVANCED OPTIONS --------------------------------------------------
===============================================================================================
"""


# ---------------------------------------------------------------------------------------------------------------
# OLAF regularisation scan (README section 13): points, case names, effect signs and the pre-set decision rule.  Pure functions.
# ---------------------------------------------------------------------------------------------------------------
SCAN_D = 6  # wake length of the scan, rotor diameters (README 13.2)
SCAN_RE = re.compile(r"^w(\d+)s(\d{3})(\d{3})$")  # w<D>s<wing x100><wake x100>, e.g. w6s060025 = 6 D, WingRegFactor 0.60, WakeRegFactor 0.25
SCAN_PROBES = ((0.6, 0.4, "wake factor alone (guideline -> Zhou's wake value)"), (0.7, 0.6, "wing factor alone (guideline -> Zhou's wing value)"), (0.6, 0.25, "wake factor at the lower end of the guideline range"),
               (0.6, 1.5, "wake factor above the recommended 0.6"), (0.25, 0.6, "wing factor at the lower end of the guideline range"))
EPS = 1e-12  # float slack of the inclusive comparisons of the rule, nothing else


def scan_key(d: int, wing: float, wake: float) -> str:
    return f"w{d}s{round(100 * wing):03d}{round(100 * wake):03d}"


def wake_base(wake: str) -> str:
    """Wake length key (``w<D>``) of a wake name: ``w6``, ``w6z`` and ``w6s060025`` all give ``w6``."""
    m = SCAN_RE.match(wake)
    return f"w{m[1]}" if m else wake.removesuffix("z")


def reg_of(wake: str) -> tuple[float, float]:
    """(WingRegFactor, WakeRegFactor) of a wake name: Zhou's article for a name ending in ``z`` (incl. ``wz``), the scan values for ``w<D>s<wing><wake>``, the guideline otherwise."""
    m = SCAN_RE.match(wake)
    if m:
        return int(m[2]) / 100, int(m[3]) / 100
    return (ZHOU_OLAF["reg_wing"], ZHOU_OLAF["reg_wake"]) if wake.endswith("z") else (OLAF_REG, OLAF_REG)


def olaf_deck(wake: str, family: str) -> str:
    """The OLAF.dat text of a wake name: ``olaf_file`` of its wake parameters with its regularisation factors."""
    wing, wk = reg_of(wake)
    return olaf_file(olaf_of(wake, family), wing, wk)


def scan_points() -> list[dict]:
    """The scan at ``SCAN_D``: the two cited sets (guideline 0.6 / 0.6, ``w6``; Zhou 0.7 / 0.4, ``w6z``; both already run, rigid and twin) then the probes; wing = WingRegFactor, wake = WakeRegFactor."""
    pts = [{"key": f"w{SCAN_D}", "wing": OLAF_REG, "wake": OLAF_REG, "role": "guideline (OpenFAST RunningOLAF.rst)", "cited": True, "existing": True},
           {"key": f"w{SCAN_D}z", "wing": ZHOU_OLAF["reg_wing"], "wake": ZHOU_OLAF["reg_wake"], "role": "Zhou 2025 Eq. 16", "cited": True, "existing": True}]
    pts += [{"key": scan_key(SCAN_D, w, k), "wing": w, "wake": k, "role": role, "cited": False, "existing": False} for w, k, role in SCAN_PROBES]
    return pts


def scan_case_names() -> list[str]:
    """The cases the scan adds: the rigid ElastoDyn blade and the fixed-geometry twin at every probe."""
    return [f"{kind}_{p['key']}" for p in scan_points() if not p["existing"] for kind in ("rigid_ed", "twin")]


def wake_line(pts: list[dict] | None = None) -> list[str]:
    """Keys of the points at WingRegFactor 0.6, ascending in WakeRegFactor: the line along which the plateau is read."""
    return [p["key"] for p in sorted((q for q in (pts or scan_points()) if q["wing"] == OLAF_REG), key=lambda q: q["wake"])]


def effect_rigid(olaf: float, bem: float) -> float:
    """BEM -> OLAF effect on a rigid thrust / power, in % of the BEM value, positive when it lowers the value (ours is above Zhou: the explaining direction)."""
    return -100.0 * (olaf / bem - 1.0)


def effect_flap(olaf: float, bem: float) -> float:
    """BEM -> OLAF effect on the tip flap of our shell under the twin loads, in m, positive when it lowers the flap (ours is above Zhou)."""
    return bem - olaf


def scan_gaps() -> dict[str, float]:
    """Gap ours - Zhou in the explaining direction (positive): rigid thrust / power in % of Zhou (Table 6 vs our rigid twin 11780192), tip flap in m (ours gravity on vs Table 4)."""
    return {"rigid_thrust": 100 * (OURS["rigid_thrust"] - ZHOU["rigid_thrust"]) / ZHOU["rigid_thrust"], "rigid_power": 100 * (OURS["rigid_power"] - ZHOU["rigid_power"]) / ZHOU["rigid_power"],
            "tip_flap": OURS["on"]["flap"] - ZHOU["flap"]}


def wake_allowance(steps: list[float]) -> float:
    """Wake-length allowance ``w`` of a row: the largest measured |6 D -> 8 D step| of its effect over the two cited sets (README 12.2); the only uncertainty the rule uses."""
    return max(abs(s) for s in steps)


def scan_verdict(gap: float, effects: dict[str, float | None], w: float) -> dict:
    """The pre-set rule of README 13.4 for one row; ``effects`` = effect per point key (None = run not complete), ``gap`` > 0 in the explaining direction, ``w`` the allowance.  No other tolerance.
    DOES: both cited sets within w of the gap, or a plateau whose value is within w of the gap.  DOES NOT: no point reaches the gap (max effect + w < gap) or the plateau value does (e* + w < gap).
    A rule hit on both sides, or neither: NOT DECIDED, reported with the spread.  A point that matches the gap and is neither cited nor on a plateau is a fitted parameter, not a DOES.
    Plateau = the two smallest wake factors on the wing 0.6 line differ by <= w (the small-core limit is converged in the regularisation: the only physically preferred value the scan can show)."""
    pts = scan_points()
    missing = [p["key"] for p in pts if effects.get(p["key"]) is None]
    if missing:
        return {"verdict": "INCOMPLETE", "missing": missing, "reason": "a scan point has no complete run"}
    e = {p["key"]: float(effects[p["key"]]) for p in pts}
    near = lambda x: abs(x - gap) <= w + EPS  # noqa: E731
    within = [k for k, v in e.items() if near(v)]
    cited = [p["key"] for p in pts if p["cited"]]
    lo, hi = wake_line(pts)[:2]
    plateau = abs(e[lo] - e[hi]) <= w + EPS
    e_star = 0.5 * (e[lo] + e[hi]) if plateau else None
    does_cited = all(k in within for k in cited)
    does_plateau = plateau and near(e_star)
    no_reach = max(e.values()) + w < gap - EPS
    no_reach_plateau = plateau and e_star + w < gap - EPS
    out = {"within": within, "plateau": plateau, "e_star": e_star, "spread": max(e.values()) - min(e.values()), "allowance": w, "gap": gap}
    out["spread_over_gap"] = out["spread"] / gap
    does, does_not = does_cited or does_plateau, no_reach or no_reach_plateau
    if does and does_not:
        out |= {"verdict": "NOT DECIDED", "reason": "conflict: the cited sets or the plateau reach the gap while another criterion says no point does"}
    elif does:
        out |= {"verdict": "DOES", "reason": "both cited sets within w of the gap" if does_cited else "the regularisation-converged plateau is within w of the gap"}
    elif does_not:
        out |= {"verdict": "DOES NOT", "reason": "the plateau value does not reach the gap" if no_reach_plateau and not no_reach else "no scanned point reaches the gap"}
    else:
        out |= {"verdict": "NOT DECIDED", "reason": "the effect depends on the regularisation and no preferred value exists in the scanned range"}
    return out


def factorial_split(effects: dict[str, float]) -> dict[str, float]:
    """The change guideline -> Zhou's set split by the 2 x 2 of the scan: wake factor alone, wing factor alone, interaction (the remainder); wake_only + wing_only + interaction = effect(Zhou) - effect(guideline)."""
    a, z = effects[f"w{SCAN_D}"], effects[f"w{SCAN_D}z"]
    wake_only, wing_only = effects[scan_key(SCAN_D, 0.6, 0.4)] - a, effects[scan_key(SCAN_D, 0.7, 0.6)] - a
    return {"wake_only": wake_only, "wing_only": wing_only, "interaction": z - a - wake_only - wing_only}


def crossing(effects: dict[str, float], gap: float) -> float | None:
    """WakeRegFactor (wing 0.6) where the linearly interpolated effect first crosses the gap, None if it does not cross between the scanned factors (nothing is extrapolated).  A fit of a free parameter, not a result."""
    pts = [p for p in scan_points() if p["wing"] == OLAF_REG]
    xs = sorted((p["wake"], effects[p["key"]]) for p in pts)
    for (x0, y0), (x1, y1) in zip(xs[:-1], xs[1:], strict=True):
        if (y0 - gap) * (y1 - gap) <= 0 and y0 != y1:
            return x0 + (y0 - gap) / (y0 - y1) * (x1 - x0)
    return None


def case_table() -> dict[str, dict]:
    """name -> {structure, wake (``bem`` | ``w<D>``), gravity, family}.

    structure ``flex`` = BeamDyn SONATA blade, ``rigid`` = the same x1e3 (T3), ``ed`` = ElastoDyn rigid blades (no BeamDyn).  family ``l3`` = the T3 time settings (DT 0.01, tight coupling 3),
    ``lc`` = DT 0.01 with loose coupling 1 (the coupling the OLAF decks need: the Newton loop of tight coupling calls the vortex-wake solve every iteration and does not converge),
    ``coarse`` = DT DTfvw, loose (ElastoDyn only: BeamDyn does not converge at that step, tested, so the wake-length study uses ``ed``).
    ``flex_bem_lc`` / ``flex_bem_g_lc`` / ``rigid_bem_lc`` are the BEM controls of the coupling scheme of the OLAF decks of the ``lc`` family (``rigid_w4`` is the rigid twin of ``flex_w4``: same BeamDyn x1e3 blade,
    step and coupling); ``rigid_ed_bem`` is the BEM control of the ``ed`` blade against ``rigid_bem``; ``twin_<w>`` = the mean deformed shape of the coupled run ``flex_bem_lc`` (flap, axial, edge, elastic twist) in the AeroDyn blade file of an ElastoDyn rigid blade, with the wake model ``<w>``: the fixed-geometry fluid term of the delta (``twin_<w>`` minus ``rigid_ed_<w>``); ``rigid_ed_wz`` = OLAF with the wake (12 rotations) and the regularisation (0.7 / 0.4) of Zhou's article, ``*_w1z`` / ``*_w2z`` = his regularisation on the 1 D / 2 D wake; ``*_rpm`` = the l3 BEM decks at Zhou's 7.55 rpm (ours and every other deck: 7.56); ``deck_flex_bem_g`` / ``deck_rigid_bem`` = the same with the BeamDyn blade of the official IEA-15-240-RWT deck (L9 decks) instead of the SONATA blade: the blade-data term of the structure; ``t3_rigid`` / ``t3_flex`` = the T3 decks (tilt -6, precone -4) run with this binary: the control of the double-precision build against the stored T3 means; ``rigid_bem_pp`` / ``_pm`` = blade pitch +0.5 / -0.5 deg (Zhou does not state his pitch: a sensitivity, not a claim).
    """
    cases: dict[str, dict] = {
        "rigid_bem": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3"},
        "flex_bem": {"structure": "flex", "wake": "bem", "gravity": False, "family": "l3"},
        "flex_bem_g": {"structure": "flex", "wake": "bem", "gravity": True, "family": "l3"},
        "flex_bem_lc": {"structure": "flex", "wake": "bem", "gravity": False, "family": "lc"},
        "flex_bem_g_lc": {"structure": "flex", "wake": "bem", "gravity": True, "family": "lc"},
        "flex_w4": {"structure": "flex", "wake": "w4", "gravity": False, "family": "lc"},
        "rigid_bem_lc": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "lc"},
        "rigid_w4": {"structure": "rigid", "wake": "w4", "gravity": False, "family": "lc"},
        "flex_w1": {"structure": "flex", "wake": "w1", "gravity": False, "family": "lc"},
        "rigid_w1": {"structure": "rigid", "wake": "w1", "gravity": False, "family": "lc"},
        "flex_w2": {"structure": "flex", "wake": "w2", "gravity": False, "family": "lc"},
        "rigid_w2": {"structure": "rigid", "wake": "w2", "gravity": False, "family": "lc"},
        "flex_w1z": {"structure": "flex", "wake": "w1z", "gravity": False, "family": "lc"},
        "rigid_w1z": {"structure": "rigid", "wake": "w1z", "gravity": False, "family": "lc"},
        "rigid_ed_bem": {"structure": "ed", "wake": "bem", "gravity": False, "family": "coarse"},
        "rigid_bem_rpm": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3", "rpm": 7.55},
        "flex_bem_g_rpm": {"structure": "flex", "wake": "bem", "gravity": True, "family": "l3", "rpm": 7.55},
        "t3_rigid": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3", "keep_cone": True},
        "t3_flex": {"structure": "flex", "wake": "bem", "gravity": False, "family": "l3", "keep_cone": True},
        "deck_flex_bem_g": {"structure": "flex", "wake": "bem", "gravity": True, "family": "l3", "deck_blade": True},
        "deck_rigid_bem": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3", "deck_blade": True},
        "rigid_bem_pp": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3", "pitch": 0.5},
        "rigid_bem_pm": {"structure": "rigid", "wake": "bem", "gravity": False, "family": "l3", "pitch": -0.5},
    }
    for w in ("bem", "w1", "w2", "w4", "w4z", "w6", "w6z", "w8", "w8z", "wz"):  # fixed-geometry twins: the flexible mean shape of flex_bem_lc on ElastoDyn rigid blades, against rigid_ed_<w>
        cases[f"twin_{w}"] = {"structure": "ed", "wake": w, "gravity": False, "family": "coarse", "twin_from": "flex_bem_lc"}
    for w in ("w1", "w2"):  # control of the twin under OLAF: the mean shape of the COUPLED OLAF run flex_<w> (not of the BEM run) on the same ElastoDyn rigid blade and wake; it must reproduce flex_<w>
        cases[f"twinc_{w}"] = {"structure": "ed", "wake": w, "gravity": False, "family": "coarse", "twin_from": f"flex_{w}"}
    for w in ("w8", "w8z"):  # coupled flexible OLAF at 8 D (README section 14): the settings of flex_w1 / flex_w2, only the wake length and TMax change
        cases[f"flex_{w}"] = {"structure": "flex", "wake": w, "gravity": False, "family": "lc"}
    cases["rigid_ed_wz"] = {"structure": "ed", "wake": "wz", "gravity": False, "family": "coarse"}
    for w in list(WAKE_D) + [f"{k}z" for k in WAKE_D]:
        cases[f"rigid_ed_{w}"] = {"structure": "ed", "wake": w, "gravity": False, "family": "coarse"}
    for p in scan_points():  # the OLAF regularisation scan (README section 13): rigid ElastoDyn blade and fixed-geometry twin at every new point
        if not p["existing"]:
            cases[f"rigid_ed_{p['key']}"] = {"structure": "ed", "wake": p["key"], "gravity": False, "family": "coarse"}
            cases[f"twin_{p['key']}"] = {"structure": "ed", "wake": p["key"], "gravity": False, "family": "coarse", "twin_from": "flex_bem_lc"}
    return cases


def olaf_of(wake: str, family: str) -> dict:
    """OLAF parameters of a deck: ``w<D>`` = the guideline wake of D diameters, ``w<D>z`` = the same wake with the regularisation of Zhou's article, ``wz`` = his wake (12 rotations) and regularisation."""
    dt = DT_FVW if family == "coarse" else DT_FVW_LC
    if wake == "wz":
        return olaf_params(0.0, dt, ZHOU_OLAF["n_nw"])
    base = wake_base(wake)
    return olaf_params(WAKE_D[base], dt, rot_floor=base != "w1")


def tmax_of(wake: str, family: str) -> float:
    """BEM: 60 s.  OLAF: one transit of the wake (``nNWPanels`` x DTfvw) plus 4 revolutions, rounded up to whole seconds (the guideline ``tMin`` is twice the transit; convergence is read as the drift
    between the last two revolutions, ``means``)."""
    if wake == "bem":
        return 60.0
    p = olaf_of(wake, family)
    return float(np.ceil(p["nNWPanels"] * p["DTfvw"] + 4 * T_REV))


def shifted_last_revolution(run_out: Path) -> Path:
    """``T5D.of_means`` averages the revolution that ends at t = 60 s.  A run that ends at another time (an OLAF run) or that was restarted from a checkpoint (repeated and truncated rows) is copied into ``$TMPDIR``
    with its rows cleaned (full width, the last occurrence of each time), cut to the last two revolutions and the time shifted so that the run's last revolution ends at 60 s; a run ending at 60 s is read as it is."""
    lines = run_out.read_text().split("\n")
    names = lines[6].split()
    rows = {}
    for ln in lines[8:]:
        if len(ln.split()) == len(names):
            rows[round(float(ln.split(None, 1)[0]), 6)] = ln
    t_end = max(rows)
    if abs(t_end - 60.0) < 1e-6:
        return run_out
    keep = [t for t in sorted(rows) if t > t_end - 2 * T_REV - 1.0]
    out = Path(os.environ.get("TMPDIR", "/tmp")) / f"t38_last_rev_{run_out.parent.name}.out"
    out.write_text("\n".join([*lines[:8], *[f"{t - (t_end - 60.0):.8E} " + rows[t].split(None, 1)[1] for t in keep]]) + "\n")
    return out


def twin_field(run_out: Path) -> dict:
    """Mean deformation of a coupled flexible OpenFAST run on the 50 AeroDyn nodes (BeamDyn nodes at their quadrature arc -> blade z, PCHIP; inextensible axial shortening; elastic twist = Theta - BlTwist), the
    field of ``l5tw_t31_openfast_twin.field`` for another run."""
    import l5tw_t4_shape as S
    import l5tw_t5d_defs as T5D

    of = T5D.of_means(shifted_last_revolution(run_out))
    z, zq = np.array(of["ad"]["BlSpn"]), np.array(of["z_qp"])
    flap, edge = S.shape_at(zq, of["bd"]["flap"], z), S.shape_at(zq, of["bd"]["edge"], z)
    return {"z": z, "flap": flap, "edge": edge, "axial": S.inextensible_axial(z, np.array(of["ad"]["BlCrvAC"]), flap, edge), "tw_ad": np.array(of["ad"]["Theta"]) - np.array(of["ad"]["BlTwist"])}


def write_deck(name: str, spec: dict) -> dict:
    d = RUNS / name
    d.mkdir(parents=True, exist_ok=True)
    common = RUNS / "common"
    if not common.exists():
        common.symlink_to(T3 / "common")
    src = T3 / ("rigid" if spec["structure"] == "ed" else spec["structure"])
    fam = spec["family"]
    fst = D.set_key((src / "run.fst").read_text(), "TMax", f"{tmax_of(spec['wake'], fam):.2f}")
    fst = D.set_key(fst, "DT", f"{DT_FVW if fam == 'coarse' else DT:.6f}")
    fst = D.set_key(fst, "ModCoupling", "3" if fam == "l3" else "1")
    fst = D.set_key(fst, "Gravity", f"{G if spec['gravity'] else 0.0}")
    fst = D.set_key(fst, "OutFmt", '"ES16.8E3"')  # the deck's ES10.3E2 prints 3 significant digits: 0.03 % on the means, as large as the deltas
    if spec["structure"] == "ed":
        fst = D.set_key(fst, "CompElast", "1")
    if spec["wake"] != "bem":  # checkpoints (simulated seconds) so that 19-min jobs of the dev partition can chain: openfast -restart run.<step>
        fst = D.set_key(fst, "ChkptTime", "20.0" if fam == "coarse" else "8.0")
    (d / "run.fst").write_text(fst)
    ed = (src / "ElastoDyn.dat").read_text()
    for key in () if spec.get("keep_cone") else ("PreCone(1)", "PreCone(2)", "PreCone(3)", "ShftTilt"):
        ed = D.set_key(ed, key, "0.0")
    if "rpm" in spec:
        ed = D.set_key(ed, "RotSpeed", f"{spec['rpm']}")
    if "pitch" in spec:
        for key in ("BlPitch(1)", "BlPitch(2)", "BlPitch(3)"):
            ed = D.set_key(ed, key, f"{spec['pitch']}")
    (d / "ElastoDyn.dat").write_text(ed)
    shutil.copy2(src / "BeamDyn.dat", d / "BeamDyn.dat")
    blade_src = OFD / "openfast" / spec["structure"] if spec.get("deck_blade") else src  # L9 decks: official blade, flex and x1e3 rigid
    shutil.copy2(blade_src / "IEA-15-240-RWT_BeamDyn_blade.dat", d / "IEA-15-240-RWT_BeamDyn_blade.dat")
    ad = AD_BASE.read_text()
    info = {"case": name, **spec, "tmax": tmax_of(spec["wake"], fam)}
    if spec["wake"] != "bem":
        p = olaf_of(spec["wake"], fam)
        ad = D.set_key(ad, "Wake_Mod", "3")
        ad = D.set_key(ad, "OLAFInputFileName", '"OLAF.dat"')
        (d / "OLAF.dat").write_text(olaf_deck(spec["wake"], fam))
        info["olaf"] = p
    if "twin_from" in spec:  # fixed deformed geometry in the AeroDyn blade file (flap, axial shortening, edge, elastic twist of the coupled run), as the T31 twins: ``l5tw_t31_openfast_twin.ad_blade_text`` r3
        import l5tw_t31_openfast_twin as T31

        txt, _ = T31.ad_blade_text((T3 / "common/IEA-15-240-RWT_AeroDyn15_blade.dat").read_text(), twin_field(RUNS / spec["twin_from"] / "run.out"), 1, 1, "ad", 1)
        (d / "IEA-15-240-RWT_AeroDyn15_blade.dat").write_text(txt)
        for k in (1, 2, 3):
            ad = D.set_key(ad, f"ADBlFile({k})", '"IEA-15-240-RWT_AeroDyn15_blade.dat"')
    (d / "AeroDyn15.dat").write_text(ad)
    info["sha256"] = {f.name: D.sha256(f) for f in sorted(d.glob("*.dat")) + [d / "run.fst"]}
    return info


def cmd_decks(a) -> int:
    table = case_table()
    names = a.only or list(table)
    man = {n: write_deck(n, table[n]) for n in names}
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "manifest.json"
    old = json.loads(path.read_text()) if a.only and path.exists() else {}
    path.write_text(json.dumps(old | man, indent=1, sort_keys=True))
    print(f"{len(names)} decks under {RUNS}; manifest {path}")
    return 0


AD_BLADE = T3 / "common/IEA-15-240-RWT_AeroDyn15_blade.dat"
SPAN_COLS = ("Alpha", "Fn", "Ft", "Fx", "Fy", "Mm", "Cl", "Cd", "Theta", "Vrel", "AxInd", "TnInd")  # AeroDyn node outputs (T5d deck): section-frame normal / tangential, rotor-plane x / y, ...
SCALARS = {"thrust_MN": ("RtAeroFxh", 1e-6), "torque_MNm": ("RtAeroMxh", 1e-6), "power_MW": ("RtAeroPwr", 1e-6), "tip_flap_m": ("B1TipTDxr", 1.0), "tip_edge_m": ("B1TipTDyr", 1.0)}


def wm_deg(c: float) -> float:
    """BeamDyn Wiener-Milenkovic parameter component (as printed, ``B1TipRDzr``) -> rotation angle in degrees (4 atan(c / 4))."""
    return float(np.degrees(4.0 * np.arctan(c / 4.0)))


def run_means(run_out: Path) -> dict:
    """Mean over the last whole revolution (t_end - T_rev, t_end] and over the one before it; the relative drift between them is the convergence indicator of an OLAF run."""
    with open(run_out) as fh:
        lines = fh.readlines()
    ih = next(i for i, ln in enumerate(lines) if ln.startswith("Time"))
    names = lines[ih].split()
    rows = [ln for ln in lines[ih + 2 :] if len(ln.split()) == len(names)]  # a run killed mid-write and restarted leaves one truncated row
    t_all = np.array([float(ln.split(None, 1)[0]) for ln in rows])
    keep = t_all > t_all.max() - 2 * T_REV - 1.0  # only the last two revolutions are converted (the files are wide)
    data = np.array([[float(v) for v in ln.split()] for ln, k in zip(rows, keep, strict=True) if k])
    data = data[np.argsort(data[:, 0], kind="stable")]
    _, last_idx = np.unique(data[::-1, 0], return_index=True)  # a restarted run repeats the rows after its checkpoint: keep the last occurrence of each time
    data = data[::-1][np.sort(last_idx)][::-1]
    t, t_end = data[:, 0], float(data[-1, 0])
    ix = {n: i for i, n in enumerate(names)}
    out: dict = {"t_end": t_end, "dt_out": float(t[1] - t[0])}
    for tag, (t0, t1) in {"last": (t_end - T_REV, t_end), "prev": (t_end - 2 * T_REV, t_end - T_REV)}.items():
        m = (t > t0 + 1e-9) & (t <= t1 + 1e-9)
        rec = {"n": int(m.sum())}
        for key, (ch, scale) in SCALARS.items():
            if ch in ix:
                rec[key] = float(data[m, ix[ch]].mean() * scale)
                rec[key + "_std"] = float(data[m, ix[ch]].std() * scale)
        if "B1TipRDzr" in ix:
            rec["tip_twist_deg"] = wm_deg(float(data[m, ix["B1TipRDzr"]].mean()))
        rec["span"] = {c: [float(data[m, ix[f"AB1N{j:03d}{c}"]].mean()) if f"AB1N{j:03d}{c}" in ix else None for j in range(1, 51)] for c in SPAN_COLS}
        out[tag] = rec
    bl = np.array([[float(v) for v in ln.split()[:6]] for ln in AD_BLADE.read_text().splitlines()[6:56]])
    out["BlSpn"], out["BlTwist"], out["BlChord"] = bl[:, 0].tolist(), bl[:, 4].tolist(), bl[:, 5].tolist()
    return out


def cmd_means(a) -> int:
    out = {name: run_means(RUNS / name / "run.out") for name in case_table() if (RUNS / name / "run.out").exists()}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "means.json").write_text(json.dumps(out))
    for name, r in out.items():
        print(f"{name:14s} t_end {r['t_end']:7.2f} thrust {r['last'].get('thrust_MN', float('nan')):.5f} MN power {r['last'].get('power_MW', float('nan')):.4f} MW "
              f"drift {100 * (r['last']['thrust_MN'] / r['prev']['thrust_MN'] - 1):+.4f} / {100 * (r['last']['power_MW'] / r['prev']['power_MW'] - 1):+.4f} %")
    return 0


PDF = REPO / ".sources/papers/Unsteady aeroelastic performance of the 15 MW floating offshore wind turbine under surge condition.pdf"
# (page, embedded image xref, panel x range [px], x limits, y limits, legend box of the red sample line (x_max, y_max) px, label); axes limits = the frame of each panel (tick labels sit on it)
PANELS = {
    "fig11a_normal_kN_m": (10, 346, (0, 945), (0.0, 1.0), (0.0, 11.0), (350, 125)),
    "fig11b_tangential_kN_m": (10, 346, (945, 1890), (0.0, 1.0), (-0.2, 1.0), (1400, 125)),
    "fig10_aoa_deg": (9, 342, (0, 1026), (0.1, 1.0), (0.0, 20.0), (1026, 140)),
}


def frame_lines(dark: np.ndarray, x0: int, x1: int) -> tuple[float, float, float, float]:
    """Left, right, top, bottom pixel of the plot frame of the panel in columns ``x0:x1`` (centre of the first / last dark line that spans most of the panel height / width)."""
    sub = dark[:, x0:x1]
    cols = np.where(sub.sum(0) > 0.7 * sub.sum(0).max())[0] + x0
    rows = np.where(sub.sum(1) > 0.7 * sub.sum(1).max())[0]
    grp = lambda v, first: float(np.mean(v[: np.searchsorted(v, v[0] + 6)] if first else v[np.searchsorted(v, v[-1] - 6) :]))  # noqa: E731
    return grp(cols, True), grp(cols, False), grp(rows, True), grp(rows, False)


CSV_MARKERS = {  # panel -> (csv of the repository, value column): the digitised copies hold the ALM-GEBT circles
    "fig11a_normal_kN_m": ("zhou_2025_fig11_loads.csv", 1),
    "fig11b_tangential_kN_m": ("zhou_2025_fig11_loads.csv", 2),
    "fig10_aoa_deg": ("zhou_2025_fig10_aoa.csv", 1),
}


def markers_csv(name: str) -> list[tuple[float, float]]:
    """(r/R, value) of the circles of the repository's digitised copy of the panel."""
    fname, col = CSV_MARKERS[name]
    rows = np.genfromtxt(REPO / "docs/validation_data" / fname, delimiter=",", skip_header=1)
    return [(float(r[0]), float(r[col])) for r in rows]


def digitise_panel(img: np.ndarray, name: str, spec: tuple) -> dict:
    """Red-line and blue-circle readings of one panel in data units, with the calibration (pixel pitch) that sets the reading error."""
    _, _, (x0, x1), xlim, ylim, (lx, ly) = spec
    dark = (img.max(axis=2) < 90)
    fl, fr, ft, fb = frame_lines(dark, x0, x1)
    to_x = lambda px: xlim[0] + (px - fl) / (fr - fl) * (xlim[1] - xlim[0])  # noqa: E731
    to_y = lambda py: ylim[0] + (fb - py) / (fb - ft) * (ylim[1] - ylim[0])  # noqa: E731
    r, g, b = (img[..., i].astype(int) for i in range(3))
    red = (r > 180) & (g < 90) & (b < 90)
    red[:, :x0] = False
    red[:, x1:] = False
    red[: ly, : lx] = False if lx < x1 else red[: ly, : lx]
    if lx >= x1:
        red[:ly, int(0.68 * (x1 - x0)) + x0 :] = False  # AoA legend sample line (right of 0.68 of the panel width, above y 140)
    cols = np.where(red.any(0))[0]
    line = [(float(to_x(c)), float(to_y(np.where(red[:, c])[0].mean())), float(to_y(np.where(red[:, c])[0].min())), float(to_y(np.where(red[:, c])[0].max()))) for c in cols]
    blue = (b > 110) & (r < 100) & (b - r > 60) & (g > 60)
    blue[:, :x0] = False
    blue[:, x1:] = False
    markers = {}
    for xd, yd in markers_csv(name):  # the ring of every circle of the repository's digitised copy: its centre as the pixels say it, in data units
        px = fl + (xd - xlim[0]) / (xlim[1] - xlim[0]) * (fr - fl)
        py = fb - (yd - ylim[0]) / (ylim[1] - ylim[0]) * (fb - ft)
        win = blue[int(py) - 13 : int(py) + 14, int(px) - 13 : int(px) + 14]
        ys, xs = np.where(win)
        if len(ys) >= 40:
            markers[f"{xd:.2f}"] = [float(to_x(xs.mean() + int(px) - 13)), float(to_y(ys.mean() + int(py) - 13)), yd]
    circles = markers
    pitch = ((xlim[1] - xlim[0]) / (fr - fl), (ylim[1] - ylim[0]) / (fb - ft))
    return {"frame_px": [fl, fr, ft, fb], "pitch_per_px": list(pitch), "line": line, "circles": circles}


def cmd_digitise(a) -> int:
    import fitz

    doc = fitz.open(str(PDF))
    out = {}
    for name, spec in PANELS.items():
        pix = fitz.Pixmap(doc, spec[1])
        if pix.n >= 4:
            pix = fitz.Pixmap(fitz.csRGB, pix)
        img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
        out[name] = digitise_panel(img, name, spec)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "zhou_fig10_11.json").write_text(json.dumps(out))
    for k, v in out.items():
        print(k, "frame px", [round(x, 1) for x in v["frame_px"]], "pitch/px", [f"{x:.5f}" for x in v["pitch_per_px"]], "line pts", len(v["line"]), "circles", len(v["circles"]))
    return 0


T26_MEANS = REPO / "logs/l5_twoway/t26/means.npz"  # run 11781410, the flexible Zhou-configuration run (gravity off): strips Np Tp Mp alpha cl cd twist
R_HUB, L_BLADE = 3.97, 117.0  # r/R of Fig. 10 / 11 = blade-root-based span over the blade length (Chuang et al. 2025 Fig. 10 caption: R = 117 m)
OMEGA = RPM * 2 * np.pi / 60


def curve_at(panel: dict, x: np.ndarray) -> np.ndarray:
    """The red line of a digitised panel at ``x`` (r/R), pixel columns averaged, held at the last digitised value outside the red line's range."""
    pts = np.array(panel["line"])
    xs, ys = pts[:, 0], pts[:, 1]
    order = np.argsort(xs)
    return np.interp(x, xs[order], ys[order])


def circles_at(panel: dict, x: np.ndarray) -> np.ndarray:
    """The ALM-GEBT circles of the repository's digitised copy (the csv value of each marker) interpolated to ``x``; zero beyond the end markers (as the figure: 0 at root and tip)."""
    pts = np.array([[float(k), v[2]] for k, v in panel["circles"].items()])
    pts = pts[np.argsort(pts[:, 0])]
    return np.interp(x, pts[:, 0], pts[:, 1], left=0.0, right=0.0)


def cmd_strips(a) -> int:
    dig = json.loads((OUT / "zhou_fig10_11.json").read_text())
    m = np.load(T26_MEANS, allow_pickle=True)
    cols = [str(c) for c in m["strip_cols"]]
    st = m["strips"]
    col = {c: st[:, i] for i, c in enumerate(cols)}
    r, dr, alpha, cl, cd = col["r[m]"], col["dr[m]"], col["alpha[deg]"], col["cl"], col["cd"]
    x = (r - R_HUB) / L_BLADE
    psi = np.arctan2(col["Tp[N/m]"], col["Np[N/m]"])
    theta = psi + np.arctan2(cd, cl) - np.radians(alpha)  # section angle of the strip: rotor-plane pair = chord-frame pair rotated by theta (z = z_s e^{i theta}); from alpha, cl, cd of the run itself
    zn, zt = 1e3 * curve_at(dig["fig11a_normal_kN_m"], x), 1e3 * curve_at(dig["fig11b_tangential_kN_m"], x)
    an, at = 1e3 * circles_at(dig["fig11a_normal_kN_m"], x), 1e3 * circles_at(dig["fig11b_tangential_kN_m"], x)
    rot = lambda n, t: (n * np.cos(theta) - t * np.sin(theta), t * np.cos(theta) + n * np.sin(theta))  # noqa: E731
    variants = {"ours_t26": (col["Np[N/m]"], col["Tp[N/m]"], col["Mp[N.m/m]"])}
    variants["zhou_chord"] = (*rot(zn, zt), col["Mp[N.m/m]"])
    variants["zhou_chord_mp0"] = (*rot(zn, zt), np.zeros_like(zn))
    variants["zhou_plane"] = (zn, zt, col["Mp[N.m/m]"])
    variants["alm_chord"] = (*rot(an, at), col["Mp[N.m/m]"])
    means = json.loads((OUT / "means.json").read_text()) if (OUT / "means.json").exists() else {}
    man = json.loads((OUT / "manifest.json").read_text())
    for case in [c for c in case_table() if c.startswith("twin_")]:  # (twin_bem ... twin_wz, then the scan twins; twinc_* excluded) AeroDyn node loads (Fx, Fy rotor plane, Mm) of the FINISHED fixed-geometry twins on our strips: the same shape through BEM and OLAF
        if case in means and means[case]["t_end"] >= man[case]["tmax"] - 0.2:
            sp, xa = means[case]["last"]["span"], np.array(means[case]["BlSpn"]) / L_BLADE
            variants[f"of_{case}"] = tuple(np.interp(x, xa, np.array(sp[c], float)) for c in ("Fx", "Fy", "Mm"))
    summary = {}
    for name, (n, t, _mp) in variants.items():
        thrust = 3 * float(np.sum(n * dr))
        torque = 3 * float(np.sum(t * r * dr))
        summary[name] = {"thrust_MN": thrust * 1e-6, "torque_MNm": torque * 1e-6, "power_MW": torque * OMEGA * 1e-6, "sum_Np_dr_kN": float(np.sum(n * dr)) * 1e-3, "sum_Tp_dr_kN": float(np.sum(t * dr)) * 1e-3}
    OUT.mkdir(parents=True, exist_ok=True)
    out = {"strips": st.copy(), "strip_cols": m["strip_cols"], "times": m["times"], "theta_deg": np.degrees(theta), "x": x}
    for name, (n, t, mp) in variants.items():
        s2 = st.copy()
        s2[:, cols.index("Np[N/m]")], s2[:, cols.index("Tp[N/m]")], s2[:, cols.index("Mp[N.m/m]")] = n, t, mp
        out[f"strips_{name}"] = s2
    np.savez(OUT / "zhou_strips.npz", **out)
    (OUT / "strips.json").write_text(json.dumps({"summary": summary, "theta_deg": np.degrees(theta).tolist(), "x": x.tolist()}, indent=1))
    for k, v in summary.items():
        print(f"{k:16s} thrust {v['thrust_MN']:.4f} MN  power {v['power_MW']:.3f} MW  sumNp {v['sum_Np_dr_kN']:.1f} kN  sumTp {v['sum_Tp_dr_kN']:.1f} kN")
    return 0


ZHOU_RUN = SCRATCH / "l5_twoway/t26/n20_zhou00_kgu_false-11781410"  # the flexible Zhou-configuration run (gravity off); its case/ is the case of the proxy


def straight_shell(solid_yaml: Path, cone_deg: float):
    """``(mesh, asm, info)`` of the straight Zhou-configuration run's own shell mesh, as ``l5tw_t5f_cross.build_shell_from_run_case`` builds a coned one but without the coning (that function refuses a
    run that is not coned); ``cone_deg`` is the argument of the function it replaces and must be 0."""
    import yaml

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties

    if cone_deg != 0.0:
        raise ValueError("straight_shell builds the unconed Zhou-configuration mesh")
    cfg = yaml.safe_load(Path(solid_yaml).read_text())
    gen = cfg["mesh"]["generator"]
    params = gen["params"]
    generator = gmsh_blade_from_config(params["yaml_file"], params, default_skin=params.get("skin_reference", "mid"))
    mesh = generator.generate(renumber=None)
    properties = build_rust_properties(generator.numad_mesh_data)
    if cfg["mesh"].get("renumber"):
        mesh.renumber_mesh(algorithm=cfg["mesh"]["renumber"])
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(float(v) for v in cfg["elements"]["span_direction"]), "properties": properties}}
    info = {"describe": generator.describe(), "nodes": int(mesh.node_count), "elements": int(mesh.elements_count), "solid_yaml": str(solid_yaml), "renumber": cfg["mesh"].get("renumber")}
    return mesh, MeshAssembler(mesh, model), info


def tip_reads(npz: Path) -> dict:
    """Reference-axis flap / edge (BeamDyn frame) and rigid-slab rotation extrapolated to z 117, and the last slab, of one field of the straight mesh (cone 0: blade frame = rotor frame), as T26 / T32."""
    import l5tw_t4_run as T4
    import l5tw_t5d_core as C
    import l5tw_t5d_defs as T5D
    import l5tw_t5f_core as F

    mz = np.load(npz)
    sup = np.linalg.norm(mz["U"], axis=1) > 0.0
    kp, _, _ = T4.kp_rows(T5D.BD_MAIN.read_text())
    Xb, Ub = F.blade_frame_fields(mz["X"][sup], mz["U"][sup], 0.0)
    pr = T5D.ours_profiles(Xb, Ub, kp)
    return {"flap_m": C.extrapolate_to(pr["z"], pr["flap"], 117.0), "edge_m": C.extrapolate_to(pr["z"], pr["edge"], 117.0), "slab_twist_deg_z117": C.extrapolate_to(pr["z"], pr["rot_deg"], 117.0),
            "slab_twist_deg_last": float(pr["rot_deg"][-1]), "z_last": float(pr["z"][-1])}


def cmd_proxy(a) -> int:
    """SLURM stage: the static proxy of ``tools/l5tw_t35_static_proxy.py`` (production operator K + K_G + K_SP, centrifugal load, clamped root, MUMPS) on the straight Zhou-configuration N20 mesh,
    solved once per load set: ``o`` = the run's stored nodal mean (closure against the coupled mean), ``s`` = the run's strips through the production projector, then every ``strips_<name>`` of ``zhou_strips.npz`` (``strips`` stage)."""
    import dataclasses
    import time

    import l5_oneway_bd_parity as bp
    import l5tw_t30_delta_split as T30
    import l5tw_t33_twist_diag as T33
    import l5tw_t35_static_proxy as T35
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    from run_s5_oneway import solve_static

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    X5F.build_shell_from_run_case = straight_shell
    X5F.CONE = 0.0  # build_case passes this constant as the cone angle of the mesh it asks for
    case = T35.build_case(SimpleNamespace(run=ZHOU_RUN, snap=T33.DEFAULT_SNAP, strips_from=OUT / "zhou_strips.npz", like=T26_MEANS), stamp)
    z = np.load(OUT / "zhou_strips.npz")
    mesh, asm, order, like, prod, su = case.mesh, case.asm, case.order, case.like, case.prod, case.su
    loads = {"s": case.f_common}
    f_own = np.zeros((mesh.node_count, 3))
    f_own[order] = like["F"]
    loads["o"] = f_own
    for name in [k.removeprefix("strips_") for k in z.files if k.startswith("strips_") and k != "strips_ours_t26"]:
        sc = {k: z[f"strips_{name}"][:, i] for i, k in enumerate(case.src["strip_cols"])}
        f3 = np.zeros((mesh.node_count, 3))
        f3[case.idx] = prod._projector.project(dataclasses.replace(case.res0, Np=sc["Np[N/m]"], Tp=sc["Tp[N/m]"], Mp=sc["Mp[N.m/m]"]))
        loads[name] = f3
    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    stamp(f"K_eff assembled: {asm.dofs_count} dofs, {len(free)} free; mesh {case.info['describe']}")
    doc = {"run": str(ZHOU_RUN), "aeroelast": su.aeroelast_file, "mesh": case.info, "reads": {}, "resultants": {}}
    for name, f3 in loads.items():
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        u = solve_static(asm, K, free, f + f_cf)
        U = np.column_stack([u[d::dpn] for d in range(3)])
        out = OUT / f"proxy_{name}.npz"
        fields = {"X": case.Xc[order], "U": U[order], "F": f3[order], "strips": z["strips"], "strip_cols": z["strip_cols"], "times": z["times"]}
        np.savez(out, **fields)
        pb, r, tw, finfo, _ = T30.f1_field(su, out)
        rec = tip_reads(out)
        rec["prod_twist_raw_last3"] = [float(v) for v in np.asarray(tw)[-3:]]
        rec["tw_ref_last3"] = [float(v) for v in np.asarray(su.tw_ref)[-3:]]
        rec["prod_r_last"] = float(np.asarray(r)[-1])
        rec["force_N"] = [float(v) for v in f3.sum(0)]
        if name == "o":
            rec["vs_coupled_mean_field"] = {"rel_L2_U": float(np.linalg.norm(U[order] - like["U"]) / np.linalg.norm(like["U"])), "max_abs_dU_m": float(np.abs(U[order] - like["U"]).max())}
        doc["reads"][name] = rec
        stamp(f"{name}: {rec}")
    (OUT / "proxy.json").write_text(json.dumps(doc, indent=1))
    stamp("done")
    return 0


BANDS = {"0.2-0.5": (0.2, 0.5), "0.5-0.8": (0.5, 0.8), "0.8-0.95": (0.8, 0.95)}
SPAN_X = [0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95]
SPAN_REFS = {"zhou": "Zhou LL-FVW (red line)", "alm": "ALM-GEBT (circles)", "ours": "ours BEM (run 11781410)", "of_bem": "OpenFAST BEM", "of_olaf": "OpenFAST OLAF"}


def span_curves(of_bem: str, of_olaf: str | None) -> dict:
    """Chord-frame normal force Np_s, tangential force Tp_s [N/m] and AoA [deg] at ``x`` = r/R for every source, all on the grid of the 50 AeroDyn nodes (x = BlSpn / 117)."""
    dig = json.loads((OUT / "zhou_fig10_11.json").read_text())
    means = json.loads((OUT / "means.json").read_text())
    bl = np.array(means[of_bem]["BlSpn"])
    x = bl / L_BLADE
    m = np.load(T26_MEANS, allow_pickle=True)
    cols = [str(c) for c in m["strip_cols"]]
    col = {c: m["strips"][:, i] for i, c in enumerate(cols)}
    xs = (col["r[m]"] - R_HUB) / L_BLADE
    th = np.arctan2(col["Tp[N/m]"], col["Np[N/m]"]) + np.arctan2(col["cd"], col["cl"]) - np.radians(col["alpha[deg]"])
    n_s = col["Np[N/m]"] * np.cos(th) + col["Tp[N/m]"] * np.sin(th)
    t_s = col["Tp[N/m]"] * np.cos(th) - col["Np[N/m]"] * np.sin(th)
    out = {"x": x, "zhou": {"Np": 1e3 * curve_at(dig["fig11a_normal_kN_m"], x), "Tp": 1e3 * curve_at(dig["fig11b_tangential_kN_m"], x), "alpha": curve_at(dig["fig10_aoa_deg"], x)},
           "alm": {"Np": 1e3 * circles_at(dig["fig11a_normal_kN_m"], x), "Tp": 1e3 * circles_at(dig["fig11b_tangential_kN_m"], x), "alpha": circles_at(dig["fig10_aoa_deg"], x)},
           "ours": {"Np": np.interp(x, xs, n_s), "Tp": np.interp(x, xs, t_s), "alpha": np.interp(x, xs, col["alpha[deg]"])}}
    for key, case in (("of_bem", of_bem), ("of_olaf", of_olaf)):
        if case in means:
            sp = means[case]["last"]["span"]
            out[key] = {"Np": np.array(sp["Fn"], float), "Tp": np.array(sp["Ft"], float), "alpha": np.array(sp["Alpha"], float)}
    return out


def cmd_ours_rigid(a) -> int:
    """Our BEM (production settings of the run's own ``case/fluid.yaml``) on the rigid blade, spanwise: the T4 rebuild at the reference radius and twist, one azimuth (tilt 0, uniform inflow)."""
    import l5tw_t30_delta_split as T30
    import l5tw_t33_twist_diag as T33
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    su = T30.Setup(ZHOU_RUN, T33.DEFAULT_SNAP)
    p = object.__new__(BEMFSIParticipant)
    p._blade_aero, p._bem_solver_kwargs, p._ref_r = su.ba, su.kw, su.ba.r.copy()
    solver, _ = p._rebuild_bem_solver(su.ba.r.copy(), su.tw_ref)
    res = solver.compute(su.v, su.rpm, su.pitch, azimuth=0.0)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / "ours_rigid.npz", **{k: np.asarray(getattr(res, k), float) for k in ("r", "Np", "Tp", "alpha", "cl", "cd", "a", "ap")}, thrust_N=res.thrust, power_W=res.power)
    print(f"ours rigid BEM: thrust {res.thrust * 1e-6:.6f} MN, power {res.power * 1e-6:.6f} MW (rigid twin 11780192: 2.544467 MN, 16.395659 MW), aeroelast {su.aeroelast_file}")
    return 0


def span_rigid(of_bem: str, of_olaf: str) -> dict:
    """Rigid-blade spanwise Np_s, Tp_s [N/m], AoA [deg], axial induction: ours BEM (``ours-rigid``), OpenFAST BEM and OLAF; no structure involved.  Our pair is rotated to the chord frame with theta = psi + gamma - alpha."""
    means = json.loads((OUT / "means.json").read_text())
    x = np.array(means[of_bem]["BlSpn"]) / L_BLADE
    o = np.load(OUT / "ours_rigid.npz")
    th = np.arctan2(o["Tp"], o["Np"]) + np.arctan2(o["cd"], o["cl"]) - np.radians(o["alpha"])
    xs = (o["r"] - R_HUB) / L_BLADE
    cur = {"x": x, "ours": {"Np": np.interp(x, xs, o["Np"] * np.cos(th) + o["Tp"] * np.sin(th)), "Tp": np.interp(x, xs, o["Tp"] * np.cos(th) - o["Np"] * np.sin(th)), "alpha": np.interp(x, xs, o["alpha"]),
                                  "AxInd": np.interp(x, xs, o["a"])}}
    for key, case in (("of_bem", of_bem), ("of_olaf", of_olaf)):
        if case in means:
            sp = means[case]["last"]["span"]
            cur[key] = {"Np": np.array(sp["Fn"], float), "Tp": np.array(sp["Ft"], float), "alpha": np.array(sp["Alpha"], float)}
            if sp.get("AxInd") and sp["AxInd"][0] is not None:
                cur[key]["AxInd"] = np.array(sp["AxInd"], float)
    return cur


def band_table(cur: dict, qs: tuple, pairs: tuple) -> tuple[list[str], dict]:
    x = cur["x"]
    bands: dict = {}
    for q in qs:
        for ka, kb in pairs:
            if ka not in cur or kb not in cur or q not in cur[ka] or q not in cur[kb]:
                continue
            for bn, (lo, hi) in BANDS.items():
                sel = (x >= lo) & (x < hi)
                da, db = cur[ka][q][sel], cur[kb][q][sel]
                bands[f"{q}|{ka}-{kb}|{bn}"] = float(np.mean(da - db) if q in ("alpha", "AxInd") else 100 * (da.sum() / db.sum() - 1))
    lines = ["quantity | pair (A-B) | " + " | ".join(BANDS), "---|---|" + "---|" * len(BANDS)]
    for q in qs:
        for ka, kb in pairs:
            if f"{q}|{ka}-{kb}|0.2-0.5" in bands:
                lines.append(f"{q} | {ka}-{kb} | " + " | ".join(f"{bands[f'{q}|{ka}-{kb}|{b}']:+.4f}" for b in BANDS))
    return lines, bands


def cmd_span(a) -> int:
    cur = span_curves(a.of_bem, a.of_olaf)
    x = cur["x"]
    lines = [f"Spanwise chord-frame normal force Np [kN/m], tangential force Tp [kN/m] and AoA [deg]; OpenFAST = {a.of_bem} / {a.of_olaf} (AeroDyn nodes Fn, Ft, Alpha, last revolution); ours = run 11781410 strips rotated to the chord frame with theta from its own alpha, cl, cd.", ""]
    keys = [k for k in SPAN_REFS if k in cur]
    for q, unit in (("Np", 1e-3), ("Tp", 1e-3), ("alpha", 1.0)):
        lines += [f"{q}: r/R | " + " | ".join(SPAN_REFS[k] for k in keys), "---|" + "---|" * len(keys)]
        for xv in SPAN_X:
            i = int(np.argmin(abs(x - xv)))
            lines.append(f"{x[i]:.3f} | " + " | ".join(f"{cur[k][q][i] * unit:.3f}" for k in keys))
        lines.append("")
    bands: dict = {}
    for q in ("Np", "Tp", "alpha"):
        for (ka, kb) in (("ours", "zhou"), ("of_bem", "zhou"), ("of_olaf", "zhou"), ("of_bem", "ours"), ("of_olaf", "of_bem"), ("ours", "alm"), ("alm", "zhou")):
            if ka not in cur or kb not in cur:
                continue
            for bn, (lo, hi) in BANDS.items():
                sel = (x >= lo) & (x < hi)
                da, db = cur[ka][q][sel], cur[kb][q][sel]
                bands[f"{q}|{ka}-{kb}|{bn}"] = float(np.mean(da - db) if q == "alpha" else 100 * (da.sum() / db.sum() - 1))
    lines += ["Band differences (alpha: mean difference in deg; Np / Tp: ratio of the band sums minus 1, %):", "", "quantity | pair (A-B) | " + " | ".join(BANDS), "---|---|" + "---|" * len(BANDS)]
    for q in ("Np", "Tp", "alpha"):
        for pair in ("ours-zhou", "of_bem-zhou", "of_olaf-zhou", "of_bem-ours", "of_olaf-of_bem", "ours-alm", "alm-zhou"):
            if f"{q}|{pair}|0.2-0.5" in bands:
                lines.append(f"{q} | {pair} | " + " | ".join(f"{bands[f'{q}|{pair}|{b}']:+.3f}" for b in BANDS))
    if (OUT / "ours_rigid.npz").exists() and a.rigid_olaf in json.loads((OUT / "means.json").read_text()):
        rig = span_rigid("rigid_ed_bem", a.rigid_olaf)
        rl, rbands = band_table(rig, ("Np", "Tp", "alpha", "AxInd"), (("of_olaf", "of_bem"), ("of_bem", "ours"), ("of_olaf", "ours")))
        lines += ["", f"RIGID blade, no structure (ours BEM; OpenFAST BEM = rigid_ed_bem; OpenFAST OLAF = {a.rigid_olaf}): alpha / AxInd mean difference, Np / Tp ratio of band sums minus 1 [%]:", ""] + rl
        bands.update({f"rigid|{k}": v for k, v in rbands.items()})
    (OUT / f"span{a.tag}.md").write_text("\n".join(lines) + "\n")
    (OUT / f"span{a.tag}.json").write_text(json.dumps({"x": x.tolist(), **{k: {q: v.tolist() for q, v in cur[k].items()} for k in cur if k != "x"}, "bands": bands}))
    print("\n".join(lines[-26:]))
    return 0


ZHOU = {"rigid_thrust": 2.53, "rigid_power": 16.11, "flex_thrust": 2.20, "flex_power": 14.76, "flap": 13.86, "edge": -1.22, "twist": -3.60}  # Table 6 (fixed condition) and Table 4 "Present" row, tests/validation/blade/test_blade_rated_twist.py:76-84
# ours, merged N20, Zhou configuration, gravity ON (run 11782182, logs/l5_twoway/t32/zhou.md) and OFF (run 11781410, logs/l5_twoway/t26/zhou.md); rigid twin 11780192; tip twist = production tip strip, edge / flap = axis read at z 117
OURS = {"on": {"flex_thrust": 2.2721, "flex_power": 15.5773, "flap": 13.9252, "edge": -1.4138, "twist": -3.7663, "twist_slab": -3.2793},
        "off": {"flex_thrust": 2.2734, "flex_power": 15.5923, "flap": 13.9393, "edge": -1.4253, "twist": -3.7655, "twist_slab": -3.2747},
        "rigid_thrust": 2.5445, "rigid_power": 16.3957}


def quantities(thrust_f: float, power_f: float, thrust_r: float, power_r: float, flap: float, edge: float, twist: float) -> dict:
    return {"delta_thrust_pp": 100 * (thrust_f - thrust_r) / thrust_r, "delta_power_pp": 100 * (power_f - power_r) / power_r, "rigid_thrust": thrust_r, "rigid_power": power_r, "flex_power": power_f,
            "flex_thrust": thrust_f, "flap": flap, "edge": edge, "twist": twist}


def source_of(means: dict, flex: str, rigid: str) -> dict | None:
    """Quantities of a flexible / rigid pair of runs (tip deflections only where the flexible run has them: BeamDyn runs)."""
    if flex not in means or rigid not in means:
        return None
    f, r = means[flex]["last"], means[rigid]["last"]
    return quantities(f["thrust_MN"], f["power_MW"], r["thrust_MN"], r["power_MW"], f.get("tip_flap_m"), f.get("tip_edge_m"), f.get("tip_twist_deg"))


def cmd_wake(a) -> int:
    """Rigid blade (ElastoDyn, DT = DTfvw): thrust and power of the last revolution for the BEM and every OLAF wake length / regularisation, with the drift against the revolution before it (a run is settled when
    the drift is small against the differences read) and the simulated time reached.  Percent columns are against ``rigid_ed_bem`` (same deck, BEM)."""
    means = json.loads((OUT / "means.json").read_text())
    ref = means["rigid_ed_bem"]["last"]
    man = json.loads((OUT / "manifest.json").read_text())
    rows = ["| case | wake | panels (rev) | regularisation wing / wake | t_end [s] (tmax) | thrust [MN] | power [MW] | thrust vs BEM [%] | power vs BEM [%] | drift thrust / power [% per rev] |", "|" + "---|" * 10]
    for name in ("rigid_ed_bem", "rigid_ed_w1", "rigid_ed_w2", "rigid_ed_w4", "rigid_ed_w6", "rigid_ed_w8", "rigid_ed_w1z", "rigid_ed_w2z", "rigid_ed_w4z", "rigid_ed_w6z", "rigid_ed_w8z", "rigid_ed_wz"):
        if name not in means:
            continue
        r, pv = means[name]["last"], means[name]["prev"]
        o = man[name].get("olaf")
        wake = f"{o['nNWPanels']} ({o['wake_revolutions']:.1f}); {o['wake_length_D']:.2f} D" if o else "-"
        reg = ("0.7 / 0.4" if name.endswith("z") else f"{OLAF_REG} / {OLAF_REG}") if o else "-"
        rows.append(f"| {name} | {'BEM' if not o else 'OLAF'} | {wake} | {reg} | {means[name]['t_end']:.1f} ({man[name]['tmax']:.0f}) | {r['thrust_MN']:.5f} | {r['power_MW']:.4f} | {100 * (r['thrust_MN'] / ref['thrust_MN'] - 1):+.3f} | "
                    f"{100 * (r['power_MW'] / ref['power_MW'] - 1):+.3f} | {100 * (r['thrust_MN'] / pv['thrust_MN'] - 1):+.3f} / {100 * (r['power_MW'] / pv['power_MW'] - 1):+.3f} |")
    (OUT / "wake.md").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))
    return 0


def cmd_table(a) -> int:
    """The gap to Zhou as a telescoping chain of consecutive sources (each term = row above minus row below, in the unit of the quantity; for the non-pp rows in % of the Zhou value).  Sources: Oon ours gravity on,
    Ooff ours off, B OpenFAST BEM tight (flex_bem / rigid_bem), Bc OpenFAST BEM loose (flex_bem_lc / rigid_bem_lc), Bt the fixed-geometry twin of Bc on ElastoDyn rigid blades (twin_bem / rigid_ed_bem), L the same
    twin and rigid blade with the OLAF wake ``--wake`` (twin_<wake> / rigid_ed_<wake>), Z Zhou.  The tip deflections exist for the BeamDyn sources only."""
    means = json.loads((OUT / "means.json").read_text())
    zhou = quantities(ZHOU["flex_thrust"], ZHOU["flex_power"], ZHOU["rigid_thrust"], ZHOU["rigid_power"], ZHOU["flap"], ZHOU["edge"], ZHOU["twist"])
    ours = {k: quantities(v["flex_thrust"], v["flex_power"], OURS["rigid_thrust"], OURS["rigid_power"], v["flap"], v["edge"], v["twist"]) for k, v in OURS.items() if isinstance(v, dict)}
    src = {"Oon": ours["on"], "Ooff": ours["off"], "B": source_of(means, "flex_bem", "rigid_bem"), "Bc": source_of(means, "flex_bem_lc", "rigid_bem_lc"), "Bt": source_of(means, "twin_bem", "rigid_ed_bem"),
           "L": source_of(means, f"twin_{a.wake}", f"rigid_ed_{a.wake}"), "Z": zhou}
    qs = [("delta_thrust_pp", "flex-minus-rigid thrust [pp of rigid]", "pp"), ("delta_power_pp", "flex-minus-rigid power [pp of rigid]", "pp"), ("rigid_thrust", "rigid thrust [MN]", "rel"),
          ("rigid_power", "rigid power [MW]", "rel"), ("flex_thrust", "flexible thrust [MN]", "rel"), ("flex_power", "flexible power [MW]", "rel"), ("edge", "tip edge [m]", "rel"), ("flap", "tip flap [m]", "rel"),
          ("twist", "tip twist [deg]", "rel")]
    head = ("| quantity | Zhou | ours (gravity on) O | gap O - Z | gravity (O on - off) | structure (ours off - OF BEM tight) | scheme (tight - loose) | fixed geometry (loose coupled - twin) | "
            f"FLUID (BEM - OLAF {a.wake}, same twin) | remainder (OLAF - Zhou) | check |")
    lines = [head, "|" + "---|" * 11]
    rec: dict = {}
    for key, label, kind in qs:
        vals = {k: (v[key] if v else None) for k, v in src.items()}
        order = [k for k in ("Oon", "Ooff", "B", "Bc", "Bt", "L", "Z") if vals[k] is not None]
        scale = 100.0 / abs(vals["Z"]) if kind == "rel" else 1.0
        terms = {f"{x}-{y}": (vals[x] - vals[y]) * scale for x, y in zip(order[:-1], order[1:], strict=True)}
        unit = "pp" if kind == "pp" else "% of Zhou"
        rec[key] = {"values": vals, "terms": terms, "unit": unit}
        cells = [f"{terms[t]:+.3f}" if t in terms else "n/a" for t in ("Oon-Ooff", "Ooff-B", "B-Bc", "Bc-Bt", "Bt-L")]
        last = f"{terms['L-Z']:+.3f}" if "L-Z" in terms else (f"{terms[order[-2] + '-Z']:+.3f} (from {order[-2]})" if len(order) > 1 else "n/a")
        gap = (vals["Oon"] - vals["Z"]) * scale
        lines.append(f"| {label} | {vals['Z']:+.4f} | {vals['Oon']:+.4f} | {gap:+.3f} {unit} | " + " | ".join(cells) + f" | {last} | {sum(terms.values()) - gap:+.0e} |")
    lines += ["", ("Sources: Z Zhou Table 6 / Table 4; ours = merged N20, run 11782182 (gravity on) / 11781410 (off), rigid twin 11780192; OpenFAST (gravity off): tight = flex_bem / rigid_bem (DT 0.01, ModCoupling 3), loose = flex_bem_lc / rigid_bem_lc (ModCoupling 1), "
                   f"twin = twin_bem / rigid_ed_bem (the mean shape of flex_bem_lc on ElastoDyn rigid blades, DT 0.13228), OLAF = twin_{a.wake} / rigid_ed_{a.wake}. Terms are differences of consecutive sources; a term is n/a where a source has no value "
                   "(the twins are rigid structures: no tip deflection), and the last column then runs from the last source that has one.")]
    (OUT / f"table_{a.wake}.md").write_text("\n".join(lines) + "\n")
    (OUT / f"table_{a.wake}.json").write_text(json.dumps(rec, indent=1))
    done = [w for w in ("w1", "w2", "w4", "w4z", "w6", "w6z", "w8", "w8z", "wz") if (OUT / f"table_{w}.json").exists()]  # table.md / table.json = every wake written so far
    (OUT / "table.md").write_text("\n".join(f"**OLAF wake {w}**\n\n{(OUT / f'table_{w}.md').read_text().strip()}\n" for w in done) + "\n")
    (OUT / "table.json").write_text(json.dumps({w: json.loads((OUT / f"table_{w}.json").read_text()) for w in done}, indent=1))
    print("\n".join(lines))
    return 0


def is_complete(means: dict, man: dict, name: str) -> bool:
    """A run is a result only when it reached its TMax (one wake transit + 4 revolutions); a shorter run is a transient and is never read."""
    return name in means and means[name]["t_end"] >= man[name]["tmax"] - 0.2


def cmd_converge(a) -> int:
    """Wake-length series per regularisation set, from ``means.json``: rigid OLAF thrust / power over the BEM (``rigid_ed_<w>`` vs ``rigid_ed_bem``), the flex-minus-rigid delta of the fixed-geometry twin and its FLUID term
    (``twin_bem`` delta minus ``twin_<w>`` delta, pp of rigid; positive = the vortex wake moves the delta toward more negative values), the step to the previous COMPLETE row; TRUNCATED rows (t_end < TMax) are listed with the
    time reached and enter no step.  Then the controls of the twin: coupled run vs twin vs twin built from the coupled OLAF shape (``twinc_<w>``), delta thrust / power."""
    means = json.loads((OUT / "means.json").read_text())
    man = json.loads((OUT / "manifest.json").read_text())
    ref = means["rigid_ed_bem"]["last"]
    delta = lambda f, r: (100 * (means[f]["last"]["thrust_MN"] / means[r]["last"]["thrust_MN"] - 1), 100 * (means[f]["last"]["power_MW"] / means[r]["last"]["power_MW"] - 1))  # noqa: E731
    d_bem = delta("twin_bem", "rigid_ed_bem")
    sets = {"guideline 0.6 / 0.6": ["w1", "w2", "w4", "w6", "w8"], "Zhou 0.7 / 0.4": ["w1z", "w2z", "wz", "w4z", "w6z", "w8z"]}
    rec: dict = {"sets": {}, "controls": {}}
    lines = ["| set | wake | length [D] (panels) | state | rigid thrust vs BEM [%] | rigid power vs BEM [%] | step thrust / power to previous COMPLETE row [pp] | twin delta thrust / power [pp of rigid] | FLUID (BEM - OLAF) thrust / power [pp] | step of FLUID to previous COMPLETE twin [pp] |", "|" + "---|" * 10]
    for label, walks in sets.items():
        prev = prev_f = None
        rows = []
        for w in walks:
            r = f"rigid_ed_{w}"
            if r not in means:
                continue
            o = man[r]["olaf"]
            ok = is_complete(means, man, r)
            rt, rp = 100 * (means[r]["last"]["thrust_MN"] / ref["thrust_MN"] - 1), 100 * (means[r]["last"]["power_MW"] / ref["power_MW"] - 1)
            state = "COMPLETE" if ok else f"TRUNCATED {means[r]['t_end']:.0f} of {man[r]['tmax']:.0f} s"
            step = f"{rt - prev[0]:+.3f} / {rp - prev[1]:+.3f}" if ok and prev else "n/a"
            if ok:
                prev = (rt, rp)
            tw = f"twin_{w}"
            if tw in means and ok and is_complete(means, man, tw):
                dd = delta(tw, r)
                fl = (d_bem[0] - dd[0], d_bem[1] - dd[1])
                fstep = f"{fl[0] - prev_f[0]:+.3f} / {fl[1] - prev_f[1]:+.3f}" if prev_f else "n/a"
                prev_f = fl
                tcell, fcell = f"{dd[0]:+.3f} / {dd[1]:+.3f}", f"{fl[0]:+.3f} / {fl[1]:+.3f}"
            else:
                tcell = fcell = fstep = "no complete twin" if tw not in means else f"twin {means[tw]['t_end']:.0f} of {man[tw]['tmax']:.0f} s"
            lines.append(f"| {label} | {w} | {o['wake_length_D']:.2f} ({o['nNWPanels']}) | {state} | {rt:+.3f} | {rp:+.3f} | {step} | {tcell} | {fcell} | {fstep} |")
            rows.append({"wake": w, "length_D": o["wake_length_D"], "complete": ok, "rigid_thrust_vs_bem_pct": rt, "rigid_power_vs_bem_pct": rp, "t_end": means[r]["t_end"], "tmax": man[r]["tmax"]})
        rec["sets"][label] = rows
    lines += ["", f"BEM twin delta (twin_bem / rigid_ed_bem): thrust {d_bem[0]:+.3f} pp, power {d_bem[1]:+.3f} pp.", "", "Twin controls (delta = flexible minus rigid, pp of rigid; coupled = BeamDyn flexible vs BeamDyn x1e3 rigid, loose, DT 0.01; twin = mean shape of the BEM run on ElastoDyn blades; twinc = mean shape of the coupled OLAF run):", "",
              "| wake | coupled thrust / power | twin thrust / power | twinc thrust / power | twin - coupled [pp] | twinc - coupled [pp] | coupled FLUID (BEM - OLAF) [pp] | twin FLUID [pp] |", "|" + "---|" * 8]
    cb = delta("flex_bem_lc", "rigid_bem_lc")
    lines.append(f"| BEM | {cb[0]:+.3f} / {cb[1]:+.3f} | {d_bem[0]:+.3f} / {d_bem[1]:+.3f} | - | {d_bem[0] - cb[0]:+.3f} / {d_bem[1] - cb[1]:+.3f} | - | - | - |")
    for w in ("w1", "w2"):
        names = {"c": (f"flex_{w}", f"rigid_{w}"), "t": (f"twin_{w}", f"rigid_ed_{w}"), "tc": (f"twinc_{w}", f"rigid_ed_{w}")}
        if not all(is_complete(means, man, n) for n in (names["c"][0], names["c"][1], names["t"][0], names["t"][1])):
            continue
        c, t = delta(*names["c"]), delta(*names["t"])
        tc = delta(*names["tc"]) if all(is_complete(means, man, n) for n in names["tc"]) else None
        tcs = f"{tc[0]:+.3f} / {tc[1]:+.3f}" if tc else "not run"
        tcd = f"{tc[0] - c[0]:+.3f} / {tc[1] - c[1]:+.3f}" if tc else "not run"
        lines.append(f"| OLAF {w} | {c[0]:+.3f} / {c[1]:+.3f} | {t[0]:+.3f} / {t[1]:+.3f} | {tcs} | {t[0] - c[0]:+.3f} / {t[1] - c[1]:+.3f} | {tcd} | {cb[0] - c[0]:+.3f} / {cb[1] - c[1]:+.3f} | {d_bem[0] - t[0]:+.3f} / {d_bem[1] - t[1]:+.3f} |")
        rec["controls"][w] = {"coupled": c, "twin": t, "twinc": tc, "coupled_bem": cb, "twin_bem": d_bem}
    if (OUT / "proxy.json").exists():  # our shell under the twin loads (proxy stage): tip reads BEM -> OLAF, production twist = -(raw tip-strip rotation - reference) in deg
        reads = json.loads((OUT / "proxy.json").read_text())["reads"]
        tw = lambda k: -float(np.degrees(reads[k]["prod_twist_raw_last3"][-1] - reads[k]["tw_ref_last3"][-1]))  # noqa: E731
        lines += ["", "Our shell under the twin loads (static proxy; BEM -> OLAF changes of the tip reads; the twins are the BEM-run shape; wakes not in the list have no complete twin / proxy yet):", "",
                  "| loads | flap [m] | edge [m] | production twist [deg] | flap vs BEM [m] | edge vs BEM [m] | twist vs BEM [deg] |", "|" + "---|" * 7]
        for k in ("bem", "w1", "w2", "w4", "w6", "w8", "wz", "w4z", "w6z", "w8z"):
            r = reads.get(f"of_twin_{k}")
            if r:
                b = reads["of_twin_bem"]
                lines.append(f"| twin_{k} | {r['flap_m']:.4f} | {r['edge_m']:+.4f} | {tw(f'of_twin_{k}'):+.3f} | {r['flap_m'] - b['flap_m']:+.4f} | {r['edge_m'] - b['edge_m']:+.4f} | {tw(f'of_twin_{k}') - tw('of_twin_bem'):+.3f} |")
    (OUT / "converge.md").write_text("\n".join(lines) + "\n")
    (OUT / "converge.json").write_text(json.dumps(rec, indent=1))
    print("\n".join(lines))
    return 0


def cmd_scan(a) -> int:
    """The OLAF regularisation scan at 6 D (README section 13): for every point of ``scan_points`` the rigid thrust / power over the BEM (``rigid_ed_<key>`` vs ``rigid_ed_bem``) and the tip flap of our shell under the twin
    loads (``proxy.json`` ``of_twin_<key>`` vs ``of_twin_bem``), as effects toward Zhou (``effect_rigid`` / ``effect_flap``), the wake allowance from the measured 6 D -> 8 D steps of the two cited sets, then ``scan_verdict`` per row,
    the 2 x 2 split guideline -> Zhou, the crossing along the wake factor and, for information, the twin FLUID term of the flex-minus-rigid delta.  A point enters only with a COMPLETE run (t_end >= TMax - 0.2 s)."""
    means = json.loads((OUT / "means.json").read_text())
    man = json.loads((OUT / "manifest.json").read_text())
    reads = json.loads((OUT / "proxy.json").read_text())["reads"] if (OUT / "proxy.json").exists() else {}
    ref = means["rigid_ed_bem"]["last"]
    pts = scan_points()

    def rigid(key: str, q: str) -> float | None:
        n = f"rigid_ed_{key}"
        return effect_rigid(means[n]["last"][q], ref[q]) if is_complete(means, man, n) else None

    def flap(key: str) -> float | None:
        r, b = reads.get(f"of_twin_{key}"), reads.get("of_twin_bem")
        return effect_flap(r["flap_m"], b["flap_m"]) if r and b and is_complete(means, man, f"twin_{key}") else None

    eff = {"rigid_thrust": {p["key"]: rigid(p["key"], "thrust_MN") for p in pts}, "rigid_power": {p["key"]: rigid(p["key"], "power_MW") for p in pts}, "tip_flap": {p["key"]: flap(p["key"]) for p in pts}}
    eff8 = {"rigid_thrust": {k: rigid(k, "thrust_MN") for k in ("w8", "w8z")}, "rigid_power": {k: rigid(k, "power_MW") for k in ("w8", "w8z")}, "tip_flap": {k: flap(k) for k in ("w8", "w8z")}}
    gaps, units = scan_gaps(), {"rigid_thrust": "% of BEM", "rigid_power": "% of BEM", "tip_flap": "m"}
    rec: dict = {"wake_D": SCAN_D, "points": pts, "effects": eff, "effects_8D": eff8, "rows": {}}
    lines = ["| point | wing / wake factor | role | state | rigid thrust over BEM [%] | rigid power over BEM [%] | tip flap OLAF - BEM [m] | effect thrust [%] | effect power [%] | effect flap [m] | twin FLUID delta thrust / power [pp] |", "|" + "---|" * 11]
    d_bem = (100 * (means["twin_bem"]["last"]["thrust_MN"] / ref["thrust_MN"] - 1), 100 * (means["twin_bem"]["last"]["power_MW"] / ref["power_MW"] - 1)) if "twin_bem" in means else None
    fmt = lambda v, f: "n/a" if v is None else format(v, f)  # noqa: E731
    neg = lambda v: None if v is None else -v  # noqa: E731
    for p in pts:
        k = p["key"]
        done = [is_complete(means, man, f"rigid_ed_{k}"), is_complete(means, man, f"twin_{k}")]
        state = "COMPLETE" if all(done) else ("rigid done, twin missing" if done[0] else "twin done, rigid missing" if done[1] else "not complete")
        if all(done) and d_bem:
            tw, rg = means[f"twin_{k}"]["last"], means[f"rigid_ed_{k}"]["last"]
            fluid = f"{d_bem[0] - 100 * (tw['thrust_MN'] / rg['thrust_MN'] - 1):+.3f} / {d_bem[1] - 100 * (tw['power_MW'] / rg['power_MW'] - 1):+.3f}"
        else:
            fluid = "n/a"
        lines.append(f"| {k} | {p['wing']} / {p['wake']} | {p['role']} | {state} | {fmt(neg(eff['rigid_thrust'][k]), '+.3f')} | {fmt(neg(eff['rigid_power'][k]), '+.3f')} | {fmt(neg(eff['tip_flap'][k]), '+.4f')} | "
                     f"{fmt(eff['rigid_thrust'][k], '+.3f')} | {fmt(eff['rigid_power'][k], '+.3f')} | {fmt(eff['tip_flap'][k], '+.4f')} | {fluid} |")
    lines += ["", "Effects are positive when BEM -> OLAF moves ours toward Zhou. Rule and gaps: README 13.4.", "", "| row | gap | allowance w (6 -> 8 D, cited sets) | verdict | reason | spread | spread / gap | plateau e* | within w of the gap | 2 x 2 guideline -> Zhou: wake only / wing only / interaction | crossing (WakeRegFactor, wing 0.6, interpolated) |", "|" + "---|" * 11]
    for row, label in (("rigid_thrust", "rigid thrust"), ("rigid_power", "rigid power"), ("tip_flap", "tip flap")):
        have8 = None not in (eff8[row]["w8"], eff8[row]["w8z"], eff[row]["w6"], eff[row]["w6z"])
        w = wake_allowance([eff8[row]["w8"] - eff[row]["w6"], eff8[row]["w8z"] - eff[row]["w6z"]]) if have8 else None
        v = scan_verdict(gaps[row], eff[row], w) if w is not None else {"verdict": "INCOMPLETE", "missing": ["8 D rows of the cited sets"], "reason": "the 6 D / 8 D rows of the cited sets are missing"}
        rec["rows"][row] = v | {"unit": units[row]}
        if v["verdict"] == "INCOMPLETE":
            lines.append(f"| {label} | {gaps[row]:+.4f} | {fmt(w, '.4f')} | INCOMPLETE | missing {v['missing']} | | | | | | |")
            continue
        fs, cx = factorial_split(eff[row]), crossing(eff[row], gaps[row])
        rec["rows"][row] |= {"factorial": fs, "crossing_wake_factor": cx}
        lines.append(f"| {label} | {gaps[row]:+.4f} | {w:.4f} | {v['verdict']} | {v['reason']} | {v['spread']:.4f} | {v['spread_over_gap']:.2f} | {fmt(v['e_star'], '+.4f')} | {', '.join(v['within']) or 'none'} | "
                     f"{fs['wake_only']:+.4f} / {fs['wing_only']:+.4f} / {fs['interaction']:+.4f} | {'none in range' if cx is None else f'{cx:.3f}'} |")
    (OUT / "scan.md").write_text("\n".join(lines) + "\n")
    (OUT / "scan.json").write_text(json.dumps(rec, indent=1))
    print("\n".join(lines))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# Coupled flexible OLAF at 8 D (README section 14): pre-set readings.  Pure functions.
# ---------------------------------------------------------------------------------------------------------------
OFFSET_ALLOWANCE = (1.39, 1.22)  # largest twin-vs-coupled offsets of README 12.3 (twinc, 1 D), thrust / power [pp]: the allowances the L116 verdicts used


def offset_reading(o8: float | None, refs: list[float], allowance: float) -> str:
    """README 14.3 for one component: CONSTANT if the offset at 8 D lies inside the span of the 1 D / 2 D offsets (inclusive); NOT CONSTANT, INSIDE THE L116 ALLOWANCE if it is outside the span, has the sign of
    the references and |o8| <= allowance; otherwise ALLOWANCE EXCEEDED.  No tolerance."""
    if o8 is None or not refs:
        return "NOT READ"
    if min(refs) - EPS <= o8 <= max(refs) + EPS:
        return "CONSTANT"
    if o8 * refs[0] > 0 and abs(o8) <= allowance + EPS:
        return "NOT CONSTANT, INSIDE THE L116 ALLOWANCE"
    return "ALLOWANCE EXCEEDED"


def coupled_gaps() -> dict[str, float]:
    """Gaps ours (gravity on) - Zhou in the explaining direction (positive), README 12.5 / 14.4: flexible-minus-rigid thrust / power [pp], flexible power [% of Zhou], tip flap / edge / twist [m, m, deg]."""
    o = OURS["on"]
    ours = quantities(o["flex_thrust"], o["flex_power"], OURS["rigid_thrust"], OURS["rigid_power"], o["flap"], o["edge"], o["twist"])
    zhou = quantities(ZHOU["flex_thrust"], ZHOU["flex_power"], ZHOU["rigid_thrust"], ZHOU["rigid_power"], ZHOU["flap"], ZHOU["edge"], ZHOU["twist"])
    return {"delta_thrust": ours["delta_thrust_pp"] - zhou["delta_thrust_pp"], "delta_power": ours["delta_power_pp"] - zhou["delta_power_pp"],
            "flex_power": 100 * (ours["flex_power"] - zhou["flex_power"]) / zhou["flex_power"], "tip_flap": o["flap"] - ZHOU["flap"], "tip_edge": ZHOU["edge"] - o["edge"], "tip_twist": ZHOU["twist"] - o["twist"]}


def coupled_term(kind: str, bem: float, olaf: float) -> float:
    """Coupled BEM -> OLAF term of a row in the explaining direction (positive = moves ours toward Zhou), README 14.4: delta rows BEM minus OLAF delta [pp]; flexible power 100 (BEM - OLAF) / P_Zhou [% of Zhou];
    tip flap bem - olaf (lowered), tip edge and tip twist olaf - bem (raised) [m, m, deg].  KeyError for any other kind."""
    return {"delta": lambda: bem - olaf, "flex_power": lambda: 100 * (bem - olaf) / ZHOU["flex_power"], "tip_flap": lambda: bem - olaf, "tip_edge": lambda: olaf - bem, "tip_twist": lambda: olaf - bem}[kind]()


def coupled_verdict(gap: float, terms: dict[str, float | None]) -> dict:
    """The rule of README 14.4 for one row (gap > 0): DOES = the term reaches the gap in EVERY set (an overshoot reaches; the share term / gap is reported); DOES NOT = the larger term is below the gap (every
    wrong direction included); NOT DECIDED = one set reaches and the other does not.  INCOMPLETE if a set has no term.  No allowance, no tolerance."""
    missing = [k for k, v in terms.items() if v is None]
    if missing:
        return {"verdict": "INCOMPLETE", "missing": missing, "reason": "a set has no complete run"}
    share = {k: v / gap for k, v in terms.items()}
    reach = [k for k, v in terms.items() if v >= gap - EPS]
    if len(reach) == len(terms):
        return {"verdict": "DOES", "share": share, "reason": "every set reaches the gap"}
    if not reach:
        return {"verdict": "DOES NOT", "share": share, "reason": "the larger term is below the gap"}
    return {"verdict": "NOT DECIDED", "share": share, "reason": f"one set ({', '.join(reach)}) reaches the gap and the other does not"}


def cmd_coupled(a) -> int:
    """README 14: the coupled flexible OLAF at 8 D read with the pre-set rules: (i) the twin-vs-coupled offset against its 1 D / 2 D values (``offset_reading``), (ii) the S17 rows that used the L116 allowance,
    restated with the coupled fluid term (``coupled_verdict``), the tip reads next to the proxy.  A run enters only if COMPLETE (t_end >= TMax - 0.2 s); a missing run gives INCOMPLETE / NOT READ, never a number."""
    means = json.loads((OUT / "means.json").read_text())
    man = json.loads((OUT / "manifest.json").read_text())
    ok = lambda *names: all(is_complete(means, man, n) for n in names)  # noqa: E731
    L = lambda n: means[n]["last"]  # noqa: E731
    delta = lambda f, r: (100 * (L(f)["thrust_MN"] / L(r)["thrust_MN"] - 1), 100 * (L(f)["power_MW"] / L(r)["power_MW"] - 1))  # noqa: E731
    off = lambda w: tuple(t - c for t, c in zip(delta(f"twin_{w}", f"rigid_ed_{w}"), delta(f"flex_{w}", f"rigid_ed_{w}"), strict=True)) if ok(f"twin_{w}", f"flex_{w}", f"rigid_ed_{w}") else None  # noqa: E731
    refs = [o for o in (off("w1"), off("w2")) if o]
    rec: dict = {"offset": {}, "rows": {}, "tips": {}, "gaps": coupled_gaps()}
    lines = ["| set | wake | o thrust [pp] | o power [pp] | reading thrust | reading power |", "|" + "---|" * 6]
    for label, w in (("1 D guideline", "w1"), ("2 D guideline", "w2"), ("8 D guideline", "w8"), ("8 D Zhou's set (guideline span applied)", "w8z")):
        o = off(w)
        rd = [offset_reading(o[i] if o else None, [r[i] for r in refs], OFFSET_ALLOWANCE[i]) if w in ("w8", "w8z") else "reference" for i in (0, 1)]
        rec["offset"][w] = {"o": o, "reading": rd}
        lines.append(f"| {label} | {w} | {fmt_pp(o, 0)} | {fmt_pp(o, 1)} | {rd[0]} | {rd[1]} |")
    lines += ["", "| row | gap | term guideline 8 D | term Zhou's set 8 D | verdict | reason | share of gap (guideline / Zhou) | L116 verdict (README 12.5) |", "|" + "---|" * 8]
    l116 = {"delta_thrust": "DOES NOT", "delta_power": "DOES NOT", "flex_power": "DOES NOT", "tip_flap": "NOT DECIDED", "tip_edge": "DOES NOT", "tip_twist": "DOES NOT"}
    bem = {"flex": "flex_bem_lc", "rigid": "rigid_bem_lc"}
    for row, label in (("delta_thrust", "flex-minus-rigid thrust"), ("delta_power", "flex-minus-rigid power"), ("flex_power", "flexible power"), ("tip_flap", "tip flap"), ("tip_edge", "tip edge"), ("tip_twist", "tip twist")):
        terms: dict[str, float | None] = {}
        for w in ("w8", "w8z"):
            f, r = f"flex_{w}", f"rigid_ed_{w}"
            if not ok(f, r, bem["flex"], bem["rigid"]):
                terms[w] = None
            elif row.startswith("delta"):
                i = 0 if row.endswith("thrust") else 1
                terms[w] = coupled_term("delta", delta(bem["flex"], bem["rigid"])[i], delta(f, r)[i])
            elif row == "flex_power":
                terms[w] = coupled_term("flex_power", L(bem["flex"])["power_MW"], L(f)["power_MW"])
            else:
                key = {"tip_flap": "tip_flap_m", "tip_edge": "tip_edge_m", "tip_twist": "tip_twist_deg"}[row]
                terms[w] = coupled_term(row, L(bem["flex"])[key], L(f)[key])
        v = coupled_verdict(rec["gaps"][row], terms)
        rec["rows"][row] = v | {"terms": terms, "gap": rec["gaps"][row], "l116": l116[row]}
        sh = " / ".join("n/a" if t is None else f"{100 * t / rec['gaps'][row]:+.0f} %" for t in terms.values())
        chg = "" if v["verdict"] in ("INCOMPLETE", l116[row]) else " CHANGED"
        lines.append(f"| {label} | {rec['gaps'][row]:+.4f} | {fmt_pp(tuple(terms.values()), 0, 4)} | {fmt_pp(tuple(terms.values()), 1, 4)} | {v['verdict']}{chg} | {v['reason']} | {sh} | {l116[row]} |")
    (OUT / "coupled.md").write_text("\n".join(lines) + "\n")
    (OUT / "coupled.json").write_text(json.dumps(rec, indent=1))
    print("\n".join(lines))
    return 0


def fmt_pp(vals, i: int, nd: int = 3) -> str:
    return "n/a" if vals is None or vals[i] is None else f"{vals[i]:+.{nd}f}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("decks")
    p.add_argument("--only", nargs="*")
    p.set_defaults(fn=cmd_decks)
    p = sub.add_parser("means")
    p.set_defaults(fn=cmd_means)
    p = sub.add_parser("wake")
    p.set_defaults(fn=cmd_wake)
    p = sub.add_parser("table")
    p.add_argument("--wake", default="w2", help="OLAF wake of the twin / rigid pair: w1, w2 or wz")
    p.set_defaults(fn=cmd_table)
    p = sub.add_parser("converge")
    p.set_defaults(fn=cmd_converge)
    p = sub.add_parser("scan")
    p.set_defaults(fn=cmd_scan)
    p = sub.add_parser("coupled")
    p.set_defaults(fn=cmd_coupled)
    p = sub.add_parser("span")
    p.add_argument("--of-bem", default="flex_bem_lc")
    p.add_argument("--of-olaf", default="flex_w4")
    p.add_argument("--rigid-olaf", default="rigid_ed_w2")
    p.add_argument("--tag", default="", help="suffix of the output files span<tag>.md / .json")
    p.set_defaults(fn=cmd_span)
    p = sub.add_parser("ours-rigid")
    p.set_defaults(fn=cmd_ours_rigid)
    p = sub.add_parser("proxy")
    p.set_defaults(fn=cmd_proxy)
    p = sub.add_parser("strips")
    p.set_defaults(fn=cmd_strips)
    p = sub.add_parser("digitise")
    p.set_defaults(fn=cmd_digitise)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
