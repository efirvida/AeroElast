"""Per-blade configuration of the L3 cross-model harness (odd/tasks/l3-cross-model-multiblade.md, T6, S3).

One ``Blade`` entry per official turbine (``iea15``, ``iea22``, ``iea34``) carries everything the cross-model tools used to
hard-wire for IEA-15: the windIO yaml, the OpenFAST decks (BeamDyn, ElastoDyn), the rated rotor speed, the hub radius, the blade
length, the S-7 band, the BeamDyn-deck reference numbers and the S-2 load scaling.  The tools take ``--blade {iea15,iea22,iea34}``
and ``--chord-divisions N`` and write to ``logs/l3xm/<blade>/N<N>/<channel>/`` (``channel_dir``).

Nothing here touches the file system or the environment at import time (stdlib only, pure functions): the tools and the unit tests
(``tools/tests/test_l3xm_blade.py``) import it freely.

TODO convention
---------------
A value that could not be sourced is ``None`` and its field name appears in ``Blade.todo`` with the reason; ``Blade.require(field)``
raises ``MissingBladeInput`` (carrying that reason) instead of letting a tool run on a guess.  A value that exists but is provisional
(taken from an earlier campaign, not re-measured by this harness) is filled and also listed in ``todo`` with what is missing;
``Blade.open_todos()`` returns them all, and every tool prints them next to its result.

S-2 load scaling (S5, user L3)
------------------------------
``scaled_s2_loads`` returns, per load case, the load that gives on blade X the same BeamDyn-deck tip deflection / blade length as the
IEA-15 nominal load (gravity, 1 MN tip force, 5 kN/m) gives on IEA-15.  The deck is linear in the load, so one deck response per unit
of the IEA-15 nominal load is enough.  Gravity is scaled as an acceleration multiplier (a body-force factor, not a physical g).
"""

from __future__ import annotations

import math
import os
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT_ROOT = REPO / "logs" / "l3xm"
BLADES = ("iea15", "iea22", "iea34")
LCS = ("LC1", "LC2", "LC3", "LC4")

#: S-2 nominal loads of the IEA-15 v2 test (tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py)
GRAVITY_MS2 = 9.81
TIP_FORCE_N = 1.0e6
DISTRIB_Q_NM = 5.0e3
N_SLICES = 60
#: per load case: name, kind, dominant tip component in the shell frame (0 = x, 1 = y), nominal magnitude and its unit
S2_CASES = {
    "LC1": {"name": "LC1_gravity", "kind": "gravity", "comp": 1, "nominal": GRAVITY_MS2, "unit": "m/s^2"},
    "LC2": {"name": "LC2_tip_flap", "kind": "tip", "comp": 1, "nominal": TIP_FORCE_N, "unit": "N"},
    "LC3": {"name": "LC3_tip_edge", "kind": "tip", "comp": 0, "nominal": TIP_FORCE_N, "unit": "N"},
    "LC4": {"name": "LC4_distributed", "kind": "distributed", "comp": 1, "nominal": DISTRIB_Q_NM, "unit": "N/m"},
}


class MissingBladeInput(RuntimeError):
    """A blade configuration value that is still a TODO (carries the reason)."""


@dataclass(frozen=True)
class Blade:
    key: str
    label: str
    yaml: Path
    windio_version: str
    blade_length_m: float                      # reference-axis z extent of the yaml (= z_tip of the shell mesh)
    rated_rpm: float
    hub_radius_m: float                        # printed / documented only: the shell runs with rotation_center 0 (S-4 test)
    s7_band: tuple[float, float]               # fractions of z_tip (S-1 and S-7 share it)
    s7_z_cut_m: float | None                   # razor-tip cut of the BD deck GJ integral (IEA-15 111.2 m); None = no cut (outside the band, no effect on it)
    bd_primary: Path                           # BeamDyn primary file (reference-axis key points, order, members)
    bd_blade: Path                             # BeamDyn blade file (the 6x6 deck)
    ed_blade: Path | None                      # ElastoDyn blade file (distributions)
    ed_case: Path | None                       # dir with case.fst + ed.dat: v5-format ElastoDyn-only harness (T1)
    bd_modal_ed_dat: Path | None               # ed.dat used by the OpenFAST BeamDyn modal harness (T2 modal)
    bd_modal_case: Path | None                 # ready-made BeamDyn modal case dir (bd.dat, case.fst, ed.dat); None = build from the decks
    bd_modes_parked: Mapping[str, float] | None
    bd_modes_rated: Mapping[str, float] | None
    bd_mass_kg: float | None
    bd_static_nominal: Mapping[str, float] | None   # tip deflection of the BD deck at the IEA-15 nominal load [m], per LC (linear)
    xlsx_mass_kg: float | None                 # other official source of the blade mass (printed cross-check only)
    sonata: Mapping[str, Mapping[str, object]] | None   # variant -> {"sources": (dirs,), "sections": json, "status": ...}
    s2_factors: Mapping[str, float] | None     # per LC multiplier of the nominal S-2 load (None until T7 sets it)
    todo: Mapping[str, str] = field(default_factory=dict)
    notes: Mapping[str, str] = field(default_factory=dict)

    def require(self, name: str):
        """The value of ``name``; ``MissingBladeInput`` with the TODO reason when it is not available."""
        value = getattr(self, name)
        if value is None:
            raise MissingBladeInput(f"{self.key}: {name} is a TODO - {self.todo.get(name, 'not configured')}")
        return value

    def open_todos(self) -> dict[str, str]:
        return dict(self.todo)

    # --- derived paths -------------------------------------------------------------------------------------------
    def bd_primary_path(self) -> Path:
        """BeamDyn primary file; ``L3XM_BD_GEOMETRY_<KEY>`` (and, for iea15, the legacy ``L3XM_BD_GEOMETRY``) override it."""
        for name in (f"L3XM_BD_GEOMETRY_{self.key.upper()}", "L3XM_BD_GEOMETRY" if self.key == "iea15" else None):
            if name and os.environ.get(name):
                return Path(os.environ[name])
        return self.bd_primary

    def s2_load_specs(self, factors: Mapping[str, float] | None = None) -> dict[str, dict]:
        """Shell load dicts of the four S-2 cases (the format of ``tests/validation/blade/v2`` ``_TIP_CASES`` /
        ``tools/run_s2_static_cases.run_shell_case``), the nominal loads times ``factors`` (default: this blade's ``s2_factors``)."""
        f = dict(self.require("s2_factors") if factors is None else factors)
        return shell_loads(f)


# ----------------------------------------------------------------------------------------------------------------------
def shell_loads(factors: Mapping[str, float]) -> dict[str, dict]:
    """``{lc: {name, type, value, comp, [distribution, n_slices]}}`` for the load multipliers ``factors`` (one per LC)."""
    missing = [lc for lc in LCS if lc not in factors]
    if missing:
        raise ValueError(f"load multipliers missing for {missing}")
    for lc in LCS:
        if not (math.isfinite(factors[lc]) and factors[lc] > 0.0):
            raise ValueError(f"{lc}: load multiplier must be positive and finite, got {factors[lc]!r}")
    g, ft, q = (GRAVITY_MS2 * factors["LC1"], TIP_FORCE_N * factors["LC2"], DISTRIB_Q_NM * factors["LC4"])
    return {
        "LC1": {"name": "LC1_gravity", "type": "gravity", "value": (0.0, -g, 0.0), "comp": 1},
        "LC2": {"name": "LC2_tip_flap", "type": "tip", "value": (0.0, ft, 0.0), "distribution": "arc", "comp": 1},
        "LC3": {"name": "LC3_tip_edge", "type": "tip", "value": (TIP_FORCE_N * factors["LC3"], 0.0, 0.0), "distribution": "arc", "comp": 0},
        "LC4": {"name": "LC4_distributed", "type": "distributed", "value": (0.0, q, 0.0), "n_slices": N_SLICES, "distribution": "area", "comp": 1},
    }


def scaled_s2_loads(bd_response: Mapping[str, float], blade_length_m: float, *,
                    ref_response: Mapping[str, float] | None = None, ref_length_m: float | None = None) -> dict[str, dict]:
    """S5: the S-2 load of a blade whose BD deck tip deflection / length equals the IEA-15 one, per load case.

    ``bd_response[lc]``: tip deflection [m] of the blade's BeamDyn deck under the IEA-15 NOMINAL load of ``lc`` (gravity 9.81 m/s^2,
    1 MN tip force, 5 kN/m; the BD driver's small-load response divided by the scale, i.e. ``linear_shell_uy_m`` / ``ux_m`` of
    ``tools/bd_static_reference.py``).  ``ref_response`` / ``ref_length_m`` default to the IEA-15 deck values and 117.0 m.

    Linearity makes the multiplier ``f = (|u15| / L15) / (|u_X| / L_X)``; the scaled load is ``f`` times the nominal one.  Returned per LC:
    ``factor``, ``load`` (absolute, in ``unit``), ``unit``, ``target_fraction`` (|u|/L of IEA-15), ``expected_bd_tip_m`` (= f u_X,
    the deck deflection the scaled load should give, signed as ``bd_response``).  The sign of the response is kept, never the load's
    direction changed: the multiplier is a positive magnitude.
    """
    ref = IEA15.bd_static_nominal if ref_response is None else ref_response
    l_ref = IEA15.blade_length_m if ref_length_m is None else ref_length_m
    if not (math.isfinite(blade_length_m) and blade_length_m > 0.0 and math.isfinite(l_ref) and l_ref > 0.0):
        raise ValueError("blade lengths must be positive and finite")
    out = {}
    for lc in LCS:
        if lc not in bd_response or lc not in ref:
            raise ValueError(f"{lc}: deck response missing")
        u_x, u_ref = float(bd_response[lc]), float(ref[lc])
        if not (math.isfinite(u_x) and math.isfinite(u_ref)) or u_x == 0.0 or u_ref == 0.0:
            raise ValueError(f"{lc}: deck responses must be finite and non-zero (blade {u_x!r}, IEA-15 {u_ref!r})")
        target = abs(u_ref) / l_ref
        factor = target * blade_length_m / abs(u_x)
        spec = S2_CASES[lc]
        out[lc] = {"factor": factor, "load": spec["nominal"] * factor, "unit": spec["unit"], "target_fraction": target,
                   "expected_bd_tip_m": factor * u_x}
    return out


def bd_response_from_results(results: Mapping[str, Mapping[str, float]]) -> dict[str, float]:
    """``{LC: dominant tip deflection [m]}`` from ``tools/bd_static_reference.py`` ``result.json`` records (``linear_shell_uy_m`` for
    LC1/LC2/LC4, ``linear_shell_ux_m`` for LC3: the components of the S-2 test)."""
    comp = {lc: ("linear_shell_ux_m" if S2_CASES[lc]["comp"] == 0 else "linear_shell_uy_m") for lc in LCS}
    return {lc: float(results[lc][comp[lc]]) for lc in LCS}


# ----------------------------------------------------------------------------------------------------------------------
def channel_dir(blade: str, n_chord: int, channel: str, out_root: Path | str | None = None) -> Path:
    """``<out_root>/<blade>/N<N>/<channel>`` (default root ``logs/l3xm``); a pure path, the caller creates it."""
    if blade not in BLADES:
        raise ValueError(f"unknown blade {blade!r}; choose from {BLADES}")
    n = int(n_chord)
    if n != n_chord or n < 1:
        raise ValueError(f"chord divisions must be a positive integer, got {n_chord!r}")
    return Path(DEFAULT_OUT_ROOT if out_root is None else out_root) / blade / f"N{n}" / channel


def big_dir(blade: str, n_chord: int) -> Path:
    """Scratch directory (outside the repository) for the npz fields and modes of a run; ``$SCRATCH`` read at call time."""
    return Path(os.environ.get("SCRATCH", "/tmp")) / "tmp" / "l3xm" / blade / f"N{int(n_chord)}"


@dataclass(frozen=True)
class Run:
    """One (blade, chord divisions) run: where its results go and which configuration it reads.  Building it creates nothing."""

    blade: Blade
    n: int
    out_root: Path | None = None

    @classmethod
    def from_args(cls, args) -> Run:
        return cls(get_blade(args.blade), int(args.chord_divisions), None if args.out_root is None else Path(args.out_root))

    def dir(self, channel: str) -> Path:
        return channel_dir(self.blade.key, self.n, channel, self.out_root)

    def make(self, channel: str) -> Path:
        """``dir(channel)`` after creating it (call from a tool's ``main``, never at import)."""
        d = self.dir(channel)
        d.mkdir(parents=True, exist_ok=True)
        return d

    def big(self, create: bool = False) -> Path:
        d = big_dir(self.blade.key, self.n)
        if create:
            d.mkdir(parents=True, exist_ok=True)
        return d


def get_blade(key: str) -> Blade:
    try:
        return REGISTRY[key]
    except KeyError:
        raise ValueError(f"unknown blade {key!r}; choose from {BLADES}") from None


def add_blade_args(ap) -> None:
    """``--blade`` / ``--chord-divisions`` / ``--out-root`` for the tools' argparse parsers."""
    ap.add_argument("--blade", choices=BLADES, default="iea15", help="blade configuration (default iea15)")
    ap.add_argument("--chord-divisions", type=int, default=20, metavar="N", help="chord-scaled gmsh N of the shell mesh (default 20); names the output directory")
    ap.add_argument("--out-root", default=None, help="output root (default logs/l3xm); results go to <root>/<blade>/N<N>/<channel>/")


def print_todos(blade: Blade) -> None:
    for name, reason in sorted(blade.open_todos().items()):
        print(f"[TODO {blade.key}] {name}: {reason}", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
_P7 = Path("logs/l3v2/p7n71")
IEA15 = Blade(
    key="iea15", label="IEA 15 MW (240 m)",
    yaml=REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", windio_version="2.0",
    blade_length_m=117.0, rated_rpm=7.56, hub_radius_m=3.97, s7_band=(0.2, 0.85), s7_z_cut_m=111.2,
    bd_primary=Path("/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn.dat"),
    bd_blade=REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat",
    ed_blade=REPO / "tests/IEA15MW/of_bd_modal/ed_blade.dat",     # byte-identical to the official ElastoDyn blade file (sha256 d36381fc...)
    ed_case=REPO / "tests/IEA15MW/of_bd_modal/ed_0",
    bd_modal_ed_dat=REPO / "tests/IEA15MW/of_bd_modal/bp20_0/ed.dat",
    bd_modal_case=REPO / "tests/IEA15MW/of_bd_modal/bp20_0",
    bd_modes_parked={"1F": 0.507082680, "1E": 0.693376286, "2F": 1.480900161, "2E": 2.136559808},
    bd_modes_rated={"1F": 0.532003414, "1E": 0.699413448, "2F": 1.508057474},
    bd_mass_kg=66996.9,
    bd_static_nominal={"LC1": -2.231483, "LC2": 82.273278, "LC3": 34.469441, "LC4": 9.062631},
    xlsx_mass_kg=67921.0,
    sonata={
        "adh": {"sources": (_P7 / "sonata", _P7 / "sonata_extra"), "sections": _P7 / "sections/sonata_yaml.json"},
        "noadh": {"sources": (_P7 / "sonata_noadh",), "sections": _P7 / "sections/sonata_noadh.json"},
    },
    s2_factors=dict.fromkeys(LCS, 1.0),
    todo={"bd_primary": "lives in the OpenFAST deck checkout outside the repository (ofruns/OpenFAST/IEA-15-240-RWT); override with L3XM_BD_GEOMETRY"},
    notes={
        "rated_rpm": "S-4 test constant 7.56; yaml control.rated_rotor_speed = 7.559987 rpm",
        "s7_band": "S-1/S-7 mid-span band of the v2 tests (0.2-0.85 of z_tip)",
        "bd_static_nominal": "OpenFAST v5.0.0 BeamDyn p60, linear, tests/validation/blade/v2 S-2 constants (uy for LC1/LC2/LC4, ux for LC3)",
        "bd_modes_parked": "OpenFAST v5.0.0 BeamDyn p20 MBC3 collective, parked; 2E from the parked BD deck (T2 control, 2.136559808)",
        "bd_modes_rated": "BD p20 MBC3 collective at 7.56 rpm (S-4 test constants); no BD rated 2E exists (BD_CheckRotMat, validation-l3-b3-audit.md:605)",
        "bd_mass_kg": "integral of M11 of the deck over the 117.149 m reference axis (V-05 reference)",
        "xlsx_mass_kg": "IEA-15-240-RWT_tabular.xlsx, Overview; blade revision not established in this repository (printed cross-check only)",
    },
)

IEA22 = Blade(
    key="iea22", label="IEA 22 MW (280 m)",
    yaml=REPO / "tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml", windio_version="2.0",
    blade_length_m=137.8, rated_rpm=7.061131867192266, hub_radius_m=4.2, s7_band=(0.2, 0.85), s7_z_cut_m=None,
    bd_primary=REPO / "tests/IEA22MW/reference/openfast/IEA-22-280-RWT_BeamDyn.dat",
    bd_blade=REPO / "tests/IEA22MW/reference/openfast/IEA-22-280-RWT_BeamDyn_Blade.dat",
    ed_blade=REPO / "tests/IEA22MW/reference/openfast/IEA-22-280-RWT_ElastoDyn_blade.dat",
    ed_case=REPO / "tests/IEA22MW/of_ed_modal/ed_0",
    bd_modal_ed_dat=REPO / "tests/IEA22MW/of_ed_modal/ed_0/ed.dat",
    bd_modal_case=None,
    bd_modes_parked={"1F": 0.38670040961974766, "1E": 0.5192245452979565, "2F": 1.0663706620576434, "2E": 1.4934733156668574},
    bd_modes_rated=None, bd_mass_kg=82816.28,
    # T7: OpenFAST v5 BeamDyn driver p60 on the official IEA-22 deck, scale 1e-4 of the IEA-15 nominal load (SLURM 11765004,
    # logs/l3xm/iea22/N20/bd_deck/static/result.json); the scale 2e-4 agrees to <= 4.7e-5 (the deck is linear there)
    bd_static_nominal={"LC1": -3.7229593726999997, "LC2": 94.040222466, "LC3": 39.508976042, "LC4": 11.755593587},
    # T7: scaled_s2_loads(bd_static_nominal, blade_length_m)[lc]['factor']: each LC gives the IEA-15 BD-deck tip deflection / blade length
    xlsx_mass_kg=None, sonata={
        "adh": {"sources": (REPO / "logs/l3xm/iea22/sonata/base",), "sections": None},
        "noadh": {"sources": (REPO / "logs/l3xm/iea22/sonata/noadh",), "sections": None},
    }, s2_factors={"LC1": 0.705941383126845, "LC2": 1.0304063090489515, "LC3": 1.0275472991014813, "LC4": 0.9079733252945775},
    todo={
        "bd_modes_rated": "BD rated modal fails (BD_CheckRotMat) on IEA-15; not attempted on IEA-22",
        "xlsx_mass_kg": "IEA-22 tabular source is not in the repository",
        "s7_band": "inherited from IEA-15 (0.2-0.85); the IEA-15 reason (FE torsion GJ artefact outboard of eta 0.85) is not checked on this blade",
        "s7_z_cut_m": "IEA-15 cuts the deck's razor-tip station at 111.2 m (0.9504 z_tip); the IEA-22 deck tip was not inspected (no effect inside the 0.2-0.85 band)",
    },
    notes={
        "blade_length_m": "yaml reference_axis z extent 137.8 m; ElastoDyn TipRad 142 - HubRad 4.2 agrees",
        "hub_radius_m": "yaml hub.diameter / 2 = ElastoDyn HubRad 4.2",
        "rated_rpm": "yaml control.rated_rotor_speed (rpm); the ElastoDyn deck RotSpeed 3.0 is only an initial value (no rated speed in the six OpenFAST files, no ServoDyn file); cross-check (T7): 7.0611 rpm x TipRad 142 m = 105.0005 m/s = yaml control.max_allowable_blade_tip_speed 105.0",
        "bd_static_nominal": "T7 re-measurement (SLURM 11765004, deck as is, p60, scale 1e-4 of the nominal load); the earlier untracked campaign (s 1.1e-4) agrees to <= 4.7e-6",
        "s2_factors": "T7: scaled_s2_loads(bd_static_nominal, 137.8 m) against the IEA-15 deck responses and 117 m (target fractions 0.01907 / 0.7032 / 0.2946 / 0.07746 of the length); loads = nominal x factor: 6.925 m/s^2, 1.0304 MN, 1.0275 MN, 4.540 kN/m",
        "bd_modal_case": "no ready-made OpenFAST BeamDyn modal case: built from the decks by l3xm_t2_run.build_modal_case (layout of the IEA-15 bp20_0 v5 files); not run on IEA-22 yet",
        "bd_modes_parked": "T8a: OpenFAST v5 BeamDyn p20 MBC3 collective, parked, official deck (SLURM 11765213, logs/l3xm/iea22/bd/iea22/N20/bd_deck/modal/deck_0/result.json)",
        "bd_mass_kg": "T8a: integral of M11 of the deck over the 138.2035 m reference axis (logs/l3xm/iea22/bd/iea22/N20/bd_prep/mass.json)",
        "sonata": "T8a: SONATA 0.3.6 + ANBA4, mesh 400, yaml sha 6b844389, cache keyed on sha/resolution/variant (SLURM 11765201/06/11/12); no L117-style section table (sections None). Deck station eta 0.034483 fails in SONATA (UnboundLocalError OriPnt, also 0.032) and is linearly interpolated between 0.030 and 0.036 (bd_prep/provenance.json); 0.5 is not a deck station",
        "ed_modes": "T8c: ElastoDyn parked 1F/1E/2F 0.397955/0.543376/3.353068 Hz (SLURM 11765208); the 2F is an artefact of the official BldFl2Sh polynomial (a Ritz run on the file polynomials gives 3.42 Hz), no 2E (one EdgeDOF)",
        "ed_case": "tests/IEA22MW/of_ed_modal/ed_0 from tools/of_ed_modal_iea22.py (IEA-15 v5 layout, IEA-22 values merged)",
    },
)

IEA34 = Blade(
    key="iea34", label="IEA 3.4 MW (130 m)",
    yaml=REPO / "tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml", windio_version="2.1.1",
    blade_length_m=63.0, rated_rpm=11.633938548501897, hub_radius_m=2.0, s7_band=(0.2, 0.85), s7_z_cut_m=None,
    # upstream IEAWindSystems/IEA-3.4-130-RWT fa44294b BeamDyn files with the OpenFAST v5 format fixes only (T9,
    # tests/IEA34/reference/openfast/v5/conversion.json); the upstream originals do not load in v5
    bd_primary=REPO / "tests/IEA34/reference/openfast/v5/IEA-3.4-130-RWT_BeamDyn_v5.dat",
    bd_blade=REPO / "tests/IEA34/reference/openfast/v5/IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat",
    ed_blade=REPO / "tests/IEA34/reference/openfast/IEA-3.4-130-RWT_ElastoDyn_blade.dat",
    ed_case=REPO / "tests/IEA34/reference/openfast/of_ed_modal/ed_0",
    bd_modal_ed_dat=REPO / "tests/IEA34/reference/openfast/of_ed_modal/ed_0/ed.dat",
    bd_modal_case=None,
    bd_modes_parked=None, bd_modes_rated=None, bd_mass_kg=None,
    # T10b: OpenFAST v5 BeamDyn driver p60 on the v5-format IEA-3.4 deck, scale 1e-4 of the IEA-15 nominal load (SLURM 11765415,
    # logs/l3xm/iea34/N20/bd_deck/static/result.json); the scale 2e-4 agrees to <= 3.9e-4 (LC2; the others <= 2.7e-6)
    bd_static_nominal={"LC1": -1.0211342305, "LC2": 198.61297682, "LC3": 61.108479276, "LC4": 7.9792790348},
    # T10b: scaled_s2_loads(bd_static_nominal, blade_length_m)[lc]['factor']: each LC gives the IEA-15 BD-deck tip deflection / blade length
    xlsx_mass_kg=None, sonata=None,
    s2_factors={"LC1": 1.1766991384104513, "LC2": 0.22305186979954075, "LC3": 0.30372983341542176, "LC4": 0.6115688158650218},
    todo={
        "bd_modes_parked": "no BD deck modal run on IEA-3.4 yet (T10)",
        "bd_modes_rated": "BD rated modal fails (BD_CheckRotMat) on IEA-15; not attempted on IEA-3.4",
        "bd_mass_kg": "computed at run time from the deck (`l3xm_t2_run.py prep`); no recorded constant",
        "xlsx_mass_kg": "IEA-3.4 tabular source is not in the repository",
        "sonata": "SONATA cannot read the official 2.1.1 yaml: TE_reinforcement_PS/SS are defined by width 0.4 + defines with placeholder nd_arc arrays, which SONATA ignores (T9); a derived yaml (logs/l3xm/t9/yaml/IEA-3.4-130-RWT_tewidth.yaml, PS start 0.6, SS end 0.4) runs but its 6x6 at eta 0.55 is far from the deck (mass/length 1.34, EA 1.26): diagnose before use (T10)",
        "s7_band": "inherited from IEA-15 (0.2-0.85); the IEA-15 reason is not checked on this blade",
        "s7_z_cut_m": "IEA-15 cuts the deck's razor-tip station at 111.2 m (0.9504 z_tip); the IEA-3.4 deck tip was not inspected (no effect inside the 0.2-0.85 band)",
        "mesh_convergence": "T10b (chord-scaled gmsh N15/N20/N30, AR 1, skin mid; logs/l3xm/iea34/convergence/table.md): C2 passes for mass, parked and rated 1F/1E/2F/2E (N15->N20 <= 0.147 %), S-2 LC1-LC4 (N20->N30 <= 0.234 %) and the S-1 EI/EA/mass band means; C2 FAILS for the S-1 GJ band mean (N20->N30 +2.21 % principal, +2.43 % load_case; N15->N20 -16 %) and the S-7 ratio (1.688 / 1.712 / 1.778, N20->N30 +3.82 %): the shell torsion quantities are not mesh-converged on this blade at N30 and no tolerance was widened",
    },
    notes={
        "bd_modal_case": "no ready-made case: built from the decks by l3xm_t2_run.build_modal_case once bd_modal_ed_dat exists",
        "rated_rpm": "yaml control.rated_rotor_speed 11.6339 rpm (ElastoDyn RotSpeed 5.0 is only an initial value); cross-check (T10b): 11.6339 rpm x ElastoDyn TipRad 64.9085 m = 79.078 m/s, below the yaml control.max_allowable_blade_tip_speed 80.0 (98.8 %; unlike IEA-22 it is a bound, not an equality); optimal_tsr 8.0175 gives 9.863 m/s at that tip speed",
        "hub_radius_m": "yaml hub.diameter / 2 = 2.0 = ElastoDyn HubRad 2.0 (T10b); ElastoDyn TipRad 64.9085 - HubRad 2.0 = 62.9085 = 63.0 m x cos(3 deg PreCone) = 62.914 to 5e-3 m",
        "bd_static_nominal": "T10b re-measurement (SLURM 11765415, deck as is, p60, scale 1e-4 of the nominal load); the earlier untracked campaign (s 1.1e-4, logs/check/bd_static/iea34) agreed to <= 4e-5 (LC2 198.6208 vs 198.6130 m); LC2 at the IEA-15 nominal 1 MN is 3.15 L (far beyond small deflection: a linear reading, as on IEA-15 and IEA-22)",
        "s2_factors": "T10b: scaled_s2_loads(bd_static_nominal, 63.0 m) against the IEA-15 deck responses and 117 m (target fractions 0.01907 / 0.7032 / 0.2946 / 0.07746 of the length); loads = nominal x factor: 11.543 m/s^2, 223.05 kN, 303.73 kN, 3.0578 kN/m",
        "yaml": "S11 (user L24): the official windIO 2.1.1 file with TE_reinforcement_PS start_nd_arc / SS end_nd_arc written as explicit arrays that honour `width 0.4` as metres of arc about the TE (PS start = 1 - 0.4/P, SS end = 0.4/P); the official arrays are placeholders that span the whole perimeter (T10a). Official sha 2a25f800, derived sha and the exact edit in tests/IEA34/reference/derived/provenance.json",
    },
)

REGISTRY = {"iea15": IEA15, "iea22": IEA22, "iea34": IEA34}
