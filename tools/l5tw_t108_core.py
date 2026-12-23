"""L5 T108 (odd/tasks/l5-two-way.md T108; pre-set ``logs/l5_twoway/t108/README.md``, sha256 in ``preset_sha256.txt``): pure functions of the AeroDyn twin with one switch per case.

The switch registry (README section 2), the deck edit with its V1 check (``T44.set_switch`` is the one that edits a line), the CCBlade counterpart of a switch and the patch that installs it, the credit
``c = Da - Do`` and the classes of README section 5, the gates of README section 4.  No run, no file of the repository is written; the driver is ``tools/l5tw_t108_run.py``.
"""

from __future__ import annotations

import contextlib
import functools
import inspect
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t44_steady_twin as T44  # noqa: E402

STATES = ("flex", "rigid")
NOT_COPIED = ("run.out", "run.log")  # the stored output and log of the T80 decks are never copied
CREDIT_UNIT = 0.02  # pp: README section 5 (a fifth of the 0.2 pp resolution of S5)
LOCATED_FRACTION, PARTLY_FRACTION = 0.7, 0.3
CTRL_D_PP, CTRL_ABS_PCT = 0.005, 0.01  # G-ctrl
EFF_REL = 1e-5  # G-eff

# id -> the AeroDyn15.dat edits (key, new value) and the CCBlade ``__init__`` option that is the counterpart of the same feature (None: ours has no such feature)
SWITCHES: dict[str, dict] = {
    "S0": {"edits": [], "ccblade": {}, "label": "control (T80 decks re-run)"},
    "S1": {"edits": [("UA_Mod", "0")], "ccblade": {}, "label": "UA_Mod 3 -> 0"},
    "S2": {"edits": [("Skew_Mod", "0")], "ccblade": {}, "label": "Skew_Mod 1 -> 0"},
    "S3": {"edits": [("TipLoss", "False")], "ccblade": {"tiploss": False}, "label": "TipLoss True -> False"},
    "S4": {"edits": [("HubLoss", "False")], "ccblade": {"hubloss": False}, "label": "HubLoss True -> False"},
    "S5": {"edits": [("TanInd", "False")], "ccblade": {"wakerotation": False}, "label": "TanInd True -> False"},
    "S6": {"edits": [("AIDrag", "False"), ("TIDrag", "False")], "ccblade": {"usecd": False}, "label": "AIDrag and TIDrag True -> False"},
}


def ccblade_overrides(switch: str) -> dict:
    return dict(SWITCHES[switch]["ccblade"])


def has_counterpart(switch: str) -> bool:
    return bool(SWITCHES[switch]["ccblade"])


def edit_aerodyn(text: str, edits) -> str:
    """AeroDyn input ``text`` with every ``(key, value)`` of ``edits`` applied by ``T44.set_switch`` (exactly one line per key, a real change, the column of the key kept)."""
    for key, value in edits:
        text = T44.set_switch(text, key, value)
    return text


def changed_lines(a: str, b: str) -> list[tuple[int, str, str]]:
    la, lb = a.splitlines(), b.splitlines()
    if len(la) != len(lb):
        raise ValueError(f"line counts differ: {len(la)} against {len(lb)}")
    return [(i, x, y) for i, (x, y) in enumerate(zip(la, lb, strict=True)) if x != y]


def v1_aerodyn(base: str, new: str, edits) -> dict:
    """G-V1 for the AeroDyn file: ``new`` differs from ``base`` in exactly the lines of ``edits``, in the value only."""
    ch = changed_lines(base, new)
    keys = [y.split()[1] for _, _, y in ch]
    expected = [k for k, _ in edits]
    values = dict(edits)
    value_only = all(x.split()[1:] == y.split()[1:] and y.split()[0] == values.get(y.split()[1]) for _, x, y in ch)
    ok = sorted(keys) == sorted(expected) and len(set(keys)) == len(keys) and value_only
    return {"pass": bool(ok), "keys_changed": keys, "expected": expected, "value_only": bool(value_only)}


def build_case(switch: str, src_root: Path, dst_root: Path) -> dict:
    """The two twins of one case: every file of ``src_root/<state>`` (not the stored output / log) copied byte for byte into ``dst_root/<switch>/<state>``, AeroDyn15.dat edited by the switch; G-V1 per state."""
    rep: dict = {}
    for st in STATES:
        src, dst = Path(src_root) / st, Path(dst_root) / switch / st
        dst.mkdir(parents=True, exist_ok=True)
        files = sorted(p.name for p in src.iterdir() if p.is_file() and p.name not in NOT_COPIED)
        others_ok = True
        v1: dict = {}
        for fn in files:
            if fn == "AeroDyn15.dat":
                base = (src / fn).read_text()
                new = edit_aerodyn(base, SWITCHES[switch]["edits"])
                (dst / fn).write_text(new)
                v1 = v1_aerodyn(base, new, SWITCHES[switch]["edits"])
            else:
                shutil.copyfile(src / fn, dst / fn)
                others_ok = others_ok and (src / fn).read_bytes() == (dst / fn).read_bytes()
        rep[st] = {"aerodyn": v1, "other_files_identical": bool(others_ok), "files": files}
    return rep


def credit(da: float, do: float) -> float:
    """README section 2: ``c = Da - Do`` (pp of D1): how much of R = ours - AeroDyn the equalisation of the feature removes."""
    return da - do


def classify_switch(c: float, r: float) -> str:
    c = round(c, 9)
    if c >= CREDIT_UNIT:
        return "CARRIES" if c >= round(r / 2.0, 9) else "CONTRIBUTES"
    if c <= -CREDIT_UNIT:
        return "OPPOSES"
    return "NOT A CONTRIBUTOR"


def classify_row(credits: dict, r: float) -> dict:
    """README section 5 row: ``S`` = sum of the credits of the switches that CARRY or CONTRIBUTE; an OPPOSES switch blocks LOCATED (additivity is not assumed)."""
    classes = {k: classify_switch(v, r) for k, v in credits.items()}
    s = sum(v for k, v in credits.items() if classes[k] in ("CARRIES", "CONTRIBUTES"))
    opposes = [k for k, c in classes.items() if c == "OPPOSES"]
    if round(s, 9) >= round(LOCATED_FRACTION * r, 9) and not opposes:
        cls = "LOCATED"
    elif round(s, 9) >= round(PARTLY_FRACTION * r, 9):
        cls = "PARTLY LOCATED"
    else:
        cls = "NOT LOCATED"
    return {"classes": classes, "S": s, "R": r, "remainder": r - s, "class": cls, "opposes": opposes}


def gate_ctrl(d: dict, stored_d: dict, vals: dict, stored_vals: dict) -> dict:
    """G-ctrl: the re-run of the T80 decks reproduces the stored channels: D1 and D3 within 0.005 pp, each of the four absolute values within 0.01 %."""
    dd = {k: d[k] - stored_d[k] for k in ("D1", "D3")}
    pct = {f"{c}/{q}": 100.0 * (vals[c][q] / stored_vals[c][q] - 1.0) for c in STATES for q in ("torque", "thrust")}
    ok = all(round(abs(v), 9) <= CTRL_D_PP for v in dd.values()) and all(round(abs(v), 9) <= CTRL_ABS_PCT for v in pct.values())
    return {"pass": bool(ok), "D_miss_pp": dd, "abs_pct": pct, "limits": {"D_pp": CTRL_D_PP, "abs_pct": CTRL_ABS_PCT}}


def gate_eff(rigid: dict, rigid_base: dict) -> dict:
    """G-eff: the switch changed the code path: some rigid channel (power / thrust; torque is power / Omega) moves by more than 1e-5 relative against S0."""
    rel = {q: rigid[q] / rigid_base[q] - 1.0 for q in ("torque", "thrust", "power") if q in rigid and q in rigid_base}
    return {"pass": bool(any(abs(v) > EFF_REL for v in rel.values())), "rel": rel, "limit": EFF_REL}


def gate_sign(switch: str, rigid: dict, rigid_base: dict) -> dict:
    """G-sign: removing a loss factor <= 1 (S3 tip loss, S4 hub loss) raises the rigid thrust and torque; no sign is pre-set for the other switches (pass None)."""
    if switch not in ("S3", "S4"):
        return {"pass": None}
    up = {q: rigid[q] > rigid_base[q] for q in ("thrust", "torque")}
    return {"pass": bool(all(up.values())), "raised": up}


@contextlib.contextmanager
def patched_ccblade(cls, overrides: dict):
    """Force the CCBlade ``__init__`` options of ``overrides`` (e.g. ``{"tiploss": False}``) on every construction made inside the block (the participant rebuilds its BEM solver at each call); restored on exit."""
    if not overrides:
        yield
        return
    orig = cls.__init__
    params = inspect.signature(orig).parameters
    unknown = [k for k in overrides if k not in params]
    if unknown:
        raise ValueError(f"{cls.__name__}.__init__ has no option {unknown}")

    @functools.wraps(orig)
    def init(self, *args, **kw):
        kw.update(overrides)
        return orig(self, *args, **kw)

    cls.__init__ = init
    try:
        yield
    finally:
        cls.__init__ = orig


# README section 3 (written before any number): predicted bands (lo, hi) of Da, Do and c in pp of D1, and the point value; None = no band stated for that quantity
PREDICTED: dict[str, dict] = {
    "S1": {"Da": (-0.010, 0.010), "Do": None, "c": (-0.010, 0.010), "c_point": 0.003},
    "S2": {"Da": (-0.030, 0.0), "Do": None, "c": (-0.030, 0.0), "c_point": -0.0145},
    "S3": {"Da": (-0.45, -0.05), "Do": (-0.40, 0.0), "c": (0.02, 0.10), "c_point": 0.06},
    "S4": {"Da": (0.0, 0.010), "Do": None, "c": (-0.010, 0.010), "c_point": 0.0},
    "S5": {"Da": (-0.15, 0.15), "Do": None, "c": (-0.030, 0.030), "c_point": 0.0},
    "S6": {"Da": (0.0, 0.030), "Do": None, "c": (-0.020, 0.020), "c_point": 0.0},
}


def _in(v: float, band) -> bool | None:
    return None if band is None else bool(round(band[0], 9) <= round(v, 9) <= round(band[1], 9))


def table_rows(da: dict, do: dict, r: float) -> list[dict]:
    """One row per switch S1-S6: Da (AeroDyn), Do (ours; 0 by construction where CCBlade has no counterpart, a missing value is an error where it has one), c = Da - Do, the class against R, the predicted bands and whether each hit."""
    rows = []
    for sid in ("S1", "S2", "S3", "S4", "S5", "S6"):
        d_o = do[sid] if has_counterpart(sid) else 0.0
        c = credit(da[sid], d_o)
        p = PREDICTED[sid]
        rows.append({"id": sid, "label": SWITCHES[sid]["label"], "Da": da[sid], "Do": d_o, "c": c, "class": classify_switch(c, r), "predicted": p,
                     "hit": {"Da": _in(da[sid], p["Da"]), "Do": _in(d_o, p["Do"]), "c": _in(c, p["c"])}})
    return rows


def read_status(g: dict) -> str:
    """README section 4: what the gates of one case allow.  G-reb or G-sign failed -> the numbers are not read; G-eff (either side) failed -> no effect on the instrument, credit 0; G-steady violated -> read with the caveat."""
    if g.get("G-reb") is False:
        return "NOT READ (G-reb failed)"
    if (g.get("G-sign") or {}).get("pass") is False:
        return "NOT READ (G-sign failed as pre-set)"
    if any((g.get(k) or {}).get("pass") is False for k in ("G-eff", "G-eff-ours")):
        return "NO EFFECT (G-eff): credit 0, NOT A CONTRIBUTOR"
    if g.get("G-steady") is False:
        return "READ (G-steady violated: read with that caveat)"
    return "READ"
