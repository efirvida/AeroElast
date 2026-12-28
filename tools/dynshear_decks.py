"""OpenFAST decks of the shear study (logs/dyn_shear/PRESET.md): copies of the L5 reference 0R decks (T92) with named changes only.

    python tools/dynshear_decks.py <t92 runs dir> <output dir>
"""

import re
import shutil
import sys
from pathlib import Path

#: name: (source deck, shear exponent, DT, UA_Mod, factor on BeamDyn mu)
RUNS = {
    "flex_u": ("flex", 0.0, 0.0025, 3, 1.0),
    "flex_s": ("flex", 0.2, 0.0025, 3, 1.0),
    "rig_u": ("rig", 0.0, 0.0025, 3, 1.0),
    "rig_s": ("rig", 0.2, 0.0025, 3, 1.0),
    "flex_u_dt005": ("flex", 0.0, 0.005, 3, 1.0),
    "flex_s_dt005": ("flex", 0.2, 0.005, 3, 1.0),
    "rig_u_ua0": ("rig", 0.0, 0.0025, 0, 1.0),
    "rig_s_ua0": ("rig", 0.2, 0.0025, 0, 1.0),
    "flex_u_mu6": ("flex", 0.0, 0.0025, 3, 6.0),
    "flex_s_mu6": ("flex", 0.2, 0.0025, 3, 6.0),
    "flex_u_ua0_mu6": ("flex", 0.0, 0.0025, 0, 6.0),  # logs/dyn_shear/ADDENDUM_2.md
    "flex_s_ua0_mu6": ("flex", 0.2, 0.0025, 0, 6.0),
}
AERO_CHANNELS = [f'"B{b}Aero{c}"' for b in (1, 2, 3) for c in ("Fx", "Fy", "Fz", "Mx", "My", "Mz", "Pwr")]


def set_value(text: str, name: str, value: str) -> str:
    """Replace the value of the one input line named ``name``."""
    out, n = re.subn(rf"(?m)^\s*\S+(\s+{re.escape(name)}\s+-)", lambda m: f"{value}{m.group(1)}", text)
    if n != 1:
        raise ValueError(f"{name}: {n} lines matched, expected 1")
    return out


def scale_mu(text: str, factor: float) -> str:
    """Multiply the six damping coefficients of a BeamDyn blade file (the numeric line under the mu1..mu6 header)."""
    lines = text.splitlines(keepends=True)
    heads = [i for i, line in enumerate(lines) if re.match(r"\s*mu1\s+mu2", line)]
    if len(heads) != 1:
        raise ValueError(f"{len(heads)} mu headers, expected 1")
    for i in range(heads[0] + 1, heads[0] + 4):
        parts = lines[i].split()
        try:
            mu = [float(p) for p in parts[:6]]
        except ValueError:
            continue
        if len(mu) == 6:
            lines[i] = "  ".join(f"{m * factor:.8E}" for m in mu) + "\n"
            return "".join(lines)
    raise ValueError("no numeric mu line under the header")


def add_aero_outputs(text: str) -> str:
    """The per-blade aerodynamic resultants, added to the first OutList of the AeroDyn file."""
    head, tail = text.split('"RtFldFxh"', 1)
    return head + "\n".join(AERO_CHANNELS) + '\n"RtFldFxh"' + tail


def build(source: Path, out: Path) -> None:
    for name, (kind, shear, dt, ua, mu) in RUNS.items():
        deck = source / f"{kind}_dt0025"
        run = out / name
        if run.exists():
            print(name, "exists, kept")
            continue
        inner = "flex" if kind == "flex" else "rigid"
        run.mkdir(parents=True)
        (run / "common").symlink_to((deck / "common").resolve())
        shutil.copytree(deck / inner, run / "deck", ignore=shutil.ignore_patterns("run.out", "run.log", "*.ech", "*.sum"))
        wind = (deck / "common" / "IEA-15-240-RWT_InflowFile.dat").read_text()
        (run / "deck" / "InflowWind.dat").write_text(set_value(wind, "PLexp", str(shear)))
        fst = run / "deck" / "run.fst"
        text = set_value(fst.read_text(), "InflowFile", '"InflowWind.dat"')
        text = set_value(set_value(text, "DT", str(dt)), "DT_Out", "0.025")
        fst.write_text(text)
        aero = run / "deck" / "AeroDyn15.dat"
        aero.write_text(add_aero_outputs(set_value(aero.read_text(), "UA_Mod", str(ua))))
        if mu != 1.0:
            blade = run / "deck" / "IEA-15-240-RWT_BeamDyn_blade.dat"
            blade.write_text(scale_mu(blade.read_text(), mu))
        print(name, "built from", deck)


if __name__ == "__main__":
    build(Path(sys.argv[1]), Path(sys.argv[2]))
