"""L5 two-way T3 / S3: BeamDyn blade file from the SONATA 6x6 (K and M of the same run) on the windIO v2 yaml.

The source is the T71 table ``logs/l3v2/p7n71/sections/sonata_yaml.json`` (``tools/l7n_sonata.py`` + ``tools/l7n_tables.py``: SONATA 2026 + ANBA4 on
``tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml``, mesh 400, SONATA's own TE adhesive, deck frame and DOF order, the 26 deck stations, station 0.55 the
linear interpolation of 0.50 and 0.555 because SONATA fails there).  Stiffness and mass are read from the SAME json, i.e. from the same SONATA run.

Only the distributed-properties block of the deck blade file is replaced.  The header (station count, damping type, the deck's mu, the v5 modal-damping block) and
the BeamDyn primary file (key points = reference axis, initial twist, order, quadrature) stay the deck's, so the blade geometry is the deck's and only K, M differ.

    python tools/l5tw_t3_blade.py build <out_blade.dat> [--sonata <json>] [--header-from <deck blade>]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402

SONATA_JSON = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
DECK_BLADE = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
SYM_TOL = 1e-6  # relative to the unit-diagonal scaling; SONATA/ANBA4 and the deck both carry ~1e-8 asymmetry


def load_sonata(path: Path = SONATA_JSON):
    """``(eta (n,), K (n,6,6), M (n,6,6), meta)`` of the SONATA table; K and M come from the same run."""
    d = json.loads(Path(path).read_text())
    return np.array(d["eta"], float), np.array(d["K"], float), np.array(d["M"], float), {"provenance": d["provenance"], "notes": d["notes"], "source": d["source"]}


def _scaled(a: np.ndarray) -> np.ndarray:
    s = np.sqrt(np.abs(np.diag(a)))
    return a / np.outer(s, s)  # the six DOFs have units differing by orders of magnitude


def check_matrices(name: str, A: np.ndarray, eta: np.ndarray) -> None:
    for e, a in zip(eta, A, strict=True):
        s = _scaled(a)
        if not np.all(np.isfinite(s)) or np.max(np.abs(s - s.T)) > SYM_TOL:
            raise ValueError(f"{name} at eta {e:.6f} is not symmetric (max scaled asymmetry {np.max(np.abs(s - s.T)):.2e})")
        if np.linalg.eigvalsh(0.5 * (s + s.T)).min() <= 0.0:
            raise ValueError(f"{name} at eta {e:.6f} is not positive definite")


def header_of(header_from: Path) -> list[str]:
    """Deck blade-file header up to and including the DISTRIBUTED PROPERTIES line, in the v5 layout (modal-damping block present)."""
    text = Path(header_from).read_text()
    if "Modal Damping" not in text:
        text = D.bd_blade_v5(text)
    lines = text.splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln)
    return lines[: k0 + 1]


def write_blade(out: Path, eta: np.ndarray, K: np.ndarray, M: np.ndarray, header_from: Path = DECK_BLADE) -> None:
    """Write the BeamDyn blade file: deck header + ``eta, K, M`` per station at full precision.  Validates before writing anything."""
    check_matrices("K", K, eta)
    check_matrices("M", M, eta)
    head = header_of(header_from)
    n_decl = next(int(ln.split()[0]) for ln in head if "station_total" in ln)
    if n_decl != len(eta):
        raise ValueError(f"header declares {n_decl} stations, {len(eta)} supplied")

    def fmt(A):
        return ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]

    lines = list(head)
    for e, k, m in zip(eta, K, M, strict=True):
        lines += [f"\t {e:.6f} ", *fmt(k), "", *fmt(m), ""]
    Path(out).write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("action", choices=["build"])
    ap.add_argument("out", type=Path)
    ap.add_argument("--sonata", type=Path, default=SONATA_JSON)
    ap.add_argument("--header-from", type=Path, default=DECK_BLADE)
    a = ap.parse_args()
    eta, K, M, meta = load_sonata(a.sonata)
    write_blade(a.out, eta, K, M, header_from=a.header_from)
    print(f"wrote {a.out} ({len(eta)} stations) from {a.sonata} [{meta['source']}]")


if __name__ == "__main__":
    main()
