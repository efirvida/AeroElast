"""L5 two-way T2 / S2 S6: the production rated one-way run of ``tools/l7r_run.py`` with BeamDyn under the SAME station resultants for TWO blades.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l5tw_t2_run.py <N> <out.json> --sonata <blade.dat>

``l7a_run.main`` (through ``l7r_run``, unmodified) solves the shell, builds the BeamDyn point loads (``l5_oneway_bd_parity.bin_rows``) and runs
``bp.run_beamdyn`` with the official deck; this wrapper replaces ``bp.run_beamdyn`` by a function that calls the original (so the JSON written
by ``l7a_run`` is identical to a ``l7r_run <N> base <out> --bd`` run) and runs the same loads once more with the SONATA blade.  The SONATA case
is the deck case (primary file, key points, initial twist, order 10 / refine 2, QuasiStaticInit, rotating at the rated speed) with ONLY the
distributed-properties block of the blade file replaced by the SONATA one of ``tools/l5tw_t3_blade.py`` (same 26 stations).  The raw station
fields of both blades are written to ``<out stem>_bd.json`` for ``tools/l5tw_t2_verdict.py``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twist_p1 as tp  # noqa: E402

BLADE_NAME = "IEA-15-240-RWT_BeamDyn_blade.dat"
MARK = "DISTRIBUTED PROPERTIES"


def splice_blade(deck_text: str, sonata_text: str) -> str:
    """The deck blade file (converted, as ``diagnose_radii_beamdyn.write_deck`` writes it) with the properties block of the SONATA file.

    Header = deck text up to and including the DISTRIBUTED PROPERTIES line; body = SONATA text after its own marker line.  Raises if the
    station count of the two files differs (the header's ``station_total`` must stay true).
    """
    dl, sl = deck_text.splitlines(), sonata_text.splitlines()
    try:
        kd = next(i for i, ln in enumerate(dl) if MARK in ln)
        ks = next(i for i, ln in enumerate(sl) if MARK in ln)
    except StopIteration:
        raise ValueError(f"no '{MARK}' line in one of the blade files") from None

    def n_stations(lines, k0):
        return sum(1 for ln in lines[k0 + 1:] if len(ln.split()) == 1)

    n_decl = next((int(ln.split()[0]) for ln in dl[:kd] if "station_total" in ln), None)
    n_s = n_stations(sl, ks)
    if n_decl != n_s or n_stations(dl, kd) != n_s:
        raise ValueError(f"station count: header {n_decl}, deck block {n_stations(dl, kd)}, SONATA block {n_s}")
    return "\n".join(dl[: kd + 1] + sl[ks + 1:]) + "\n"


class _SonataDeck:
    """Stand-in for ``diagnose_radii_beamdyn`` whose ``write_deck`` installs the SONATA properties block after the deck conversion."""

    def __init__(self, dmr, sonata_text: str):
        self._dmr, self._text = dmr, sonata_text

    def write_deck(self, deck, work):
        kp = self._dmr.write_deck(deck, work)
        f = Path(work) / BLADE_NAME
        f.write_text(splice_blade(f.read_text(), self._text))
        return kp

    def __getattr__(self, name):
        return getattr(self._dmr, name)


def run_beamdyn_sonata(bp, work, rows, hub_radius, scales, omega, sonata_text):
    """``l5_oneway_bd_parity.run_beamdyn`` with the SONATA blade (same body, the deck-writer stand-in)."""
    import diagnose_radii_beamdyn as dmr

    tp.HUB_RADIUS = hub_radius
    ctx = {"work": work, "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": _SonataDeck(dmr, sonata_text), "hashes": {}}

    def state(name, r):
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=omega, rows=r)
        td, rd = tp.node_fields(names, tp.pick_row(data, True), len(deck.eta))
        return deck, td @ tp.MESH_TO_BD, tp.wm_z_angle(rd[:, 2])

    deck, td0, phi0 = state("noload", None)
    out = {"z": deck.qp[:, 2]}
    for s in scales:
        r = rows.copy()
        r[:, 1:] *= s
        _, td, phi = state(f"load_x{s:g}", r)
        out[s] = {"u": (td - td0) / s, "twist": (phi - phi0) / s}
    return out, ctx["hashes"]


def raw_record(bd: dict, hashes: dict) -> dict:
    b = bd[1.0]
    return {"z": np.asarray(bd["z"]).tolist(), "u": np.asarray(b["u"]).tolist(), "twist_rad": np.asarray(b["twist"]).tolist(), "sha256": hashes}


def main():
    if len(sys.argv) != 5 or sys.argv[3] != "--sonata":
        raise SystemExit(__doc__)
    n, out_path, sonata = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[4])
    sonata_text = sonata.read_text()
    # l7r_run pops the chord division off argv at import and l7a_run.main reads (variant, out, --bd)
    sys.argv = [sys.argv[0], n, "base", str(out_path), "--bd"]
    import l7r_run as R  # noqa: PLC0415

    bp = R.R.bp
    original = bp.run_beamdyn
    side: dict = {}

    def both(work, rows, hub_radius, scales, omega=bp.OMEGA):
        bd, hashes = original(work, rows, hub_radius, scales, omega)
        tag = Path(work).name.split("bd_base_", 1)[1]
        wk = Path(work).with_name(Path(work).name + "_sonata")
        wk.mkdir(parents=True, exist_ok=True)
        bds, hs = run_beamdyn_sonata(bp, wk, rows, hub_radius, scales, omega, sonata_text)
        side[tag] = {"deck": raw_record(bd, hashes), "sonata": raw_record(bds, hs)}
        return bd, hashes

    bp.run_beamdyn = both
    R.R.main()
    meta = {"sonata_blade": str(sonata), "sonata_blade_sha256": tp.sha256(sonata), "deck_dir": str(bp.DECK_DIR)}
    path = out_path.with_name(out_path.stem + "_bd.json")
    path.write_text(json.dumps({**side, "meta": meta}, indent=1) + "\n")
    print(f"written {path}", flush=True)


if __name__ == "__main__":
    main()
