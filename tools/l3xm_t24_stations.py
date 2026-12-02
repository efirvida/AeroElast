"""T24 (odd/tasks/l3-cross-model-multiblade.md, S19, part a): the SONATA station sets of the LC2 station-density study, per blade.

    python tools/l3xm_t24_stations.py write            # logs/l3xm/t24/sonata/<blade>/etas_<level>.txt (comma lists, 6 decimals) + sets.json

Levels (a station is listed once, in the first level that contains it; ``have`` = already computed by T8a / T10c / T16, never recomputed):

  IEA-22  ``deck``   the 30 stations of the official BeamDyn blade file (k / 29) + T8a's extras 0.03, 0.036, 0.038 (around the failed 0.034483 / 0.032)
          ``mid``    the 29 midpoints (k + 1/2) / 29                                       -> 59 stations on the deck grid
          ``quarter`` the 58 quarter points (k + 1/4) / 29, (k + 3/4) / 29               -> 117
          ``tip``    the odd multiples of 1 / 232 in 0.8-1.0 (tip band halved again; added after the L1 -> L2 change was 0.32 %, to show the second refinement)
  IEA-3.4 ``deck``   the 21 deck stations (every 0.05)
          ``t16``    T16's 19 extra stations (eta 0.02-0.13, 0.875-0.995) -> the 40 of T19's son40
          ``uni``    every multiple of 0.0125 not yet present                              -> uniform 0.0125 grid + the 40
          ``tip``    0.8-1.0 every 0.00625 not yet present                                  -> tip band at 0.00625

The BeamDyn blade files of the levels are built by ``l3xm_t24_lc2.py`` from the union of the station directories of the levels up to the one asked for.
A station SONATA fails on (IEA-22 0.034483 / 0.032 raise ``UnboundLocalError: OriPnt``) stays missing and BeamDyn interpolates linearly across it, as for the deck.
Nothing runs at import.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l3xm/t24/sonata"


def r6(x: float) -> float:
    return round(float(x), 6)


def levels() -> dict[str, dict[str, list[float]]]:
    d22 = [r6(k / 29) for k in range(30)]
    deck22 = sorted({*d22, 0.03, 0.036, 0.038})
    mid22 = [r6((k + 0.5) / 29) for k in range(29)]
    quarter22 = [r6((k + q) / 29) for k in range(29) for q in (0.25, 0.75)]
    deck34 = [r6(0.05 * k) for k in range(21)]
    t16 = [0.02, 0.03, 0.04, 0.06, 0.07, 0.08, 0.09, 0.11, 0.12, 0.13, 0.875, 0.92, 0.94, 0.96, 0.97, 0.98, 0.985, 0.99, 0.995]
    seen34 = {*deck34, *t16}
    uni = [r6(0.0125 * k) for k in range(81) if r6(0.0125 * k) not in seen34]
    seen34 |= set(uni)
    tip = [r6(0.8 + 0.00625 * k) for k in range(33) if r6(0.8 + 0.00625 * k) not in seen34]
    tip22 = [r6((2 * j + 1) / 232) for j in range(116) if (2 * j + 1) / 232 >= 0.8]
    return {"iea22": {"deck": deck22, "mid": mid22, "quarter": quarter22, "tip": tip22}, "iea34": {"deck": deck34, "t16": sorted(t16), "uni": uni, "tip": tip}}


def main(argv=None) -> None:
    if (argv or sys.argv[1:])[:1] != ["write"]:
        raise SystemExit(__doc__)
    sets = levels()
    for blade, lv in sets.items():
        d = OUT / blade
        d.mkdir(parents=True, exist_ok=True)
        for name, etas in lv.items():
            (d / f"etas_{name}.txt").write_text(",".join(f"{e:.6f}" for e in etas) + "\n")
            print(f"{blade} {name}: {len(etas)} stations")
    (OUT / "sets.json").write_text(json.dumps(sets, indent=1) + "\n")


if __name__ == "__main__":
    main()
