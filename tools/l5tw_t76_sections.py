"""L5 T76 (logs/l5_twoway/t76/README.md 3, gate G-E): the S-1 sections re-extracted on the current tree, and L23's Euler-Bernoulli predictions on them.

    scripts/aeroenv.sh env V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l5tw_t76_sections.py run --out logs/l5_twoway/t76/s1_head.json     # a job (scripts/slurm/l5_t76_sections.sbatch)

``run`` calls the S-1 extraction of L3 (``tests/validation/blade/v2/test_v2_iea15mw_s1_sectional.compute_s1_v2``, the function the S-1 test and ``tools/l3v2_t18_section_to_response.py`` use) on the mesh the tree builds for
``V2_BLADE_CHORD_DIVISIONS=20`` and stores the shell's EI_flap and the deck's at the S-1 bay centres, the printed mesh identity and the S-1 mid-span errors (mean |rel| and signed).  The Euler-Bernoulli helpers are L23's
(`tools/l3v2_t18_section_to_response.py`: invalid stations dropped on both sides, the length is the largest z before the drop).  Measurement only; nothing under ``src/`` or ``tests/`` is touched.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t76_core as CORE  # noqa: E402


def s1_grid(r: dict, sonata_over_deck) -> dict:
    """The S-1 stations with a valid EI_flap on both sides (finite and > 0), the shell's, the deck's and the SONATA blade's (the deck's times ``sonata_over_deck(z)``), and the cantilever length."""
    z = np.asarray(r["z"], float)
    ei_s, ei_d = np.asarray(r["ei_flap"], float), np.asarray(r["ei_flap_bd"], float)
    keep = np.isfinite(ei_s) & (ei_s > 0) & np.isfinite(ei_d) & (ei_d > 0)
    return {"z": z[keep], "ei_shell": ei_s[keep], "ei_deck": ei_d[keep], "ei_sonata": ei_d[keep] * np.asarray(sonata_over_deck(z[keep]), float), "length": float(z.max())}


def l23_predictions(g: dict) -> dict:
    """L23's beam responses, shell over deck - 1 (fractions): LC2 tip force ``int (L - z)^2 / EI dz`` and LC4 uniform load ``int (L - z)^3 / (2 EI) dz`` on the S-1 grid."""
    z, big_l = g["z"], g["length"]
    out = {}
    for name, m in (("LC2", big_l - z), ("LC4", 0.5 * (big_l - z) ** 2)):
        out[name] = CORE.eb_tip_response(z, g["ei_shell"], m, big_l) / CORE.eb_tip_response(z, g["ei_deck"], m, big_l) - 1.0
    return out


def cmd_run(a) -> int:
    t0 = time.time()
    sys.path.insert(0, str(REPO))
    from tests.validation.blade.v2.test_v2_iea15mw_s1_sectional import compute_s1_v2, mid_errors

    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = compute_s1_v2()
    ident = [ln for ln in buf.getvalue().splitlines() if "mesher=" in ln]
    me = mid_errors(r)
    doc = {"mesh_identity": ident, "elapsed_s": time.time() - t0, "z": np.asarray(r["z"], float).tolist(), "ei_flap": np.asarray(r["ei_flap"], float).tolist(), "ei_flap_bd": np.asarray(r["ei_flap_bd"], float).tolist(),
           "ei_flap_bd_lc": np.asarray(r["ei_flap_bd_lc"], float).tolist(), "mid_errors": {k: list(v) for k, v in me.items()}, "mid_errors_load_case_reference": {k: list(v) for k, v in mid_errors(r, "load_case").items()}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print("mesh:", ident)
    print("S-1 mid errors (mean |rel|, signed):", json.dumps(doc["mid_errors"]))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="the S-1 extraction on the current tree (a job)")
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_run(a)


if __name__ == "__main__":
    sys.exit(main())
