"""L5 two-way T53 (H-W3a; S5 S15 S16, S8 constraint): the 0.95 R section twist of one field under the production read, the box read and the reads that leave the TE panel out.

Criteria: ``logs/l5_twoway/t53/README.md`` Part A.3 (written before this tool produced a number).  Everything runs through the production machinery of ``tools/l5tw_t33_twist_diag.py`` (the code of the
snapshot that ran the field: ``Mesh``, ``Readers``, ``ring_reads``, ``ring_geometry``, ``Mesh.window``); the ONLY new thing is the node set of the TE-excluded reads (``l5tw_t53_core.te_keep_mask``).
Nothing under ``src/`` is touched and the production estimator is not switched (S8).

Fields: ``t51`` (run 11786724, N20, snapshot ``$SCRATCH/tmp/l5_t51/snap``), ``o20`` (run 11780239, N20) and ``o30`` (run 11781412, N30), the last two with ``$SCRATCH/tmp/l5_t22/snap``::

    scripts/aeroenv.sh env PYTHONPATH=<snap>/src:$PWD python -u tools/l5tw_t53_reads.py --field t51 --snap $SCRATCH/tmp/l5_t51/snap --out logs/l5_twoway/t53/reads_t51.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t53_core as C  # noqa: E402

FIELD_TAGS = {"t51": "t51", "o20": "n20", "o30": "n30"}  # field -> tag of ``T33.FIELDS``
T33.FIELDS["t51"] = (
    "n20",
    REPO / "logs/l5_twoway/t51/means.npz",
)  # same mesh and node order as ``n20`` (checked in the README), own means
STATION = 0.95
READS = (
    "skin_arc",
    "box",
    "skin_web",
    "skin_noTE_arc",
    "skin_noTE_equal",
    "full_noTE_arc",
    "skin_between_arc",
    "equal",
)  # skin_between_arc: POST HOC (README Part B)


def te_reads(rd, ring_skin: np.ndarray, ring_full: np.ndarray, z: float) -> dict:
    """The reads without the TE panel on one strip ring (README A.3 items 3-5) and the node bookkeeping: ``nan`` where the ring has no junction window."""
    m = rd.m
    g = T33.ring_geometry(m, ring_full)
    win = m.window(z, g)
    keep = C.te_keep_mask(g["f"], win)
    out = {
        "skin_noTE_arc": float("nan"),
        "skin_noTE_equal": float("nan"),
        "full_noTE_arc": float("nan"),
        "skin_between_arc": float("nan"),
        "n_skin": int(len(ring_skin)),
        "n_full": int(len(ring_full)),
        "n_skin_removed": None,
        "f_min": None,
    }
    if keep is None:
        return out
    is_skin = np.isin(ring_full, ring_skin)
    skin_kept = ring_full[is_skin & keep]
    out["n_skin_removed"] = int(is_skin.sum() - (is_skin & keep).sum())
    out["f_min"] = float(win[3])
    out["skin_noTE_arc"] = rd.deg(rd.skin, skin_kept)
    out["skin_noTE_equal"] = rd.deg(rd.equal, skin_kept)
    out["full_noTE_arc"] = rd.deg(rd.full, ring_full[keep])
    between = (
        is_skin & keep & (g["f"] <= win[2] + 1e-9)
    )  # POST HOC: the skin between the outer junctions, no webs, no nose, no TE panel
    out["skin_between_arc"] = rd.deg(rd.skin, ring_full[between])
    return out


def strip_reads(m: T33.Mesh) -> dict:
    """Every read of the README on the 53 production strip rings (mesh sense, deg), plus the TE bookkeeping per strip."""
    rd = T33.Readers(m)
    rows = {k: [] for k in READS}
    book = []
    for ring in m.strip_rings:
        z = float(m.Xb[ring, 2].mean())
        full = m.full_ring(ring)
        base = T33.ring_reads(rd, ring, full, z)
        te = te_reads(rd, ring, full, z)
        for k in ("skin_arc", "box", "skin_web", "equal"):
            rows[k].append(base[k])
        for k in ("skin_noTE_arc", "skin_noTE_equal", "full_noTE_arc", "skin_between_arc"):
            rows[k].append(te[k])
        book.append(
            {kk: te[kk] for kk in ("n_skin", "n_full", "n_skin_removed", "f_min")} | {"z": z}
        )
    return {"deg": rows, "book": book}


def build(field: str) -> dict:
    """Reads of ``field`` at the strips and at r/R 0.95, with the closure of the production re-read against the run's own per-window csv."""
    m = T33.Mesh(FIELD_TAGS[field])
    sr = strip_reads(m)
    ref_r = np.asarray(m.ref_r, float)
    r_st = STATION * T33.R_ROTOR
    station = {}
    for k in READS:
        v, lo, hi = C.station_value(ref_r, sr["deg"][k], r_st)
        station[k] = {"value": v, "strip_lo": lo, "strip_hi": hi}
    csv = m.csv_twist_deg()
    v_csv, lo, hi = C.station_value(ref_r, csv, r_st)
    core = ref_r >= 0.5 * T33.R_ROTOR
    d = np.abs(np.asarray(sr["deg"]["skin_arc"]) - csv)
    return {
        "field": field,
        "tag": FIELD_TAGS[field],
        "means": str(T33.FIELDS[FIELD_TAGS[field]][1]),
        "r_station_m": r_st,
        "ref_r": ref_r.tolist(),
        "station": station,
        "closure": {
            "csv_station_value": v_csv,
            "reread_minus_csv_station": station["skin_arc"]["value"] - v_csv,
            "reread_minus_csv_bracketing_strips": [float(d[lo]), float(d[hi])],
            "max_abs_reread_minus_csv_strips_ge_0.5R": float(np.nanmax(d[core])),
        },
        "strips": sr["deg"],
        "book": sr["book"],
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--field", choices=sorted(FIELD_TAGS), required=True)
    ap.add_argument("--snap", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    T33.use_snapshot(a.snap)
    doc = build(a.field)
    doc["aeroelast"] = sys.modules["aeroelast"].__file__
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(a.field, "aeroelast from", doc["aeroelast"])
    print(
        "strips bracketing 0.95 R:",
        [doc["station"]["skin_arc"][k] for k in ("strip_lo", "strip_hi")],
        "r/R",
        [
            round(doc["ref_r"][doc["station"]["skin_arc"][k]] / T33.R_ROTOR, 4)
            for k in ("strip_lo", "strip_hi")
        ],
    )
    for k in READS:
        print(f"  {k:18s} {doc['station'][k]['value']:+.5f} deg")
    print("closure vs csv:", json.dumps(doc["closure"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
