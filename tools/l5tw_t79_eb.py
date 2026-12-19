"""L5 T79 (logs/l5_twoway/t79/README.md section 6): the Euler-Bernoulli tip predictions of the study, from a kept script.

Recipe of ``odd/tasks/l5-causal-study.md`` section J: ``M(z) = sum_{s > z} f_s w_s (z_s - z)``, f = Np (flap, K[4][4]) or Tp (edge, K[3][3]) of the run's strip means, w = dr, z = r - R_HUB, L = 117 m;
tip deflection ``int_0^L (L - z) M(z) / EI(z) dz`` with EI interpolated linearly in z from the 26-station tables (the study's scripts were scratch files and were not kept).

    scripts/aeroenv.sh python tools/l5tw_t79_eb.py            # prints the study's four numbers and the principal-EI variant
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_tables as TB  # noqa: E402

R_HUB = 3.97  # r - z: hub radius of the strip table (study section J)
BLADE_LENGTH = 117.0
DECK = REPO / "logs/l3v2/bd_variants/deck_table.json"
SHELL = REPO / "logs/l3v2/sections/shell.json"
SONATA = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"


def moment(z, zs, f, weights=None) -> np.ndarray:
    """Bending moment about each ``z`` of the line loads ``f`` [N/m] at ``zs`` with widths ``weights`` [m]: ``sum_{zs > z} f w (zs - z)``."""
    z, zs, f = (np.asarray(v, float) for v in (z, zs, f))
    w = np.ones_like(zs) if weights is None else np.asarray(weights, float)
    force = f * w
    order = np.argsort(zs)
    zs, force = zs[order], force[order]
    # suffix sums of F and F z over the loads strictly above each z
    cf = np.concatenate([np.cumsum(force[::-1])[::-1], [0.0]])
    cfz = np.concatenate([np.cumsum((force * zs)[::-1])[::-1], [0.0]])
    k = np.searchsorted(zs, z, side="right")  # first load with zs > z
    return cfz[k] - z * cf[k]


def tip_deflection(z_ei, ei, zs, f, weights=None, length: float = BLADE_LENGTH, dz: float = 0.01) -> float:
    """``int_0^L (L - z) M(z) / EI(z) dz`` [m] (small slope), EI linearly interpolated from the stations ``z_ei``."""
    n = int(round(length / dz)) + 1
    zf = np.linspace(0.0, length, n)
    m = moment(zf, zs, f, weights)
    return float(np.trapezoid((length - zf) * m / np.interp(zf, z_ei, ei), zf))


def _strips(means: Path):
    d = np.load(means, allow_pickle=True)
    cols = [str(c) for c in d["strip_cols"]]
    s = d["strips"]
    col = {c.split("[")[0]: s[:, i] for i, c in enumerate(cols)}
    return col["r"] - R_HUB, col["dr"], col["Np"], col["Tp"]


def _pct(a: float, b: float) -> float:
    return 100.0 * (a / b - 1.0)


def study_predictions(deck=DECK, shell=SHELL, sonata=SONATA, means=MEANS, principal: bool = False) -> dict:
    """The four numbers of the study (section 0 item 1, section J) in percent; ``principal=True`` uses lo / hi at the elastic centre instead of the diagonal entries."""
    tabs = {"deck": TB.load(deck), "shell": TB.load(shell), "sonata": TB.load(sonata)}
    zs, w, np_, tp = _strips(Path(means))

    def ei(tab, kind):
        if principal:
            return np.array([TB.decompose(k)["lo" if kind == "flap" else "hi"] for k in tab["K"]])
        return np.array([TB.flap(k) if kind == "flap" else TB.edge(k) for k in tab["K"]])

    out, tip = {}, {}
    for name, tab in tabs.items():
        z = np.asarray(tab["z_m"], float)
        tip[("flap", name)] = tip_deflection(z, ei(tab, "flap"), zs, np_, w)
        tip[("edge", name)] = tip_deflection(z, ei(tab, "edge"), zs, tp, w)
    out["flap_shell_vs_sonata_pct"] = _pct(tip["flap", "shell"], tip["flap", "sonata"])
    out["flap_shell_vs_deck_pct"] = _pct(tip["flap", "shell"], tip["flap", "deck"])
    out["flap_deck_vs_sonata_pct"] = _pct(tip["flap", "deck"], tip["flap", "sonata"])
    out["edge_shell_vs_sonata_pct"] = _pct(tip["edge", "shell"], tip["edge", "sonata"])
    out["edge_shell_vs_deck_pct"] = _pct(tip["edge", "shell"], tip["edge", "deck"])
    out["edge_deck_vs_sonata_pct"] = _pct(tip["edge", "deck"], tip["edge", "sonata"])
    out["tip_m"] = {f"{k[0]}_{k[1]}": v for k, v in tip.items()}
    return out


def splice_effect(table_path, clt: dict, means=MEANS) -> dict:
    """Informational (README section 6): replace the stations ``clt['etas']`` of ``table_path`` by the CLT values (``clt['flap']`` = K[4][4]-type, ``clt['edge']`` = K[3][3]-type) and return the change of the EB tip
    deflection in percent, flap under Np and edge under Tp."""
    tab = TB.load(table_path)
    z = np.asarray(tab["z_m"], float)
    zs, w, np_, tp = _strips(Path(means))
    out = {}
    for kind, f, load in (("flap", TB.flap, np_), ("edge", TB.edge, tp)):
        ei = np.array([f(k) for k in tab["K"]])
        new = ei.copy()
        for e, v in zip(clt["etas"], clt[kind]):
            new[int(np.argmin(np.abs(np.asarray(tab["eta"]) - e)))] = v
        out[f"{kind}_pct"] = _pct(tip_deflection(z, new, zs, load, w), tip_deflection(z, ei, zs, load, w))
    return out


if __name__ == "__main__":
    res = {"diagonal_entries": study_predictions(), "principal_ei": study_predictions(principal=True)}
    if len(sys.argv) > 1:  # optional: logs/l5_twoway/t79/clt_stations.json -> the CLT (a) band spliced into each table (informational)
        c = json.loads(Path(sys.argv[1]).read_text())
        clt = {"etas": c["etas"], "flap": [x["a"]["flap"] for x in c["clt"]], "edge": [x["a"]["edge"] for x in c["clt"]]}
        res["clt_spliced_into"] = {name: splice_effect(path, clt) for name, path in (("deck", DECK), ("shell", SHELL), ("sonata", SONATA))}
    print(json.dumps(res, indent=1))
