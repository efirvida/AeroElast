"""L5 two-way T53 (H-W3a): the node sets of the TE-excluded reads of ``tools/l5tw_t53_reads.py`` (README A.3 items 3-5).

The estimators themselves are the production ones of ``l5tw_t33_twist_diag`` (tested there / by T41); here only what T53 adds is pinned: which nodes each read sees,
that the production-style weights are kept for the arc read and dropped for the equal one, and that a ring without a junction window yields NaN instead of a silent fallback.
"""

import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t53_reads as R  # noqa: E402


class FakeReaders:
    """Records the reader and the node set of every ``deg`` call."""

    def __init__(self, window):
        self.calls = []
        self.skin, self.equal, self.full = "skin", "equal", "full"
        self.m = SimpleNamespace(window=lambda z, g: window)

    def deg(self, reader, nodes):
        self.calls.append((reader, np.asarray(nodes).tolist()))
        return float(len(nodes))


def _geom(monkeypatch, f):
    monkeypatch.setattr(R.T33, "ring_geometry", lambda m, ring: {"f": np.asarray(f, float)})


RING_FULL = np.arange(10, 20)
RING_SKIN = np.arange(10, 17)  # nodes 17-19 are web-only
F = [
    0.0,
    0.05,
    0.1,
    0.3,
    0.5,
    0.7,
    0.95,
    0.4,
    0.45,
    0.5,
]  # node 16 is ahead of the leading outer junction (nose)
WINDOW = (0.7, 0.3, 0.9, 0.1)


def test_te_panel_nodes_are_left_out_of_every_te_excluded_read(monkeypatch):
    _geom(monkeypatch, F)
    rd = FakeReaders(WINDOW)
    out = R.te_reads(rd, RING_SKIN, RING_FULL, 110.0)
    assert (
        out["n_skin_removed"] == 2
        and out["n_skin"] == 7
        and out["n_full"] == 10
        and out["f_min"] == 0.1
    )
    skin_kept = [12, 13, 14, 15, 16]
    assert rd.calls == [
        ("skin", skin_kept),
        ("equal", skin_kept),
        ("full", [12, 13, 14, 15, 16, 17, 18, 19]),
        ("skin", [12, 13, 14, 15]),
    ]  # last: skin between the outer junctions (f <= 0.9, so the nose node 16 at 0.95 is out)
    assert (
        out["skin_noTE_arc"] == 5.0
        and out["skin_noTE_equal"] == 5.0
        and out["full_noTE_arc"] == 8.0
        and out["skin_between_arc"] == 4.0
    )


def test_a_ring_without_a_junction_window_reads_nan_and_calls_no_estimator(monkeypatch):
    _geom(monkeypatch, F)
    rd = FakeReaders(None)
    out = R.te_reads(rd, RING_SKIN, RING_FULL, 110.0)
    assert rd.calls == []
    assert all(
        math.isnan(out[k])
        for k in ("skin_noTE_arc", "skin_noTE_equal", "full_noTE_arc", "skin_between_arc")
    )
    assert out["n_skin_removed"] is None


def test_the_junction_node_at_the_window_edge_is_kept(monkeypatch):
    _geom(monkeypatch, [0.0, 0.1 - 1e-12, 0.1, 0.3, 0.5, 0.7, 0.9, 0.4, 0.45, 0.5])
    rd = FakeReaders(WINDOW)
    R.te_reads(rd, RING_SKIN, RING_FULL, 110.0)
    assert rd.calls[0][1] == [11, 12, 13, 14, 15, 16]


def test_the_station_is_the_0_95_R_radius_of_the_rotor():
    assert R.STATION == 0.95
    assert R.T33.R_ROTOR * R.STATION == 114.9215
