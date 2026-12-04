"""L5 two-way T3 / S3: the SONATA BeamDyn blade-file writer (``tools/l5tw_t3_blade.py``).

Round trip: the 6x6 stiffness and mass matrices read back from the written file equal the SONATA arrays at every station
(the file is full precision, ``%.16e``); the header (damping, modal-damping block, station count) is the deck's; the
matrices the file carries are symmetric and positive definite.  The SONATA source is the T71 table
``logs/l3v2/p7n71/sections/sonata_yaml.json`` (SONATA 2026 + ANBA4 on the repo yaml, deck frame); the deck blade file
``tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat`` supplies the station grid and header only.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t3_blade as W  # noqa: E402
import twist_p1 as tp  # noqa: E402

REPO = TOOLS.parent
SONATA_JSON = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"


@pytest.fixture(scope="module")
def written(tmp_path_factory):
    eta, K, M, _ = W.load_sonata(SONATA_JSON)
    out = tmp_path_factory.mktemp("t3blade") / "blade.dat"
    W.write_blade(out, eta, K, M, header_from=DECK)
    return out, eta, K, M


def test_round_trip_equals_sonata(written):
    out, eta, K, M = written
    e2, K2, M2 = tp.parse_blade(out)
    assert len(e2) == 26 == len(eta)
    np.testing.assert_allclose(e2, eta, atol=1e-6)  # 6-decimal station fractions, as the deck
    np.testing.assert_allclose(K2, K, rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(M2, M, rtol=1e-14, atol=0.0)


def test_station_grid_is_the_deck_grid(written):
    out, *_ = written
    e2, _, _ = tp.parse_blade(out)
    ed, _, _ = tp.parse_blade(DECK)
    np.testing.assert_allclose(e2, ed, atol=1e-6)


def test_matrices_symmetric_and_positive_definite(written):
    out, *_ = written
    _, K2, M2 = tp.parse_blade(out)
    for name, A in (("K", K2), ("M", M2)):
        for i, a in enumerate(A):
            d = np.sqrt(np.abs(np.diag(a)))
            s = a / np.outer(d, d)  # unit-diagonal scaling: units of the six DOFs differ by orders of magnitude
            assert np.max(np.abs(s - s.T)) < 1e-6, f"{name}[{i}] not symmetric"
            assert np.linalg.eigvalsh(0.5 * (s + s.T)).min() > 0.0, f"{name}[{i}] not positive definite"


def test_header_is_the_v5_deck_header(written):
    out, *_ = written
    text = out.read_text().splitlines()
    k0 = next(i for i, ln in enumerate(text) if "DISTRIBUTED PROPERTIES" in ln)
    deck = D.bd_blade_v5(DECK.read_text()).splitlines()  # the v4.2 deck file -> v5 layout, exactly what the flex/rigid decks carry
    d0 = next(i for i, ln in enumerate(deck) if "DISTRIBUTED PROPERTIES" in ln)
    assert text[:k0] == deck[:d0]  # damping line (mu) and station count untouched
    assert any("Modal Damping" in ln for ln in text[:k0])


def test_writer_rejects_nonpositive_definite(tmp_path):
    eta, K, M, _ = W.load_sonata(SONATA_JSON)
    bad = K.copy()
    bad[3, 2, 2] = -abs(bad[3, 2, 2])
    with pytest.raises(ValueError, match="positive definite"):
        W.write_blade(tmp_path / "x.dat", eta, bad, M, header_from=DECK)
    assert not (tmp_path / "x.dat").exists()


def test_writer_rejects_asymmetric(tmp_path):
    eta, K, M, _ = W.load_sonata(SONATA_JSON)
    bad = M.copy()
    bad[5, 0, 5] *= 1.01
    with pytest.raises(ValueError, match="symmetric"):
        W.write_blade(tmp_path / "x.dat", eta, K, bad, header_from=DECK)
    assert not (tmp_path / "x.dat").exists()
