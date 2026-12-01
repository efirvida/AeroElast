"""L3 cross-model T9 sanity (not table numbers): diag of the SONATA 6x6 at one station vs the deck's, linear in eta.

    python tools/l3xm_t9_sonata_check.py <sonata_blade.dat> <deck_blade.dat> <eta>
"""
import sys

import numpy as np


def stations(path):
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if 'DISTRIBUTED PROPERTIES' in l.upper()) + 1
    rows = [l.split() for l in lines[i:] if l.strip()]
    out, k = {}, 0
    while k < len(rows):
        if len(rows[k]) == 1:
            eta = float(rows[k][0])
            blk = np.array([[float(v) for v in r] for r in rows[k + 1:k + 13]])
            out[eta] = (blk[:6], blk[6:])
            k += 13
        else:
            k += 1
    return out


def at(st, eta):
    e = np.array(sorted(st))
    return [np.array([np.interp(eta, e, [st[x][b][i, i] for x in e]) for i in range(6)]) for b in (0, 1)]


son, deck, eta = stations(sys.argv[1]), stations(sys.argv[2]), float(sys.argv[3])
(Ks, Ms), (Kd, Md) = at(son, eta), at(deck, eta)
for name, a, b in (('K33 EA', Ks[2], Kd[2]), ('K44', Ks[3], Kd[3]), ('K55', Ks[4], Kd[4]), ('K66 GJ', Ks[5], Kd[5]), ('M11 mass/len', Ms[0], Md[0])):
    print(f'{name:14s} sonata {a:.4e} deck(interp) {b:.4e} ratio {a / b:.3f}')
