"""Is a row of elements given the layup of the wrong side of a station? Assigned against windIO skin mass, metre by metre, z 20-50 m (chapter 3: jumps near 25 % and 32 % of the span)."""
import sys; from pathlib import Path
import numpy as np
sys.path[:0] = ['.', 'logs/material_n20']
import importlib.util as iu; m_ = iu.spec_from_file_location("mwhere", "logs/material_n20/where.py"); w_ = iu.module_from_spec(m_); m_.loader.exec_module(w_); skin_material_balance = w_.skin_material_balance
from tests.support.v2_blade import load_raw
y = 'tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml'; n = sys.argv[1]
raw = load_raw(0.25, yaml_file=Path(y).resolve(), es_range=(0.05, 0.25), chord_divisions=None if n == 'h0.25' else int(n))
keep = np.asarray(raw['surfaces']) == 'skin'; zc = np.array([np.mean(np.asarray(raw['nodes'])[e[e >= 0]][:, 2]) for e in raw['elements']]); keep &= (zc > 20) & (zc < 50)
ne = len(keep); raw = {k: (np.asarray(v)[keep] if np.ndim(v) and len(v) == ne and k not in ('nodes', 'tables_json') else v) for k, v in raw.items()}
r = skin_material_balance(raw, y); d = r['detail']; z = d['xyz'][:, 2]; S, A = d['S'].sum(1), d['A'].sum(1)
print(f'#### {n}: skin elements {len(z)}, mass {100 * (A.sum() / S.sum() - 1):+.4f} %'); worst = []
for a in np.arange(20, 50, .5):
    q = (z >= a) & (z < a + .5)
    if q.any(): worst.append((100 * (A[q].sum() / S[q].sum() - 1), a, S[q].sum() / .5, A[q].sum() / .5, q.sum()))
w = np.array(worst); print('largest error of a 0.5 m slice: %.2f %% at z %.1f m' % tuple(w[np.argmax(abs(w[:, 0]))][:2])); print(' z, kg/m in the file, kg/m in the mesh, %'); [print(f'{b:6.1f} {c:9.2f} {e:9.2f} {a:+7.3f}') for a, b, c, e, _ in w]
