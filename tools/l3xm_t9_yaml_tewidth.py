"""L3 cross-model T9: derived copy of the IEA-3.4 yaml with the TE-reinforcement anchors resolved from their own ``width``.

    python tools/l3xm_t9_yaml_tewidth.py [out.yaml]       # default logs/l3xm/t9/yaml/IEA-3.4-130-RWT_tewidth.yaml

The official windIO 2.1.1 yaml (tests/IEA34/reference/upstream, never edited) defines the two TE-reinforcement anchors with a ``width`` (0.4, grid
0.1-0.8) and ``defines: start_nd_arc`` (PS, end fixed at TE = 1) / ``defines: end_nd_arc`` (SS, start fixed at TE = 0), and ALSO carries placeholder
explicit arrays: ``TE_reinforcement_PS.start_nd_arc`` is a YAML alias (``*id003``) of the fiber_orientation dictionary of the layer above (values 0.0)
and ``TE_reinforcement_SS.end_nd_arc`` is ``values [1.0, 1.0]``.  A reader that takes the explicit arrays (SONATA's ``converter_WT``, which
ignores ``width``/``defines``) gets both reinforcements spanning the whole airfoil [0, 1] and the PS filler ending at arc 0.0.  The windIO 2.0 file
of the same repository (commit 824f8d65, ``width 0.4`` with ``fixed: TE``) gives PS start = 1 - 0.4 = 0.6 and SS end = 0 + 0.4 = 0.4.  This tool
writes a copy with exactly those two arrays made explicit; nothing else changes (each replacement is asserted to match once).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml'
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'logs/l3xm/t9/yaml/IEA-3.4-130-RWT_tewidth.yaml'

txt = SRC.read_text()
ps_old = ('                  end_nd_arc:\n                      anchor:\n                          name: TE\n                          handle: end_nd_arc\n'
          '                  start_nd_arc: *id003\n')
ps_new = ('                  end_nd_arc:\n                      anchor:\n                          name: TE\n                          handle: end_nd_arc\n'
          '                  start_nd_arc:\n                      grid: [0.1, 0.8]\n                      values: [0.6, 0.6]\n')
ss_old = ('                  end_nd_arc:\n                      grid: [0.1, 0.8]\n                      values: [1.0, 1.0]\n')
anchors_ss = txt.index('-  name: TE_reinforcement_SS', txt.index('            anchors:'))
assert txt.count(ps_old) == 1
txt = txt.replace(ps_old, ps_new)
head, tail = txt[:anchors_ss], txt[anchors_ss:]
assert tail.count(ss_old) == 1, tail.count(ss_old)
tail = tail.replace(ss_old, '                  end_nd_arc:\n                      grid: [0.1, 0.8]\n                      values: [0.4, 0.4]\n')
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(head + tail)
print('wrote', OUT)
