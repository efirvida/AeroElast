"""L3 cross-model T9: IEA-3.4 ElastoDyn deck in OpenFAST v5 format and the parked-modal smoke case.

python tools/l3xm_t9_ed_case.py convert   # upstream ElastoDyn main -> v5 layout (format only); writes v5/ and of_ed_modal/ed_0
python tools/l3xm_t9_ed_case.py convert-bd   # upstream BeamDyn primary + blade files -> v5 layout (format only); writes v5/
python tools/l3xm_t9_ed_case.py record    # sha256 of every converted/derived file into v5/conversion.json (run last)
python tools/l3xm_t9_ed_case.py build     # logs/l3xm/t9/ed_modal/ed_0/case.fst + run.sbatch (one job, sequana_cpu_dev)
sbatch logs/l3xm/t9/ed_modal/run.sbatch
python tools/l3xm_t9_ed_case.py post      # modes.json (smoke only: frequencies are NOT table numbers) + termination check

Why a conversion: the pinned upstream ``IEA-3.4-130-RWT_ElastoDyn.dat`` is the AeroElasticSE layout, which OpenFAST v5 refuses (the
same as IEA-22, odd/tasks/gmsh-direct-physical-tests.md L8).  The labelled parameters that the v5 reader requires and the file lacks
are all neutral: ``PitchDOF`` (False), ``PtfmRefxt``/``PtfmRefyt`` (0, the platform reference point of a land-based turbine),
``PBrIner(1-3)`` and ``BlPIner(1-3)`` (0, pitch bearing and blade pitch inertia, only used with PitchDOF), ``HubIner_Teeter`` (0, only
two-blade teeter) and the NODE OUTPUTS block (``BldNd_BladesOut``, ``BldNd_BlOutNd``, empty OutList).  Their layout is taken from the
IEA-15 v5 ``ed_0`` file (the template of the IEA-15 conversion, odd/tasks/openfast-beamdyn-modal-arbiter.md); every other line, i.e.
every IEA-3.4 turbine value, is the upstream line untouched.  This is a better-founded conversion than the IEA-22 merge (which
copied the IEA-15 file and replaced 123 values): no IEA-15 value enters, 13 labelled lines and one block are added.

BeamDyn (``convert-bd``): the upstream primary file carries the pitch-actuator section that v5 BeamDyn no longer reads (v5 then fails at
``NNodeOuts``, observed: ``logs/l3xm/t9/bd_format_probe``) and lacks the node-output block; the blade file lacks the MODAL DAMPING
block (the same two format updates as the IEA-15 BeamDyn deck).  Removed: the 5-line PITCH ACTUATOR section; added: the node-output block
and ``n_modes 1 / zeta 0``; the ``BldFile`` name points to the v5 blade copy.  Values (keypoints, order_elem 10, quadrature 2, refine 2,
damp_type 1, mu) are the upstream ones; case builders (T10) set what a case needs.

The parked-modal case ``of_ed_modal/ed_0`` is the analogue of ``tests/IEA22MW/of_ed_modal/ed_0``: ElastoDyn only, rotor parked,
gravity 0, only FlapDOF1/FlapDOF2/EdgeDOF on, BlPitch 0 (the upstream file carries 0.01745, an obvious radians-for-degrees value),
module OutLists empty, the primary file is the IEA-15 v5 ``ed_0/case.fst`` with the ElastoDyn path replaced.  Everything else of the
turbine is the upstream value (PreCone -3, ShftTilt -5, TipRad, masses...).
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
import of_bd_blade_modal as m  # noqa: E402

REF = ROOT / 'tests/IEA34/reference/openfast'
V5 = REF / 'v5'
CASE = REF / 'of_ed_modal/ed_0'
LOGS = ROOT / 'logs/l3xm/t9/ed_modal'
TEMPLATE = ROOT / 'tests/IEA15MW/of_bd_modal/ed_0'
UPSTREAM_ED = REF / 'IEA-3.4-130-RWT_ElastoDyn.dat'

# (label, value, comment, anchor label after which the line is inserted, or ('before', label))
INSERT = [
    ('PitchDOF', 'False', '- Blade pitch DOF (flag)', 'EdgeDOF'),
    ('PtfmRefxt', '0.0', '- Downwind distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)', ('before', 'PtfmRefzt')),
    ('PtfmRefyt', '0.0', '- Lateral distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)', ('before', 'PtfmRefzt')),
    ('PBrIner(1)', '0.0', '- Pitch bearing inertia, blade 1 (kg m^2)', 'TipMass(3)'),
    ('PBrIner(2)', '0.0', '- Pitch bearing inertia, blade 2 (kg m^2)', 'TipMass(3)'),
    ('PBrIner(3)', '0.0', '- Pitch bearing inertia, blade 3 (kg m^2) [unused for 2 blades]', 'TipMass(3)'),
    ('BlPIner(1)', '0.0', '- Blade pitch inertia, blade 1 (kg m^2)', 'TipMass(3)'),
    ('BlPIner(2)', '0.0', '- Blade pitch inertia, blade 2 (kg m^2)', 'TipMass(3)'),
    ('BlPIner(3)', '0.0', '- Blade pitch inertia, blade 3 (kg m^2) [unused for 2 blades]', 'TipMass(3)'),
    ('HubIner_Teeter', '0', '- Hub inertia about teeter axis (2-blades) (kg m^2)', 'HubIner'),
]
NODE_BLOCK = ('---------------------- NODE OUTPUTS --------------------------------------\n'
              '          1   BldNd_BladesOut  - Blades to output\n'
              '         99   BldNd_BlOutNd   - Blade nodes on each blade (currently unused)\n'
              '              OutList     - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx, ElastoDyn_Nodes tab for a listing of available output channels, (-)\n'
              'END of input file (the word "END" must appear in the first 3 columns of this last OutList line)\n')


def label_of(line):
    mt = re.match(r'^[ \t]*\S+[ \t]+(\w[\w()]*)[ \t]+-', line)
    return mt[1] if mt else None


def convert_text(src):
    """Upstream (AeroElasticSE) ElastoDyn main text -> v5 layout; returns (text, inserted labels)."""
    lines = src.splitlines(keepends=True)
    present = {label_of(l) for l in lines}
    if any(lab in present for lab, *_ in INSERT):
        raise ValueError('the file already carries v5 parameters; nothing to convert')
    out, done = [], []
    pending_after = {}
    for lab, val, com, anchor in INSERT:
        if isinstance(anchor, tuple):
            continue
        pending_after.setdefault(anchor, []).append((lab, val, com))
    pending_before = {}
    for lab, val, com, anchor in INSERT:
        if isinstance(anchor, tuple):
            pending_before.setdefault(anchor[1], []).append((lab, val, com))
    fmt = '{:<22} {:<11} {}\n'
    for line in lines:
        lab = label_of(line)
        for l2, v2, c2 in pending_before.pop(lab, []) if lab else []:
            out.append(fmt.format(v2, l2, c2))
            done.append(l2)
        out.append(line)
        for l2, v2, c2 in pending_after.pop(lab, []) if lab else []:
            out.append(fmt.format(v2, l2, c2))
            done.append(l2)
    if pending_after or pending_before:
        raise ValueError(f'anchors not found: {sorted(pending_after) + sorted(pending_before)}')
    text = ''.join(out)
    # the final "END" line of the OutList is followed by the dashed rule: add the node block after the END line
    text, n = re.subn(r'(^END of input file[^\n]*\n)', lambda mt: mt[1] + NODE_BLOCK, text, count=1, flags=re.M)
    if n != 1:
        raise ValueError('END line not found')
    return text, done


def convert():
    V5.mkdir(parents=True, exist_ok=True)
    CASE.mkdir(parents=True, exist_ok=True)
    src = UPSTREAM_ED.read_text()
    text, inserted = convert_text(src)
    (V5 / 'IEA-3.4-130-RWT_ElastoDyn_v5.dat').write_text(text)
    # parked-modal harness
    ed = m.empty_outputs(text)
    for key in re.findall(r'^\s*(?:True|False)\s+(\w*DOF\w*)\s', ed, re.M):
        ed = m.replace(ed, key, 'True' if key in ('FlapDOF1', 'FlapDOF2', 'EdgeDOF') else 'False')
    for key, value in {'RotSpeed': 0.0, 'SumPrint': 'False',
                       'TwrFile': f'"{REF / "IEA-3.4-130-RWT_ElastoDyn_tower.dat"}"'}.items():
        ed = m.replace(ed, key, value)
    for i in range(1, 4):
        ed = m.replace(ed, f'BlPitch({i})', 0)
        ed = m.replace(ed, f'BldFile{i}', f'"{REF / "IEA-3.4-130-RWT_ElastoDyn_blade.dat"}"')
    (CASE / 'ed.dat').write_text(ed)
    fst = (TEMPLATE / 'case.fst').read_text()
    fst = m.replace(fst, 'EDFile', f'"{CASE / "ed.dat"}"')
    for i in range(1, 4):
        fst = m.replace(fst, f'BDBldFile({i})', f'"{REF / "IEA-3.4-130-RWT_BeamDyn.dat"}"')   # unused with CompElast=1; a valid file
    (CASE / 'case.fst').write_text(fst)
    changed = {}
    for key in ('RotSpeed', 'BlPitch(1)', 'ShftTilt', 'PreCone(1)', 'TipRad', 'HubRad', 'NumBl', 'BldNodes', 'TwrNodes'):
        mt = re.search(rf'^[ \t]*(\S+)[ \t]+{re.escape(key)}[ \t]', src, re.M)
        mt2 = re.search(rf'^[ \t]*(\S+)[ \t]+{re.escape(key)}[ \t]', ed, re.M)
        changed[key] = [mt[1], mt2[1]]
    rec = {'source': 'tests/IEA34/reference/openfast/IEA-3.4-130-RWT_ElastoDyn.dat (sha256 in source.json)',
           'tool': 'tools/l3xm_t9_ed_case.py convert', 'target_format': 'OpenFAST v5.0.0 ElastoDyn main (layout of tests/IEA15MW/of_bd_modal/ed_0/ed.dat)',
           'v5_file': 'v5/IEA-3.4-130-RWT_ElastoDyn_v5.dat: upstream lines untouched, these labelled lines added',
           'inserted_labels': inserted, 'inserted_block': 'NODE OUTPUTS (BldNd_BladesOut 1, BldNd_BlOutNd 99, empty OutList)',
           'harness': 'of_ed_modal/ed_0/{ed.dat,case.fst}: parked, FlapDOF1/FlapDOF2/EdgeDOF only, RotSpeed 0, BlPitch 0, OutLists empty, tower/blade file paths absolute; '
                      'case.fst = IEA-15 v5 ed_0/case.fst with EDFile and BDBldFile replaced',
           'values_upstream_vs_harness': changed}
    (V5 / 'conversion.json').write_text(json.dumps(rec, indent=1) + '\n')
    print(json.dumps(rec['values_upstream_vs_harness']))
    print('inserted', inserted)


BD_NODE_BLOCK = ('====== Outputs for all blade stations (same ending as above for B1N1.... =========================== (optional\n'
                 '   "All"          BldNd_BlOutNd       - Future feature will allow selecting a portion of the nodes to output. \n'
                 '                  OutList             - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx, BeamDyn_Nodes tab for a listing of available output channels, (-)\n'
                 'END of input file (the word "END" must appear in the first 3 columns of this last OutList line)\n')


def convert_bd():
    V5.mkdir(parents=True, exist_ok=True)
    prim = (REF / 'IEA-3.4-130-RWT_BeamDyn.dat').read_text()
    blade = (REF / 'IEA-3.4-130-RWT_BeamDyn_Blade.dat').read_text()
    prim, n = re.subn(r'^-+ PITCH ACTUATOR PARAMETERS -+\n(?:[^\n]*(?:UsePitchAct|PitchJ|PitchK|PitchC)[^\n]*\n){4}', '', prim, flags=re.M)
    if n != 1:
        raise ValueError('pitch actuator section not found')
    prim, n = re.subn(r'(^END of input file[^\n]*\n)(-+\n)?', lambda mt: mt[1] + BD_NODE_BLOCK, prim, count=1, flags=re.M)
    if n != 1:
        raise ValueError('END line not found')
    prim = m.replace(prim, 'BldFile', '"IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat"')
    blade, n = re.subn(r'(^[ \t]*-+ DISTRIBUTED PROPERTIES)', ' ---------------------- MODAL DAMPING --------------------------------------\n'
                       '1 n_modes - Number of modal damping coefficients (unused)\n0 zeta - Modal damping coefficients (unused)\n' + r'\1', blade, count=1, flags=re.M)
    if n != 1:
        raise ValueError('DISTRIBUTED PROPERTIES header not found')
    (V5 / 'IEA-3.4-130-RWT_BeamDyn_v5.dat').write_text(prim)
    (V5 / 'IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat').write_text(blade)
    rec_path = V5 / 'conversion.json'
    rec = json.loads(rec_path.read_text()) if rec_path.exists() else {}
    rec['beamdyn'] = {'tool': 'tools/l3xm_t9_ed_case.py convert-bd',
                      'primary': 'v5/IEA-3.4-130-RWT_BeamDyn_v5.dat: PITCH ACTUATOR section removed (UsePitchAct, PitchJ, PitchK, PitchC), node-output block appended, BldFile -> the v5 blade copy',
                      'blade': 'v5/IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat: MODAL DAMPING block (n_modes 1, zeta 0) added before DISTRIBUTED PROPERTIES; distributed stiffness/mass lines untouched'}
    rec_path.write_text(json.dumps(rec, indent=1) + '\n')
    print('wrote', V5 / 'IEA-3.4-130-RWT_BeamDyn_v5.dat', V5 / 'IEA-3.4-130-RWT_BeamDyn_Blade_v5.dat')


def record():
    import hashlib
    rec_path = V5 / 'conversion.json'
    rec = json.loads(rec_path.read_text())
    files = sorted(V5.glob('*.dat')) + [CASE / 'ed.dat', CASE / 'case.fst']
    rec['sha256'] = {str(p.relative_to(REF)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    rec_path.write_text(json.dumps(rec, indent=1) + '\n')
    print(json.dumps(rec['sha256'], indent=1))


def build():
    out = LOGS / 'ed_0'
    out.mkdir(parents=True, exist_ok=True)
    (out / 'case.fst').write_text((CASE / 'case.fst').read_text())
    script = ['#!/bin/bash', '#SBATCH -p sequana_cpu_dev', '#SBATCH --ntasks=1', '#SBATCH --time=15',
              f'#SBATCH -o {LOGS}/run-%j.out', 'export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1', f'cd {ROOT}',
              f'{m.BINARY} -v | head -12',
              f'{m.BINARY} {out / "case.fst"} > {out / "openfast.log"} 2>&1']
    (LOGS / 'run.sbatch').write_text('\n'.join(script) + '\n')
    print('sbatch', LOGS / 'run.sbatch')


def post():
    """Smoke check: termination + MBC3 modes of the one linearization (frequencies are not table numbers)."""
    out = LOGS / 'ed_0'
    ok = 'OpenFAST terminated normally.' in (out / 'openfast.log').read_text()
    res = {'terminated_normally': ok, 'lin_files': sorted(p.name for p in out.glob('*.lin'))}
    if ok:
        m.INPUTS, m.LOGS = CASE.parent, LOGS
        m.post('ed_0', 1)
    (LOGS / 'smoke.json').write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(res))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('step', choices=('convert', 'convert-bd', 'record', 'build', 'post'))
    {'convert': convert, 'convert-bd': convert_bd, 'record': record, 'build': build, 'post': post}[ap.parse_args().step]()
