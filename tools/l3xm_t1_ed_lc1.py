"""L3 cross-model T1: S-2 LC1 (gravity, parked) tip deflection from a real OpenFAST v5 + ElastoDyn run, for any configured blade.

python tools/l3xm_t1_ed_lc1.py [--blade iea15] [--chord-divisions 20] build   # decks under logs/l3xm/<blade>/N<N>/ed_lc1/<case>/
sbatch logs/l3xm/<blade>/N<N>/ed_lc1/run.sbatch                              # one job, three serial ElastoDyn runs (a few seconds each)
python tools/l3xm_t1_ed_lc1.py [--blade ...] post                            # results.json + report.md from the OpenFAST text outputs

Physical case (odd/tasks/l3-cross-model-multiblade.md S1 a; reference: tests/IEA15MW/bd_static/LC1-p60-*, BD GLOBAL gravity
(-9.81, 0, 0), root DCM identity, blade along z, tip BD x = shell uy): the blade axis is perpendicular to gravity and the
gravity vector points along -x_b (upwind flap direction of the OpenFAST blade frame).  ElastoDyn has one scalar gravity acting
along -Z of the inertial frame, so the blade flap direction is made vertical by a 90 deg shaft tilt: the rotor plane is
horizontal, the shaft is vertical, the blade is horizontal at every azimuth.  PreCone = 0 (the BD deck has no cone).
Gravity is the nominal 9.81 m/s^2: the S-5 scaled LC1 of a blade (``Blade.s2_factors``) is linear in g, so scale this run's tip by it.

Template: the blade's v5-format ElastoDyn-only harness (``Blade.ed_case``: case.fst + ed.dat; IEA-15 ``tests/IEA15MW/of_bd_modal/ed_0``,
IEA-22 ``tests/IEA22MW/of_ed_modal/ed_0``), read only.  Only parameters listed in CASES / COMMON are changed, each with exactly one
occurrence (of_bd_blade_modal.replace).  The blade distributions are the blade's official ElastoDyn blade file (``Blade.ed_blade``).
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
import l3xm_blade as B  # noqa: E402
import of_bd_blade_modal as m  # noqa: E402

BINARY = m.BINARY
G = 9.81
CHANNELS = ['TipDxb1', 'TipDyb1', 'TipDzb1', 'TipDxc1', 'TipDyc1', 'OoPDefl1', 'IPDefl1', 'TipRDxb1', 'TipRDyb1',
            'RootFxb1', 'RootFyb1', 'RootFzb1', 'RootMxb1', 'RootMyb1', 'RootMzb1', 'RotSpeed', 'Azimuth']

# name: (ShftTilt deg, blade structural damping % of critical or None = official file, TMax s)
CASES = {
    'ed_lc1_official': (+90.0, None, 1000.0),    # the case that is reported: official damping, long enough to decay
    'ed_lc1_damp50': (+90.0, 50.0, 100.0),       # same physics, modal damping 50 % so the equilibrium is reached fast
    'ed_lc1_signcheck': (-90.0, 50.0, 100.0),    # mirrored tilt: gravity along +x_b, tip must move +x_b by the same amount
}
COMMON = {'Gravity': G, 'TStart': 0.0, 'DT_Out': 0.05, 'Linearize': 'False', 'SumPrint': 'False'}


def damping_keys(blade_txt):
    """The three modal-damping labels of an ElastoDyn blade file (``BldFlDmp1`` or ``BldFlDmp(1)`` spelling, whichever the file uses)."""
    keys = [mt[1] for mt in re.finditer(r'^[ \t]*\S+[ \t]+(Bld(?:Fl|Ed)Dmp\(?\d\)?)[ \t]', blade_txt, flags=re.M)]
    if len(keys) != 3:
        raise ValueError(f'expected 3 blade damping parameters, found {keys}')
    return keys


def official_damping_pct(blade_txt):
    """The structural damping [% of critical] of the official file: the three values must agree to be one number."""
    vals = {float(re.search(rf'^[ \t]*(\S+)[ \t]+{re.escape(k)}[ \t]', blade_txt, flags=re.M)[1]) for k in damping_keys(blade_txt)}
    return vals.pop() if len(vals) == 1 else sorted(vals)


def build(run):
    template = run.blade.require('ed_case')
    blade_official = run.blade.require('ed_blade')
    out = run.make('ed_lc1')
    fst0 = (template / 'case.fst').read_text()
    ed0 = (template / 'ed.dat').read_text()
    blade_txt = blade_official.read_text()
    jobs = []
    for name, (tilt, damp, tmax) in CASES.items():
        d = out / name
        d.mkdir(exist_ok=True)
        fst = fst0
        for key, value in {**COMMON, 'TMax': tmax, 'EDFile': f'"{d / "ed.dat"}"'}.items():
            fst = m.replace(fst, key, value)
        # the BeamDyn files are unused with CompElast=1 but the template carries the names; keep them valid
        for i in range(1, 4):
            fst = m.replace(fst, f'BDBldFile({i})', f'"{template / "bd.dat"}"')
        ed = ed0
        for key, value in {'ShftTilt': tilt, 'OutFile': 2, 'SumPrint': 'True'}.items():
            ed = m.replace(ed, key, value)
        for i in (1, 2, 3):
            ed = m.replace(ed, f'PreCone({i})', 0.0)
        blade_txt_case = blade_txt
        if damp is not None:
            for key in damping_keys(blade_txt):
                blade_txt_case = m.replace(blade_txt_case, key, damp)
        blade = d / 'ed_blade.dat'
        blade.write_text(blade_txt_case)
        for i in (1, 2, 3):
            ed = m.replace(ed, f'BldFile{i}', f'"{blade}"')
        # module output list: insert after the first (blade/tower) OutList line, before its END
        outlist = ''.join(f'"{c}"\n' for c in CHANNELS)
        ed, n = re.subn(r'(^[ \t]+OutList[ \t]+- The next line\(s\)[^\n]*\n)', lambda mt: mt[1] + outlist, ed, count=1, flags=re.M)
        assert n == 1
        (d / 'ed.dat').write_text(ed)
        (d / 'case.fst').write_text(fst)
        jobs.append(f'{BINARY} {d / "case.fst"} > {d / "openfast.log"} 2>&1')
        print(name, d / 'case.fst')
    script = ['#!/bin/bash', '#SBATCH -p sequana_cpu_dev', '#SBATCH --ntasks=1', '#SBATCH --time=15',
              f'#SBATCH -o {out}/run-%j.out', 'export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1', f'cd {ROOT}'] + jobs
    (out / 'run.sbatch').write_text('\n'.join(script) + '\n')
    print('sbatch', out / 'run.sbatch')


def read_out(path):
    lines = path.read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.split()[:1] == ['Time'])
    head = lines[i].split()
    import numpy as np
    data = np.array([[float(v) for v in l.split()] for l in lines[i + 2:] if l.strip()])
    return head, data


def settle(t, y, tol):
    """First time after which |y - y_final| stays within tol * |y_final|."""
    import numpy as np
    bad = np.nonzero(np.abs(y - y[-1]) > tol * abs(y[-1]))[0]
    return float(t[bad[-1] + 1]) if len(bad) and bad[-1] + 1 < len(t) else float(t[0] if not len(bad) else t[-1])


def post(run):
    import numpy as np
    out = run.dir('ed_lc1')
    damping_official = official_damping_pct(run.blade.require('ed_blade').read_text())
    res = {'blade': run.blade.key, 'chord_divisions': run.n, 'cases': {}}
    for name, (tilt, damp, tmax) in CASES.items():
        d = out / name
        log = (d / 'openfast.log').read_text() if (d / 'openfast.log').exists() else ''
        if 'OpenFAST terminated normally.' not in log:
            res['cases'][name] = {'status': 'not finished normally'}
            continue
        head, data = read_out(d / 'case.out')
        t = data[:, 0]
        col = {c: data[:, head.index(c)] for c in head if c != 'Time'}
        y = col['TipDxb1']
        last = t >= t[-1] - 10.0
        window = float((y[last].max() - y[last].min()) / abs(y[-1]))
        # first time from which every 10 s window has a peak-to-peak below 0.1 % of the final value
        dt = float(t[1] - t[0])
        w = int(round(10.0 / dt))
        p2p = np.array([y[k:k + w + 1].max() - y[k:k + w + 1].min() for k in range(len(t) - w)]) / abs(y[-1])
        okw = np.nonzero(p2p >= 1e-3)[0]
        t_win = float(t[okw[-1] + 1]) if len(okw) else float(t[0])
        res['cases'][name] = {'shaft_tilt_deg': tilt, 'blade_damping_pct': damp if damp is not None else f'official {damping_official}',
                              'tmax_s': tmax, 'n_rows': int(len(t)),
                              'TipDxb1_final_m': float(y[-1]), 'TipDxb1_mean_last10s_m': float(y[last].mean()),
                              'last10s_peak_to_peak_rel': window, 'last10s_criterion_0.1pct': bool(window < 1e-3),
                              'time_to_10s_window_p2p_below_0.1pct_s': t_win, 'time_to_within_1pct_s': settle(t, y, 1e-2), 'time_to_within_0.1pct_s': settle(t, y, 1e-3),
                              **{f'{c}_final': float(col[c][-1]) for c in col if c not in ('RotSpeed',)}}
    (out / 'results.json').write_text(json.dumps(res, indent=2) + '\n')
    (out / 'report.md').write_text(report_md(run, res))
    print(json.dumps(res, indent=2))


def report_md(run, res):
    """Markdown summary read from ``res`` (the post-processed results); every number is a measured one, nothing is typed in."""
    ref = run.blade.bd_static_nominal
    bd = None if ref is None else ref['LC1']
    lines = [f'# {run.blade.label}: ElastoDyn LC1 (gravity, parked) tip deflection, OpenFAST v5 + ElastoDyn', '',
             '| case | shaft tilt [deg] | damping [%] | TMax [s] | TipDxb1 final [m] | last-10 s p-p / final | settled (10 s window < 0.1 %) from [s] |', '|---|---|---|---|---|---|---|']
    for name, r in res['cases'].items():
        if 'status' in r:
            lines.append(f'| {name} | {r["status"]} | | | | | |')
            continue
        lines.append(f'| {name} | {r["shaft_tilt_deg"]:+.0f} | {r["blade_damping_pct"]} | {r["tmax_s"]:g} | {r["TipDxb1_final_m"]:.6f} | '
                     f'{r["last10s_peak_to_peak_rel"]:.2e} | {r["time_to_10s_window_p2p_below_0.1pct_s"]:.1f} |')
    official = res['cases'].get('ed_lc1_official', {})
    if 'TipDxb1_final_m' in official and bd is not None:
        e = official['TipDxb1_final_m']
        status = 'provisional - see the blade TODOs' if 'bd_static_nominal' in run.blade.todo else 'recorded'
        lines += ['', f'ElastoDyn tip {e:.6f} m vs the BD deck at the nominal load {bd:.6f} m ({100 * (e / bd - 1):+.2f} %; BD value: `Blade.bd_static_nominal`, {status}).']
    return '\n'.join(lines) + '\n'


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument('action', choices=['build', 'post'])
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    try:
        {'build': build, 'post': post}[a.action](run)
    except B.MissingBladeInput as exc:
        raise SystemExit(str(exc)) from exc
    B.print_todos(run.blade)


if __name__ == '__main__':
    main()
