"""L3 cross-model T9: pin the OpenFAST input files of a blade to an upstream commit and write ``source.json``.

    python tools/l3xm_t9_pin.py iea34 <clone_of_IEA-3.4-130-RWT> [--copy]
    python tools/l3xm_t9_pin.py iea22 <clone_of_IEA-22-280-RWT>

For each file of the blade's list the bytes at the pinned commit are read with ``git show`` from the clone (the clone is only read),
compared with the repository copy under ``tests/<blade>/reference/openfast/`` and recorded (path, git blob, sha256, bytes).  With
``--copy`` a missing destination file is written from the commit (an existing one is never overwritten; a mismatch is an error).
The dates are the commit date of the pinned commit and the day of the run.  Nothing outside ``tests/<blade>/reference/openfast/``
is touched.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

CONFIG = {
    'iea34': {
        'repository': 'https://github.com/IEAWindSystems/IEA-3.4-130-RWT',
        # last commit that changed yaml/IEA-3.4-130-RWT.yaml; the yaml of the repository is byte-identical to this blob
        'commit': 'fa44294bd2ac0cfe4b8e426f79f709df4588ecab',
        'dest': ROOT / 'tests/IEA34/reference/openfast',
        'yaml': ('yaml/IEA-3.4-130-RWT.yaml', ROOT / 'tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml'),
        'files': {name: f'openfast/{name}' for name in (
            'IEA-3.4-130-RWT.fst', 'IEA-3.4-130-RWT_ElastoDyn.dat', 'IEA-3.4-130-RWT_ElastoDyn_blade.dat',
            'IEA-3.4-130-RWT_ElastoDyn_tower.dat', 'IEA-3.4-130-RWT_BeamDyn.dat', 'IEA-3.4-130-RWT_BeamDyn_Blade.dat')},
    },
    'iea22': {
        'repository': 'https://github.com/IEAWindSystems/IEA-22-280-RWT',
        'commit': '7c3cf5df656774bafc6909a92dae8d12f734b122',
        'dest': ROOT / 'tests/IEA22MW/reference/openfast',
        'yaml': ('windIO/IEA-22-280-RWT.yaml', ROOT / 'tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml'),
        'files': {
            'IEA-22-280-RWT-Monopile.fst': 'OpenFAST/IEA-22-280-RWT-Monopile/IEA-22-280-RWT-Monopile.fst',
            'IEA-22-280-RWT_ElastoDyn.dat': 'OpenFAST/IEA-22-280-RWT-Monopile/IEA-22-280-RWT_ElastoDyn.dat',
            'IEA-22-280-RWT_ElastoDyn_tower.dat': 'OpenFAST/IEA-22-280-RWT-Monopile/IEA-22-280-RWT_ElastoDyn_tower.dat',
            'IEA-22-280-RWT_ElastoDyn_blade.dat': 'OpenFAST/IEA-22-280-RWT/IEA-22-280-RWT_ElastoDyn_blade.dat',
            'IEA-22-280-RWT_BeamDyn.dat': 'OpenFAST/IEA-22-280-RWT/IEA-22-280-RWT_BeamDyn.dat',
            'IEA-22-280-RWT_BeamDyn_Blade.dat': 'OpenFAST/IEA-22-280-RWT/IEA-22-280-RWT_BeamDyn_Blade.dat'},
    },
}


def git(clone, *args):
    return subprocess.run(['git', '-C', str(clone), *args], check=True, capture_output=True).stdout


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('blade', choices=sorted(CONFIG))
    ap.add_argument('clone', type=Path)
    ap.add_argument('--copy', action='store_true', help='write destination files that are missing')
    a = ap.parse_args()
    cfg = CONFIG[a.blade]
    commit = cfg['commit']
    full = git(a.clone, 'rev-parse', f'{commit}^{{commit}}').decode().strip()
    if full != commit:
        sys.exit(f'commit {commit} resolved to {full}')
    date = git(a.clone, 'show', '-s', '--format=%cs', commit).decode().strip()
    entries, bad = {}, []
    for name, path in cfg['files'].items():
        blob = git(a.clone, 'show', f'{commit}:{path}')
        dest = cfg['dest'] / name
        if not dest.exists() and a.copy:
            dest.write_bytes(blob)
        local = dest.read_bytes() if dest.exists() else None
        sha = hashlib.sha256(blob).hexdigest()
        ok = local is not None and hashlib.sha256(local).hexdigest() == sha
        if not ok:
            bad.append(name)
        entries[name] = {'path': path, 'git_blob': git(a.clone, 'rev-parse', f'{commit}:{path}').decode().strip(), 'sha256': sha,
                         'bytes': len(blob), 'repo_copy_byte_identical': ok}
    if bad:
        sys.exit(f'repository copy differs from the commit (or is missing): {bad}')
    ypath, ylocal = cfg['yaml']
    yblob = git(a.clone, 'show', f'{commit}:{ypath}')
    if ylocal.read_bytes() != yblob:
        sys.exit(f'the repository yaml {ylocal} is not byte-identical to {ypath} at {commit}')
    yaml_rec = {'path': ypath, 'git_blob': git(a.clone, 'rev-parse', f'{commit}:{ypath}').decode().strip(), 'sha256': hashlib.sha256(yblob).hexdigest(),
                'bytes': len(yblob), 'repo_copy': str(ylocal.relative_to(ROOT)), 'repo_copy_byte_identical': True}
    rec = {'repository': cfg['repository'], 'commit': commit, 'commit_date': date, 'recorded': datetime.date.today().isoformat(),
           'yaml': yaml_rec, 'files': entries, 'note': 'unmodified upstream copies; every sha256 was compared with the bytes at the commit by tools/l3xm_t9_pin.py'}
    (cfg['dest'] / 'source.json').write_text(json.dumps(rec, indent=1) + '\n')
    print(json.dumps({k: v['sha256'][:12] for k, v in entries.items()}, indent=1))


if __name__ == '__main__':
    main()
