"""T130 addendum 1, item 4: the COMMITTED ``cmd_shell`` of ``tools/l5tw_t130_terms.py`` re-run for N30 with every output redirected.

Nothing under ``logs/l5_twoway/t130/n30/`` is written: ``OUT`` -> ``logs/l5_twoway/t130/addendum1/rerun_n30`` (so the products are ``rerun_n30/n30/field.json`` / ``replay.json``),
``RUNDIR`` -> ``$SCRATCH/tmp/l5_t130/addendum1/run``.  Same recipe as the verifier's ``$SCRATCH/tmp/verify_t130/drive_committed.py`` (N20, job 11800880).
Usage (compute node, snapshot on PYTHONPATH): python rerun_n30_shell.py <snapshot src>
"""
import argparse
import hashlib
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t130_terms as T  # noqa: E402

print("tool", T.__file__, "sha256", hashlib.sha256(Path(T.__file__).read_bytes()).hexdigest(), flush=True)
T.OUT = Path(__file__).resolve().parent / "rerun_n30"
T.RUNDIR = Path(os.environ["SCRATCH"]) / "tmp/l5_t130/addendum1/run"
assert "t130/n30" not in str(T._p("n30")["field"]).replace("addendum1/rerun_n30/n30", ""), T._p("n30")
print("products ->", T._p("n30")["field"], T._p("n30")["replay"], flush=True)
raise SystemExit(T.cmd_shell(argparse.Namespace(tag="n30", snap_src=sys.argv[1], no_replay=False, replay_only=False)))
