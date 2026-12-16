"""The job exit status of the L5 T56 / T60 sbatch wrappers follows the Python stage.

SLURM reports COMPLETED 0:0 when the script's last command exits 0.  These wrappers run
`aeroenv.sh python ... | grep -v | grep -v` and end with an `echo`, so a crashed stage left the job
COMPLETED.  The scripts cannot run without SLURM, a snapshot and a case directory, so each test runs the
real text of the script from its `set` line plus the pipeline-to-end tail, with `scripts/aeroenv.sh`
replaced by a stub: a failing stub must give a non-zero exit, a succeeding one exit 0 even when the
filters leave no line (grep returns 1 on "no match"), with the filtered log unchanged.
"""
from __future__ import annotations

import subprocess
import textwrap
from pathlib import Path

import pytest

SLURM = Path(__file__).resolve().parents[2] / "scripts" / "slurm"
SCRIPTS = ["l5_t56_cf", "l5_t56_kg", "l5_t60_ccx", "l5_t60_modes", "l5_t60_plate"]

STUB = textwrap.dedent(
    """\
    #!/bin/bash
    # stand-in for scripts/aeroenv.sh: prints one kept line, one filtered line, one blank line
    echo "kept line from $*" | cut -c1-9
    echo "openib noise"
    echo
    [ "${STUB_MODE:-ok}" = quiet ] && exit 0
    if [ "${STUB_MODE:-ok}" = fail ] && { [ -z "${STUB_FAIL_ARG:-}" ] || [[ " $* " == *" $STUB_FAIL_ARG "* ]]; }; then
      echo "Traceback (most recent call last):"
      exit 1
    fi
    exit 0
    """
)


def _tail(script: str, stub: Path) -> str:
    lines = (SLURM / f"{script}.sbatch").read_text().splitlines()
    set_line = next(l for l in lines if l.startswith("set "))
    filt = next(l for l in lines if l.startswith("FILT="))
    start = next(i for i, l in enumerate(lines) if "aeroenv.sh python" in l)
    tail = "\n".join(lines[start:]).replace("scripts/aeroenv.sh", str(stub))
    pre = "ARGS=(run); SNAP=/x; TAG=t; N=1; BASE=/b; WORK=/w; C=2; CCX=/ccx"
    return f"{set_line}\n{filt}\n{pre}\n{tail}\n"


def _run(script, tmp_path, mode, fail_arg=""):
    stub = tmp_path / "aeroenv_stub.sh"
    stub.write_text(STUB)
    stub.chmod(0o755)
    env = {"PATH": "/usr/bin:/bin", "SCRATCH": str(tmp_path), "STUB_MODE": mode, "STUB_FAIL_ARG": fail_arg}
    return subprocess.run(
        ["bash", "-c", _tail(script, stub)], cwd=tmp_path, env=env, capture_output=True, text=True
    )


@pytest.mark.parametrize("script", SCRIPTS)
def test_failing_python_stage_fails_the_job(script, tmp_path):
    r = _run(script, tmp_path, "fail")
    assert r.returncode != 0, r.stdout
    assert "Traceback" in r.stdout  # the diagnosis still reaches the log
    assert r.stdout.splitlines()[-1].startswith("end ")  # the closing line is kept


@pytest.mark.parametrize("script", SCRIPTS)
def test_successful_stage_exits_zero_with_the_same_filtered_log(script, tmp_path):
    r = _run(script, tmp_path, "ok")
    assert r.returncode == 0, r.stdout + r.stderr
    out = r.stdout.splitlines()
    assert "openib noise" not in r.stdout and "" not in out
    assert out[0].startswith("kept lin")
    assert out[-1].startswith("end ")


@pytest.mark.parametrize("script", SCRIPTS)
def test_empty_filtered_output_is_not_a_failure(script, tmp_path):
    # `quiet` stub: every line is filtered away, so the last grep exits 1 although the stage succeeded
    stub_text = STUB.replace('echo "kept line from $*" | cut -c1-9\n', "")
    stub = tmp_path / "aeroenv_stub.sh"
    stub.write_text(stub_text)
    stub.chmod(0o755)
    env = {"PATH": "/usr/bin:/bin", "SCRATCH": str(tmp_path), "STUB_MODE": "quiet"}
    r = subprocess.run(["bash", "-c", _tail(script, stub)], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert r.stdout.splitlines()[-1].startswith("end ")


def test_plate_second_stage_failure_fails_the_job(tmp_path):
    r = _run("l5_t60_plate", tmp_path, "fail", fail_arg="run")
    assert r.returncode != 0, r.stdout
