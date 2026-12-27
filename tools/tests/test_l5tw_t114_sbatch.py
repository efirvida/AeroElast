"""The job exit status and the guards of ``scripts/slurm/l5_t114_run.sbatch`` (L5 T114 Step A).

SLURM reports COMPLETED 0:0 when the script's last command exits 0, so a failed OpenFAST case must fail the script.  The script cannot run without SLURM and OpenFAST: each test runs its real text
under a temp tree with a stub ``srun`` (runs the task command once per task) and a stub OpenFAST (exit code and log line chosen per case by its directory name).

T140 (2026-12-27): the script accepts a case only when its ``rc.txt`` / ``run.log`` are STRICTLY newer (``-nt``) than the provenance record written at the job start.  Lustre ``$SCRATCH`` stores
mtimes in whole seconds (measured: two files written one after the other carry ``.000000000`` and compare not-newer), so a stub OpenFAST that ends in the same second as the job start was a false
FAILED whenever the pytest basetemp was on scratch (the two reds of L322; 8 passed with the basetemp on xfs ``/tmp``).  A real case runs for minutes, and the strict test errs on the safe side, so
the script is right and is unchanged: the stub ``srun`` now waits past the second boundary before it starts the tasks, as a real job does.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
import textwrap
import time
from pathlib import Path

import pytest

SBATCH = Path(__file__).resolve().parents[2] / "scripts" / "slurm" / "l5_t114_run.sbatch"

SRUN = textwrap.dedent(
    """\
    #!/bin/bash
    # stand-in for srun: parse --ntasks=N, run the command once per task id, return the highest exit code
    n=1; while [[ "$1" == --* ]]; do [[ "$1" == --ntasks=* ]] && n=${1#--ntasks=}; shift; done
    shift  # "bash"
    shift  # "-c"
    cmd="$1"; worst=0
    sleep 1.1  # a real case ends more than one mtime tick (1 s on Lustre) after the job start
    for ((i = 0; i < n; i++)); do SLURM_PROCID=$i bash -c "$cmd"; rc=$?; [ $rc -gt $worst ] && worst=$rc; done
    exit $worst
    """
)
OPENFAST = textwrap.dedent(
    """\
    #!/bin/bash
    if [ "${1:-}" = "-v" ]; then echo "OpenFAST-v5.0.0 (stub)"; exit 0; fi
    case "$(basename "$PWD")" in
      failing) echo "FATAL ERROR"; exit 1;;
      silent) echo "ran, no normal-termination line"; exit 0;;
      *) echo "  OpenFAST terminated normally."; exit 0;;
    esac
    """
)
NOOP_OPENFAST = '#!/bin/bash\n[ "${1:-}" = "-v" ] && echo stub && exit 0\nexit 0\n'  # starts, exits 0, leaves run.log and rc.txt untouched except rc.txt


@pytest.fixture()
def job(tmp_path):
    repo = tmp_path / "repo"
    (repo / "tools").mkdir(parents=True)
    (repo / "scripts/slurm").mkdir(parents=True)
    for f in ("l5tw_t114_trigaux_stepa.py", "l5_twoway_openfast_deck.py", "l5tw_t38_fluid_term.py"):
        (repo / "tools" / f).write_text(f"# stub {f}\n")
    (repo / "scripts/slurm/l5_t114_run.sbatch").write_text(SBATCH.read_text())
    tri = repo / "logs/l5_twoway/trigaux"
    (tri / "step_a").mkdir(parents=True)
    preset = tri / "STEP_A_PRESET.md"
    preset.write_text("frozen\n")
    (tri / "step_a/preset_sha256.txt").write_text(f"{hashlib.sha256(preset.read_bytes()).hexdigest()}  ../STEP_A_PRESET.md\n")
    runs = tmp_path / "runs"
    for c in ("ok1", "ok2", "failing", "silent"):
        (runs / c).mkdir(parents=True)
        (runs / c / "run.fst").write_text("x\n")
    stub = tmp_path / "bin"
    stub.mkdir()
    for name, text in (("srun", SRUN), ("openfast", OPENFAST)):
        (stub / name).write_text(text)
        (stub / name).chmod(0o755)
    return {"repo": repo, "runs": runs, "stub": stub, "tmp": tmp_path, "preset": preset}


def run(job, cases: str, ntasks: int | None = None):
    env = {
        "PATH": f"{job['stub']}:/usr/bin:/bin",
        "SCRATCH": str(job["tmp"]),
        "REPO": str(job["repo"]),
        "RUNS": str(job["runs"]),
        "OPENFAST": str(job["stub"] / "openfast"),
        "CASES": cases,
        "SLURM_JOB_ID": "777",
        "HOME": str(job["tmp"]),
    }
    if ntasks is not None:
        env["SLURM_NTASKS"] = str(ntasks)
    return subprocess.run(["bash", str(job["repo"] / "scripts/slurm/l5_t114_run.sbatch")], cwd=job["tmp"], env=env, capture_output=True, text=True)


def test_all_cases_normal_gives_exit_zero_and_a_provenance_record(job):
    r = run(job, "ok1 ok2", 2)
    assert r.returncode == 0, r.stdout + r.stderr
    prov = job["repo"] / "logs/l5_twoway/trigaux/step_a/provenance_job-777"
    assert (prov / "l5tw_t114_trigaux_stepa.py").read_text() == "# stub l5tw_t114_trigaux_stepa.py\n"  # the exact bytes of the tool the job ran
    assert (prov / "l5_t114_run.sbatch").read_text() == SBATCH.read_text()
    sums = (prov / "sha256.txt").read_text()
    assert hashlib.sha256((prov / "l5tw_t114_trigaux_stepa.py").read_bytes()).hexdigest() in sums and (prov / "git.txt").read_text().startswith("commit ")
    assert "OpenFAST-v5.0.0" in r.stdout and "failed cases: 0" in r.stdout


def test_a_failing_case_fails_the_job_and_the_other_case_still_ran(job):
    r = run(job, "ok1 failing", 2)
    assert r.returncode != 0
    assert "FAILED case failing" in r.stdout and "case ok1 rc 0" in r.stdout and "failed cases: 1" in r.stdout


def test_exit_zero_without_the_normal_termination_line_is_not_a_pass(job):
    r = run(job, "ok1 silent", 2)
    assert r.returncode != 0 and "FAILED case silent" in r.stdout


def test_a_stale_pass_of_an_earlier_run_does_not_count(job):
    assert run(job, "ok1", 1).returncode == 0  # an earlier, good run leaves run.log with the line
    time.sleep(0.05)
    (job["stub"] / "openfast").write_text(NOOP_OPENFAST)  # the next job's OpenFAST exits 0 and writes nothing: run.log is the old one
    r = run(job, "ok1", 1)
    assert r.returncode != 0 and "FAILED case ok1" in r.stdout


def test_a_job_whose_tasks_never_ran_does_not_inherit_an_earlier_pass(job):
    """The only guard of this case is the ``-nt`` comparison: srun returns 0, and rc.txt (0) and run.log (with the line) of the earlier job are untouched."""
    assert run(job, "ok1", 1).returncode == 0
    before = [(job["runs"] / "ok1" / f).read_bytes() for f in ("rc.txt", "run.log")]
    (job["stub"] / "srun").write_text("#!/bin/bash\nexit 0\n")  # the step is accepted and starts no task
    r = run(job, "ok1", 1)
    assert [(job["runs"] / "ok1" / f).read_bytes() for f in ("rc.txt", "run.log")] == before
    assert "srun rc 0" in r.stdout and r.returncode != 0 and "FAILED case ok1 (rc 0)" in r.stdout


def test_a_changed_preset_refuses_to_run_and_no_case_starts(job):
    job["preset"].write_text("edited after the freeze\n")
    r = run(job, "ok1", 1)
    assert r.returncode == 2 and "refusing to run" in r.stdout + r.stderr
    assert not (job["runs"] / "ok1" / "rc.txt").exists()


def test_task_count_must_equal_the_number_of_cases(job):
    r = run(job, "ok1 ok2", 3)
    assert r.returncode == 2 and "ntasks 3 != 2 cases" in r.stdout
    assert not (job["runs"] / "ok1" / "rc.txt").exists()


def test_a_missing_deck_is_refused_before_any_run(job):
    r = run(job, "ok1 nodeck", 2)
    assert r.returncode == 2 and "no deck nodeck" in r.stdout and not (job["runs"] / "ok1" / "rc.txt").exists()


def test_the_script_requests_nothing_but_ntasks_and_never_deletes():
    text = SBATCH.read_text()
    assert "--nodes" not in text and "--mem" not in text and "--cpus-per-task" not in text and "--ntasks-per-node" not in text
    code = [ln for ln in text.splitlines() if not ln.lstrip().startswith("#")]
    assert not any(re.search(r"(^|[;&|(\s])rm\s", ln) for ln in code)
