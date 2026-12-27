"""T34 pytest plugin (loaded with PYTEST_ADDOPTS='-p l5_t34_probe'): records which aeroelast / _aeroelast the pytest process
imports, at session start, to the file named by L5_T34_PROBE_OUT. Reads only; selection and results of the suite are untouched."""
import hashlib
import os
import shutil
import socket
import subprocess


def pytest_sessionstart(session):
    import aeroelast
    import _aeroelast

    so = os.path.join(os.path.dirname(_aeroelast.__file__), "_aeroelast.cpython-312-x86_64-linux-gnu.so")
    md5 = hashlib.md5(open(so, "rb").read()).hexdigest() if os.path.exists(so) else "so-not-found-beside-shim"
    git = shutil.which("git")
    git_ver = "none"
    if git:
        try:
            git_ver = subprocess.run([git, "--version"], capture_output=True, text=True, timeout=20).stdout.strip()
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            git_ver = "failed: %r" % (exc,)
    out = os.environ.get("L5_T34_PROBE_OUT")
    if out:
        with open(out, "a") as f:
            f.write(
                "job=%s host=%s rootdir=%s\naeroelast=%s\n_aeroelast=%s\nso=%s md5=%s\nPYTHONPATH=%s\nPATH=%s\ncommand -v git: %s (%s)\n"
                % (os.environ.get("SLURM_JOB_ID"), socket.gethostname(), session.config.rootpath, aeroelast.__file__,
                   _aeroelast.__file__, so, md5, os.environ.get("PYTHONPATH"), os.environ.get("PATH"), git, git_ver)
            )

    # T34 attempt 4 only (L5_T34_REQUIRE_GIT=1): a run without git cannot end check[full]: OK (9 tests skip on shutil.which("git") is None),
    # so stop at once instead of after five hours. Off by default; never changes selection or results of a run that has git.
    # Only the top-level session decides: nested check.sh / pytest runs of tests/software (some strip git on purpose) inherit "0".
    require = os.environ.get("L5_T34_REQUIRE_GIT") == "1"
    os.environ["L5_T34_REQUIRE_GIT"] = "0"
    if require and not git:
        import pytest

        pytest.exit("l5_t34_probe: no git on PATH of the pytest process (host %s); the run cannot end check[full]: OK" % socket.gethostname(), returncode=3)
