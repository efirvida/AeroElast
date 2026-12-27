"""T140 item 3: ``scripts/slurm/l5_t64_tight.sbatch`` never leaves two ``twist_estimator`` keys in the generated case.

Since T136 the template ``tools/l5tw_t5_cases/fluid.yaml.in`` carries ``twist_estimator: ring``.  ``TWEST=box_skin`` used to INSERT a second
key above it; yaml keeps the last one, so the case said ``box_skin`` and read ``ring``.  The generator is run here with ``DRY=true`` (it
stops before anything is launched) on a stand-in snapshot: an empty ``.so``, a participant file that names the keys, and the templates.
The old text of the generator is its byte-identical sibling ``l5_t24_tight.sbatch`` (T136's edit of it was reverted, L322).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
NEW = REPO / "scripts" / "slurm" / "l5_t64_tight.sbatch"
OLD = REPO / "scripts" / "slurm" / "l5_t24_tight.sbatch"
TEMPLATES = REPO / "tools" / "l5tw_t5_cases"
KEY = re.compile(r"^  twist_estimator:.*\n", re.M)

pytestmark = pytest.mark.skipif(f"cd {REPO} " not in NEW.read_text(), reason="the generator's hard-coded checkout is not this one")


def _snap(tmp_path: Path, pinned: bool) -> Path:
    snap = tmp_path / ("snap_pinned" if pinned else "snap_keyless")
    (snap / "src/_aeroelast").mkdir(parents=True)
    (snap / "src/_aeroelast/stub.so").write_bytes(b"")
    part = snap / "src/aeroelast/solvers/bem/fsi_participant.py"
    part.parent.mkdir(parents=True)
    part.write_text("# twist_estimator deformed_presweep deformed_load_direction\n")
    shutil.copytree(TEMPLATES, snap / "tools/l5tw_t5_cases")
    fluid = snap / "tools/l5tw_t5_cases/fluid.yaml.in"
    text = fluid.read_text()
    assert len(KEY.findall(text)) == 1, "the tracked template is expected to carry the T136 pin"
    if not pinned:
        fluid.write_text(KEY.sub("", text))
    return snap


def _generate(script: Path, snap: Path, tmp_path: Path, tag: str, **knobs):
    env = {"PATH": os.environ["PATH"], "HOME": str(tmp_path), "SCRATCH": str(tmp_path / "scratch"), "SNAP": str(snap), "TAG": tag}
    env.update({"N": "20", "WF": "false", "MAXT": "1", "OUT": "t140", "DRY": "true", "CONVLIM": "1e-6", "PRESWEEP": "true"}, **knobs)
    r = subprocess.run(["bash", str(script)], env=env, capture_output=True, text=True, cwd=tmp_path)
    runs = sorted((tmp_path / "scratch/l5_twoway/t140").glob(f"{tag}-*"))
    assert len(runs) == 1, r.stdout + r.stderr
    return r, runs[0] / "case"


def _same(a: Path, b: Path) -> bool:
    return all((a / f).read_bytes() == (b / f).read_bytes() for f in ("fluid.yaml", "solid.yaml", "precice-config.xml"))


def test_box_skin_on_a_pinned_template_is_the_only_key_and_the_one_yaml_reads(tmp_path):
    r, case = _generate(NEW, _snap(tmp_path, pinned=True), tmp_path, "new_box", TWEST="box_skin")
    assert r.returncode == 0, r.stdout + r.stderr
    text = (case / "fluid.yaml").read_text()
    assert len(KEY.findall(text)) == 1 and yaml.safe_load(text)["bem"]["twist_estimator"] == "box_skin"
    assert "twist estimator of the generated case: box_skin" in r.stdout


def test_the_old_generator_had_the_defect(tmp_path):
    """Documents the defect on the unchanged sibling: two keys, yaml reads ``ring`` while the first line says ``box_skin``."""
    r, case = _generate(OLD, _snap(tmp_path, pinned=True), tmp_path, "old_box", TWEST="box_skin")
    text = (case / "fluid.yaml").read_text()
    assert r.returncode == 0 and len(KEY.findall(text)) == 2 and yaml.safe_load(text)["bem"]["twist_estimator"] == "ring"


@pytest.mark.parametrize("pinned", [True, False])
@pytest.mark.parametrize("twest", ["", "box_skin"])
def test_every_other_case_is_byte_identical_to_the_old_generator(tmp_path, pinned, twest):
    """Key-less (pre-T136) snapshot with or without TWEST, and a pinned snapshot without TWEST: the generated case does not move by a byte."""
    if pinned and twest:
        pytest.skip("the defect itself: covered by the two tests above")
    snap = _snap(tmp_path, pinned)
    new, case_new = _generate(NEW, snap, tmp_path, "new", TWEST=twest)
    old, case_old = _generate(OLD, snap, tmp_path, "old", TWEST=twest)
    assert new.returncode == 0 and old.returncode == 0 and _same(case_new, case_old)
    says = yaml.safe_load((case_new / "fluid.yaml").read_text())["bem"].get("twist_estimator")
    assert says == (twest or ("ring" if pinned else None))
    label = says or "key absent (the default of the code of the snapshot: ring before T127, flat_cut from T127 on)"
    assert f"twist estimator of the generated case: {label}" in new.stdout
