"""L5 two-way T115: the drivers of ``tools/l5tw_t115.py`` (pre-set ``logs/l5_twoway/t115/README.md``): the pre-set check, the scratch root and the pre-set check handed to T113's prism driver, the T112 shell driver under
T115's pre-set with the provenance appended, the command line."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t113 as B  # noqa: E402
import l5tw_t115 as D  # noqa: E402


def test_check_preset_refuses_a_missing_or_altered_readme_or_addendum(tmp_path, monkeypatch):
    monkeypatch.setattr(D, "T115", tmp_path)
    with pytest.raises(SystemExit) as e:
        D.check_preset()
    assert e.value.code == 3
    (tmp_path / "README.md").write_text("pre-set")
    (tmp_path / "preset_sha256.txt").write_text(hashlib.sha256(b"pre-set").hexdigest() + "  README.md\n")
    assert D.check_preset() == hashlib.sha256(b"pre-set").hexdigest()
    (tmp_path / "README_addendum1.md").write_text("a")  # an addendum without its hash file
    with pytest.raises(SystemExit):
        D.check_preset()
    (tmp_path / "addendum1_sha256.txt").write_text(hashlib.sha256(b"a").hexdigest() + "\n")
    assert D.check_preset() == hashlib.sha256(b"pre-set").hexdigest()
    (tmp_path / "README.md").write_text("pre-set, edited")
    with pytest.raises(SystemExit):
        D.check_preset()


def test_the_prism_driver_runs_t113s_under_t115s_preset_and_scratch_root_and_restores_them(monkeypatch):
    seen = {}

    def stub(a):
        seen["check"], seen["root"], seen["a"] = B.check_preset, B.WORK_ROOT, a
        return 0

    saved = (B.check_preset, B.WORK_ROOT)
    monkeypatch.setattr(B, "cmd_prism_one", stub)
    a = SimpleNamespace(family="F40x", eta=0.4)
    assert D.cmd_prism_one(a) == 0
    assert seen["check"] is D.check_preset and seen["root"] == "l5_twoway/t115" and seen["a"] is a
    assert (B.check_preset, B.WORK_ROOT) == saved and B.WORK_ROOT == "l5_twoway/t113"


def test_the_prism_driver_restores_t113s_settings_when_the_driver_raises(monkeypatch):
    def boom(a):
        raise RuntimeError("x")

    monkeypatch.setattr(B, "cmd_prism_one", boom)
    saved = (B.check_preset, B.WORK_ROOT)
    with pytest.raises(RuntimeError):
        D.cmd_prism_one(SimpleNamespace())
    assert (B.check_preset, B.WORK_ROOT) == saved


def test_the_shell_driver_hands_t112_the_t115_preset_check_and_appends_the_provenance(tmp_path, monkeypatch):
    import l5tw_t112 as T112

    out = tmp_path / "s.json"
    seen = {}

    def stub(a):
        seen["preset_fn"], seen["means"] = a.preset_fn, a.means
        a.out.write_text(json.dumps({"config": {"n": a.n}}) + "\n")
        return 0

    monkeypatch.setattr(T112, "cmd_shell", stub)
    a = SimpleNamespace(n=40, op="K", kind="t14", means=Path("/x/proxy_n40s.npz"), out=out, fields=tmp_path / "f.npz", smoke=False)
    assert D.cmd_shell(a) == 0
    doc = json.loads(out.read_text())
    assert seen["preset_fn"] is D.check_preset and seen["means"] == Path("/x/proxy_n40s.npz")
    assert doc["t115"]["T115_tool_sha256"] == hashlib.sha256(Path(D.__file__).read_bytes()).hexdigest() and "files" in doc["t115"]["provenance"]


def test_the_command_line_takes_n40_and_a_named_load_field_and_rejects_other_meshes(monkeypatch):
    got = {}
    monkeypatch.setattr(D, "cmd_shell", lambda a: got.update(vars(a)) or 0)
    assert D.main(["shell", "--n", "40", "--op", "Keff", "--kind", "t14", "--means", "/x/p.npz", "--out", "/o.json", "--fields", "/f.npz"]) == 0
    assert got["n"] == 40 and got["means"] == Path("/x/p.npz") and got["smoke"] is False
    with pytest.raises(SystemExit):
        D.main(["shell", "--n", "50", "--op", "K", "--kind", "t14", "--out", "/o.json", "--fields", "/f.npz"])
    got.clear()
    monkeypatch.setattr(D, "cmd_prism_one", lambda a: got.update(vars(a)) or 0)
    assert D.main(["prism-one", "--family", "F40x", "--eta", "0.38", "--out", "/p.json"]) == 0 and got["family"] == "F40x" and got["floor"] == "auto"
