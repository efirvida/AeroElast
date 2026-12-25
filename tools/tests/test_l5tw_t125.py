"""T125 pure functions: which mesher a process runs, the pre-fix overlay, the ring packing."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t125 as T


def test_state_is_decided_by_the_mesher_bytes_only():
    assert T.mesher_state(T.SHA["new"]) == "new" and T.mesher_state(T.SHA["prefix"]) == "prefix"
    with pytest.raises(SystemExit):
        T.mesher_state("0" * 64)


def test_pack_round_trip_keeps_empty_lists():
    lists = [np.array([3, 1, 2]), np.zeros(0, np.intp), np.array([7])]
    d = T.pack("box", lists)
    back = np.split(d["box_nodes"], np.cumsum(d["box_len"])[:-1])
    assert [b.tolist() for b in back] == [[3, 1, 2], [], [7]]


def test_overlay_has_its_own_mesher_and_links_the_rest(tmp_path):
    repo = tmp_path / "repo"
    for f, txt in {"src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py": "new", "src/aeroelast/a.py": "a", "src/_aeroelast/__init__.py": "x", "tests/__init__.py": "", "tests/support/v2_blade.py": "v", "tests/IEA/data.yaml": "d",
                   "tools/t.py": "t", "tools/sub/x.txt": "x", "logs/l.txt": "l", ".git/HEAD": "h"}.items():
        (repo / f).parent.mkdir(parents=True, exist_ok=True)
        (repo / f).write_text(txt)
    old = tmp_path / "old.py"
    old.write_text("old")
    dst = tmp_path / "ov"
    T.make_overlay(repo, dst, old)
    m = "src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py"
    assert (dst / m).read_text() == "old" and (repo / m).read_text() == "new"
    for own in ("src/aeroelast/a.py", "tests/support/v2_blade.py", "tools/t.py"):  # code that finds the repository from its own path must find the overlay
        assert (dst / own).resolve() == dst.resolve() / own
    assert (dst / "tests/IEA/data.yaml").read_text() == "d" and (dst / "tests/IEA").is_symlink() and (dst / "logs").is_symlink() and (dst / "tools/sub").is_symlink()
    assert not (dst / "src/_aeroelast").exists() and not (dst / ".git").exists()  # the extension comes from the installed package
