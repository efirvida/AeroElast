"""A test file that loads a tool must not change the blade mesh of the files that run after it."""
import shutil
from pathlib import Path

pytest_plugins = ["pytester"]
CONFTEST = Path(__file__).resolve().parents[1] / "conftest.py"


def test_mesh_variables_do_not_leak_to_the_next_file(pytester, monkeypatch):
    monkeypatch.delenv("V2_BLADE_CHORD_DIVISIONS", raising=False)
    monkeypatch.setenv("V2_BLADE_MESHER", "gmsh")
    shutil.copy(CONFTEST, pytester.path / "conftest.py")
    pytester.makepyfile(
        test_a_sets="""
            import os
            os.environ["W6_FACTORS"] = "set while collecting"
            def test_sets():
                os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
                os.environ["V2_BLADE_MESHER"] = "other"
            def test_same_file_keeps_it():
                assert os.environ["V2_BLADE_CHORD_DIVISIONS"] == "20"
        """,
        test_b_reads="""
            import os
            def test_reads():
                assert "V2_BLADE_CHORD_DIVISIONS" not in os.environ
                assert "W6_FACTORS" not in os.environ
                assert os.environ["V2_BLADE_MESHER"] == "gmsh"
        """,
    )
    pytester.runpytest_inprocess("-p", "no:cacheprovider").assert_outcomes(passed=3)
