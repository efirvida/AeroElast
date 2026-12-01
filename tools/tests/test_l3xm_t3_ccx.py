"""Tests of the CalculiX side of the L3 cross-model harness on another blade (odd/tasks/l3-cross-model-multiblade.md, T8b, S3):
the mesh-identity guard of ``l3xm_t3_ccx`` and the shell-results root of ``l3xm_t3_report``.  Text files and tiny JSON records: no
solver, no mesh, no CalculiX."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_blade as B  # noqa: E402

MESH = "v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=50075 elements=51749 sections=44327 cache=eceb7ebfac77d90c env={'V2_BLADE_CHORD_DIVISIONS': '20'}"


# ------------------------------------------------------------------------------------------------ mesh identity guard
def test_expect_mesh_accepts_the_same_identity(tmp_path):
    import l3xm_t3_ccx as X

    ref = tmp_path / "result.json"
    ref.write_text(json.dumps({"mesh": MESH, "jobid": "1"}))
    assert X.check_expected_mesh(MESH, ref) == MESH


def test_expect_mesh_rejects_a_different_identity(tmp_path):
    import l3xm_t3_ccx as X

    ref = tmp_path / "result.json"
    ref.write_text(json.dumps({"mesh": MESH}))
    other = MESH.replace("nodes=50075", "nodes=50076")
    with pytest.raises(SystemExit, match="mesh identity differs"):
        X.check_expected_mesh(other, ref)


def test_expect_mesh_rejects_a_record_without_mesh(tmp_path):
    import l3xm_t3_ccx as X

    ref = tmp_path / "result.json"
    ref.write_text(json.dumps({"jobid": "1"}))
    with pytest.raises(SystemExit, match="no 'mesh' field"):
        X.check_expected_mesh(MESH, ref)


def test_expect_mesh_option_is_optional():
    import l3xm_t3_ccx as X

    p = X.build_parser()
    assert p.parse_args(["static"]).expect_mesh is None
    assert p.parse_args(["--expect-mesh", "x.json", "modal", "0"]).expect_mesh == "x.json"


# ------------------------------------------------------------------------------------------------ report: shell results in another root
def _fake_results(shell_root: Path, ccx_root: Path, n: int):
    fam = {"1F": 0.5, "1E": 0.7, "2F": 1.5, "2E": 2.1}
    shell_dir = shell_root / "iea22" / f"N{n}"
    ccx_dir = ccx_root / "iea22" / f"N{n}"
    tip = {"ring": [0.0, -2.0, 0.0], "node": [0.0, -2.0, 0.0], "ring_plain": [0.0, -2.0, 0.0]}
    lcs = {lc: {"name": B.S2_CASES[lc]["name"], "comp": B.S2_CASES[lc]["comp"], "test": tip} for lc in B.LCS}
    (shell_dir / "modal_shell").mkdir(parents=True)
    (shell_dir / "s2_shell").mkdir(parents=True)
    (ccx_dir / "modal_ccx_parked").mkdir(parents=True)
    (ccx_dir / "s2_ccx").mkdir(parents=True)
    (shell_dir / "modal_shell" / "result.json").write_text(json.dumps({
        "mesh": MESH, "mass_kg": 100.0, "jobid": "S1",
        "cases": {"parked": {"families": fam, "freqs_hz": [0.5], "labels": ["flap"]}}}))
    (shell_dir / "s2_shell" / "result.json").write_text(json.dumps({
        "mesh": MESH, "jobid": "S2", "s2_factors": dict(B.IEA22.s2_factors), "cases": lcs}))
    ccx_fam = {k: v * 1.01 for k, v in fam.items()}  # shell/CCX = -0.990099 %
    base = {"element": "S8R", "elements": {"quad_S8R": 1, "tri_S6": 0}, "ccx": "ccx_i8", "nodes": 5, "mesh": MESH}
    (ccx_dir / "modal_ccx_parked" / "result.json").write_text(json.dumps({
        **base, "jobid": "C1", "families": ccx_fam, "freqs_hz": [0.505], "labels": ["flap"]}))
    (ccx_dir / "s2_ccx" / "result.json").write_text(json.dumps({
        **base, "jobid": "C2", "tip": {lc: {"ring": [0.0, -2.0 * 1.02, 0.0], "node": [0.0, -2.0, 0.0], "ring_plain": [0.0, -2.0, 0.0]} for lc in B.LCS}}))


def test_report_reads_shell_results_from_another_root(tmp_path, monkeypatch):
    import l3xm_t3_report as R

    monkeypatch.setenv("SCRATCH", str(tmp_path / "scratch"))  # no npz fields: the identity and field-diff blocks are skipped
    shell_root, ccx_root = tmp_path / "shell_root", tmp_path / "ccx_root"
    _fake_results(shell_root, ccx_root, 7)
    R.main(["--blade", "iea22", "--chord-divisions", "7", "--out-root", str(ccx_root), "--shell-root", str(shell_root)])
    rep = json.loads((ccx_root / "iea22" / "N7" / "report_ccx" / "report.json").read_text())
    rows = {r[0]: r for r in rep["parked"]["rows"]}
    assert rows["1F"][5] == pytest.approx((1 / 1.01 - 1) * 100)
    assert rep["s2"]["LC1"]["shell_vs_ccx_pct"] == pytest.approx((1 / 1.02 - 1) * 100)
    table = (ccx_root / "iea22" / "N7" / "report_ccx" / "table.md").read_text()
    assert MESH in table


def test_report_without_shell_root_reads_the_run_root(tmp_path, monkeypatch):
    """PRESERVE: no ``--shell-root`` = the shell results are looked up under ``--out-root`` as before."""
    import l3xm_t3_report as R

    monkeypatch.setenv("SCRATCH", str(tmp_path / "scratch"))
    root = tmp_path / "root"
    _fake_results(root, root, 7)
    R.main(["--blade", "iea22", "--chord-divisions", "7", "--out-root", str(root)])
    rep = json.loads((root / "iea22" / "N7" / "report_ccx" / "report.json").read_text())
    assert rep["parked"]["rows"][0][5] == pytest.approx((1 / 1.01 - 1) * 100)
    assert rep["s2"]["LC4"]["shell_vs_ccx_pct"] == pytest.approx((1 / 1.02 - 1) * 100)


def test_report_missing_shell_results_say_so(tmp_path, monkeypatch):
    import l3xm_t3_report as R

    monkeypatch.setenv("SCRATCH", str(tmp_path / "scratch"))
    shell_root, ccx_root = tmp_path / "shell_root", tmp_path / "ccx_root"
    _fake_results(shell_root, ccx_root, 7)
    R.main(["--blade", "iea22", "--chord-divisions", "7", "--out-root", str(ccx_root), "--shell-root", str(tmp_path / "nowhere")])
    table = (ccx_root / "iea22" / "N7" / "report_ccx" / "table.md").read_text()
    assert "not available (missing result file)" in table
