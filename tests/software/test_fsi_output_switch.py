"""``output.write_vtu`` of the BEM-FSI participant (L30: per-window VTU filled the group quota).

The documented switch existed in the case yamls (``tools/l5tw_t5_cases/fluid.yaml.in``) but the participant read only
``output.folder`` and ``output.log_interval``, so every converged window wrote ``<t>/fields.vtu``, ``<t>/bem_sections.vtu``
and a ``results.pvd`` entry (about 21 GB for a 6000-window N20 run).  Contract pinned here:

* default (``write_vtu`` unset or true): the four products of a window are written, exactly as before;
* ``write_vtu`` false: no ``fields.vtu``, no ``bem_sections.vtu``, no ``results.pvd``; ``bem_sectional.csv`` and
  ``bem_report.csv`` are still written (the T5/T5d reports read them) with the same content;
* ``build_from_config`` forwards the boolean and rejects anything that is not one.

The participant is the bare one of ``test_ring_rotation_tilt.py`` (``object.__new__``) with only the attributes the
writers read; no preCICE, no mesh generator.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("meshio")

from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMResult  # noqa: E402

N_STRIPS = 3


def _participant(tmp_path, **kwargs):
    """A participant with exactly the attributes ``_write_timestep_output`` reads (4 coupling nodes, one quad)."""
    nodes = [SimpleNamespace(id=i) for i in range(4)]
    p = object.__new__(fp.BEMFSIParticipant)
    p._output_folder = tmp_path / "out"
    p._viz_mesh = SimpleNamespace(
        coords_array=np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]),
        nodes=nodes,
        elements=[SimpleNamespace(nodes=nodes)],
    )
    p._working_mesh = SimpleNamespace(nodes=nodes)
    p._projector = SimpleNamespace(
        _strips=[SimpleNamespace(centroid=np.array([0.0, 0.0, 10.0 * (k + 1)]), dr=2.0) for k in range(N_STRIPS)]
    )
    p._normal_dir = np.array([0.0, 1.0, 0.0])
    p._tangential_dir = np.array([1.0, 0.0, 0.0])
    p._tip_node_idx = 2
    p._bem_cfg = {}  # the constructor stores the bem block; absent keys = the production defaults
    for key, value in kwargs.items():
        setattr(p, key, value)
    return p


def _result():
    ones = np.ones(N_STRIPS)
    return BEMResult(
        r=np.array([10.0, 20.0, 30.0]),
        Np=100.0 * ones,
        Tp=10.0 * ones,
        alpha=5.0 * ones,
        cl=0.8 * ones,
        cd=0.01 * ones,
        a=0.3 * ones,
        ap=0.01 * ones,
        thrust=3.0e5,
        torque=2.0e6,
        power=1.5e7,
        CP=0.45,
        CT=0.8,
        CQ=0.05,
        Mb=1.0e6,
    )


def _write_window(p, time=0.01, step=1):
    forces = np.full((4, 3), 2.0)
    displacements = np.full((4, 3), 0.5)
    p._write_timestep_output(forces, displacements, _result(), step, time)


def _files(root):
    return sorted(str(f.relative_to(root)) for f in root.rglob("*") if f.is_file())


def test_default_writes_every_product_of_the_window(tmp_path):
    p = _participant(tmp_path)
    _write_window(p)
    assert _files(p._output_folder) == [
        "0.01/bem_sectional.csv",
        "0.01/bem_sections.vtu",
        "0.01/fields.vtu",
        "bem_report.csv",
        "results.pvd",
    ]
    assert 'file="0.01/fields.vtu"' in (p._output_folder / "results.pvd").read_text()


def test_explicit_true_is_the_default(tmp_path):
    a, b = _participant(tmp_path / "a"), _participant(tmp_path / "b", _write_vtu=True)
    _write_window(a)
    _write_window(b)
    assert _files(a._output_folder) == _files(b._output_folder)


def test_switch_off_writes_no_vtu_and_no_pvd_but_both_csv(tmp_path):
    p = _participant(tmp_path, _write_vtu=False)
    _write_window(p, time=0.01, step=1)
    _write_window(p, time=0.02, step=2)
    assert _files(p._output_folder) == [
        "0.01/bem_sectional.csv",
        "0.02/bem_sectional.csv",
        "bem_report.csv",
    ]
    report = (p._output_folder / "bem_report.csv").read_text().splitlines()
    assert len(report) == 3 and report[0].startswith("Time [s],Step,Thrust [N]")
    assert report[1].startswith("0.010000,1,3.000000e+05,2.000000e+06,1.500000e+07")
    assert report[2].startswith("0.020000,2,")


def test_the_csv_content_does_not_depend_on_the_switch(tmp_path):
    on, off = _participant(tmp_path / "on"), _participant(tmp_path / "off", _write_vtu=False)
    _write_window(on)
    _write_window(off)
    for name in ("bem_report.csv", "0.01/bem_sectional.csv"):
        assert (on._output_folder / name).read_text() == (off._output_folder / name).read_text()


def test_class_default_is_write():
    assert fp.BEMFSIParticipant._write_vtu is True


def _recorded_build(monkeypatch, cfg):
    seen = {}
    built = SimpleNamespace(_unread_case_keys={})  # build_from_config merges its own unread keys into it (T139)

    def _factory(**kwargs):
        seen.update(kwargs)
        return built

    monkeypatch.setattr(fp, "load_blade_aero", lambda *a, **k: "blade_aero")
    monkeypatch.setattr(fp, "BEMFSIParticipant", _factory)
    full = {"blade_file": "blade.yaml", "bem": {"wind_speed": 10.0}, **cfg}  # the wind speed is required since 2026-12-28
    assert fp.build_from_config(mesh="mesh", cfg=full) is built
    return seen


@pytest.mark.parametrize(
    ("output", "expected"),
    [({}, True), ({"folder": "x"}, True), ({"write_vtu": False}, False), ({"write_vtu": True}, True)],
    ids=["no_output_block_keys", "folder_only", "false", "true"],
)
def test_build_from_config_forwards_write_vtu(monkeypatch, output, expected):
    seen = _recorded_build(monkeypatch, {"output": output})
    assert seen["write_vtu"] is expected


@pytest.mark.parametrize("bad", ["false", 0, 1, None])
def test_build_from_config_rejects_a_non_boolean_write_vtu(monkeypatch, bad):
    with pytest.raises(ValueError, match="output.write_vtu"):
        _recorded_build(monkeypatch, {"output": {"write_vtu": bad}})


def test_constructor_stores_the_switch(monkeypatch):
    """``write_vtu`` is a constructor argument (default true) that lands on ``_write_vtu``."""
    import inspect

    param = inspect.signature(fp.BEMFSIParticipant.__init__).parameters["write_vtu"]
    assert param.default is True
