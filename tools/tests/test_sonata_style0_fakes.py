"""Stand-ins for the SONATA call boundary of the cutoff_style callers (sonata-style0-adoption T1).

SONATA is not installed in the test environment.  ``blade_class(log)`` is a ``Blade`` whose constructor appends its keyword arguments to ``log``;
``beam_struct_eval`` writes the one station file the real one writes.  The tools under test are given these through their ``load_*`` hook, so a test
asserts what reaches SONATA (the ``cutoff_style`` keyword) and what the tool leaves on disk (metadata, refusals), never SONATA's numbers."""

from __future__ import annotations

from pathlib import Path

import numpy as np


class Node:
    def __init__(self, x=0.0, y=0.0):
        self.x, self.y = x, y

        class _P:
            def X(self_):  # noqa: N805
                return x

            def Y(self_):  # noqa: N805
                return y

        self.Pnt2d = _P()


class Cell:
    def __init__(self, mat, area=1.0):
        self.MatID, self.area, self.theta_1, self.theta_3 = mat, area, [0.0], None
        self.nodes = [Node(0.0, 0.0), Node(1.0, 0.0), Node(1.0, 1.0)]


class Material:
    def __init__(self, name):
        self.name = name


class Layer:
    """A SONATA ``Layer``: ``cutoff_style`` is the EFFECTIVE style (``layer.py``: a missing or non-int value becomes 2)."""

    def __init__(self, effective):
        self.ID, self.S1, self.S2, self.thickness, self.MatID, self.name, self.cutoff_style = 1001, 0.1, 0.2, 0.01, 1, "test", effective


class Segment:
    def __init__(self, effective):
        self.LayerLst = [Layer(effective), Layer(effective)]


class Section:
    """A SONATA ``CBM``: ``cutoff_style`` is the RAW value it was given (``classCBM.py``), ``SegmentLst[*].LayerLst[*].cutoff_style`` the effective one."""

    def __init__(self, raw=None, effective=2, present=True):
        self.mesh = [Cell(1, 1.0), Cell(2, 0.5), Cell(3, 0.25)]
        self.SegmentLst = [Segment(effective)]
        if present:
            self.cutoff_style = raw


class BeamProps:
    TS = np.eye(6)


def blade_class(log, fail_at=(), mode="honor"):
    """A ``Blade`` stand-in; ``fail_at`` = stations whose ``blade_gen_section`` raises (SONATA's own station failures).

    ``mode`` = how it treats the ``cutoff_style`` keyword: ``honor`` (SONATA 2026: the section keeps the raw value, the layers the effective one, non-int -> 2), ``force2`` (stores
    style 2 whatever it is given), ``ignore`` (an older ``Blade`` that never heard of the keyword: the section has no ``cutoff_style`` at all, the layers are style 2)."""

    class Blade:
        def __init__(self, *args, **kwargs):
            assert not args, "the tools pass keywords only"
            log.append(kwargs)
            self.kwargs = kwargs
            self.materials = {1: Material("CarbonUD"), 2: Material("adhesive"), 3: Material("medium_density_foam")}
            self.beam_properties = {(0, 1): BeamProps()}

        def blade_gen_section(self, **kw):
            if self.kwargs["stations"][0] in fail_at:
                raise RuntimeError("Geom2d trimming")
            self.gen_section_kwargs = kw
            raw = self.kwargs.get("cutoff_style")
            eff = raw if isinstance(raw, int) and not isinstance(raw, bool) else 2
            if mode == "force2":
                sec = Section(raw=2, effective=2)
            elif mode == "ignore":
                sec = Section(effective=2, present=False)
            else:
                sec = Section(raw=raw, effective=eff)
            self.sections = [(self.kwargs["stations"][0], sec)]

        def blade_run_anbax(self):
            return None

    return Blade


def beam_struct_eval(name, flags, loads, etas, job, out_dir, name2, mu):
    """Writes the station file the real ``beam_struct_eval`` writes."""
    Path(out_dir, f"{name}_BeamDyn_Blade.dat").write_text(f"station {etas[0]}\n")


def test_fakes_record_the_constructor_keywords():
    log = []
    blade_class(log)(name="n", stations=[0.5], cutoff_style=0)
    assert log == [{"name": "n", "stations": [0.5], "cutoff_style": 0}]
