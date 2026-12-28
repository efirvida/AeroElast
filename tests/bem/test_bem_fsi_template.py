"""``aeroelast-bem-fsi --template`` prints a case that parses, holds only keys the code reads, and has omega in rad/s (L5 T139).

Found on 2026-12-27: ``azimuth`` was indented inside a scalar (``ScannerError``) and ``omega: 7.56`` was labelled rad/s,
while 7.56 is the rated speed of the IEA-15 in rpm (0.7917 rad/s).
"""

from __future__ import annotations

import math

import pytest
import yaml

from aeroelast.cli.run_bem_fsi import _TEMPLATE
from aeroelast.solvers.bem.case_keys import unread_case_keys


def test_template_parses_and_every_key_is_read():
    cfg = yaml.safe_load(_TEMPLATE)
    assert cfg["bem"]["azimuth"] == 0.0
    assert unread_case_keys(cfg) == {}


def test_template_omega_is_the_rated_speed_in_rad_per_s():
    omega = yaml.safe_load(_TEMPLATE.replace("    azimuth", "  azimuth"))["bem"]["omega"]["initial"]
    assert omega == pytest.approx(7.56 * 2 * math.pi / 60, abs=1e-4)
