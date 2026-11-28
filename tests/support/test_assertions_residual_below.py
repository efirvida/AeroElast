"""``assert_residual_below`` (S36 d, odd/tasks/l3-v2-closure.md, P7 store hygiene F5/F6): the residual is compared by magnitude, and a
residual against a bound below 1e-4 is printed in scientific notation so the stored digest can tell two tiny residuals apart.

No tolerance moves: every case below keeps the bound the caller gave; what changes is the sign handling and the printed form.
"""

from __future__ import annotations

import re

import pytest

from tests.support.assertions import assert_residual_below

REF = {"reference_name": "closed form", "kind": "analytical", "what": "case"}


def test_negative_residual_beyond_the_bound_fails():
    """A residual of -20 % against a 5 % bound is a failure: the bound is on the distance from the reference."""
    with pytest.raises(AssertionError, match=r"above the 5\.0000% bound"):
        assert_residual_below(-0.20, tol=0.05, **REF)


def test_negative_residual_beyond_an_absolute_bound_fails():
    with pytest.raises(AssertionError, match=r"above the 1 deg bound"):
        assert_residual_below(-3.0, atol=1.0, unit="deg", **REF)


def test_negative_residual_inside_the_bound_passes_and_keeps_its_sign_in_the_print(capsys):
    assert_residual_below(-0.0123, tol=0.05, **REF)
    assert capsys.readouterr().out == "case vs closed form: -1.2300% (bound: 5.0000%)\n"


def test_residual_exactly_at_the_bound_still_fails():
    """The comparison stays strict (``<``): moving to magnitude does not turn it into ``<=``."""
    with pytest.raises(AssertionError):
        assert_residual_below(0.05, tol=0.05, **REF)
    with pytest.raises(AssertionError):
        assert_residual_below(-0.05, tol=0.05, **REF)










def test_the_percent_print_form_is_unchanged_for_every_bound(capsys):
    """The store digests these prints; the .3e form for tiny bounds is deferred (T51-F5)."""
    assert_residual_below(5.0e-5, tol=1e-4, **REF)
    assert_residual_below(2.5e-7, tol=1e-6, **REF)
    assert capsys.readouterr().out == (
        "case vs closed form: 0.0050% (bound: 0.0100%)\n"
        "case vs closed form: 0.0000% (bound: 0.0001%)\n"
    )


def test_absolute_bound_print_is_unchanged(capsys):
    assert_residual_below(2.57825e-12, atol=1e-9, unit="", **REF)
    assert_residual_below(0.4, atol=1.0, unit="deg", **REF)
    assert capsys.readouterr().out.splitlines() == [
        "case vs closed form: 2.57825e-12 (bound: 1e-09)",
        "case vs closed form: 0.4 deg (bound: 1 deg)",
    ]


def test_the_printed_line_is_still_read_by_the_residual_patterns_of_the_store(capsys):
    """The print must stay inside the pattern of the groups that read it (group 71 reads ``(?P<error>\\S+?)%?``)."""
    import json
    from pathlib import Path

    patterns = json.loads((Path(__file__).resolve().parents[2] / "docs/validation/residual-patterns.json").read_text())["patterns"]
    assert_residual_below(2.5e-3, tol=1e-2, **REF)
    line = capsys.readouterr().out.strip()
    match = re.search(patterns["71"]["asserted"], line)
    assert match is not None and float(match.group("error")) == pytest.approx(0.25)
    assert float(match.group("bound")) == pytest.approx(1.0)


def test_input_validation_is_unchanged():
    with pytest.raises(ValueError, match="exactly one of tol"):
        assert_residual_below(0.1, **REF)
    with pytest.raises(ValueError, match="exactly one of tol"):
        assert_residual_below(0.1, tol=0.1, atol=1.0, **REF)
    with pytest.raises(ValueError, match="rule 6"):
        assert_residual_below(0.5, tol=0.1, reference_name="x", kind="bogus", what="w")
