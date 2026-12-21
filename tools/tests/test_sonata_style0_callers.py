"""sonata-style0-adoption T1 (S1): no SONATA caller of the adopted set may build ``Blade(...)`` without ``cutoff_style`` (the silent default 2 of SONATA is what made the old table).
Structural, so a new ``Blade(...)`` call added to one of these tools without the keyword fails here."""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
CALLERS = ("l7n_sonata.py", "l3xm_t9_sonata.py", "l3_w1_sonata_export.py", "l3_w1_sonata_variants.py", "l3_w2_sonata_cap.py")


@pytest.mark.parametrize("name", CALLERS)
def test_every_blade_call_passes_cutoff_style(name):
    tree = ast.parse((TOOLS / name).read_text())
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", getattr(n.func, "attr", "")) == "Blade"]
    assert calls, f"{name}: no Blade(...) call found"
    for c in calls:
        assert "cutoff_style" in {k.arg for k in c.keywords}, f"{name}:{c.lineno} Blade(...) without cutoff_style"


@pytest.mark.parametrize("name", CALLERS)
def test_docstring_documents_the_option(name):
    doc = ast.get_docstring(ast.parse((TOOLS / name).read_text())) or ""
    assert "--cutoff-style" in doc and "cutoff_style" in doc, f"{name}: usage text does not document the option"
