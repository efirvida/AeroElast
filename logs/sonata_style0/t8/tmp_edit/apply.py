import sys, hashlib
sys.path.insert(0, "logs/sonata_style0/t8/tmp_edit")
import texts as T

def rd(p): return open(p, encoding="utf-8").read()
def wr(p, s): open(p, "w", encoding="utf-8").write(s)

def append_to_line(path, lineno, expect_prefix, suffix):
    L = rd(path).split("\n")
    assert L[lineno - 1].startswith(expect_prefix), (path, lineno, L[lineno - 1][:80])
    L[lineno - 1] += suffix
    wr(path, "\n".join(L))

def replace_once(path, old, new):
    s = rd(path); assert s.count(old) == 1, (path, old[:60], s.count(old)); wr(path, s.replace(old, new))

def append_end(path, text):
    s = rd(path); assert s.endswith("\n"); wr(path, s + text.lstrip("\n") if False else s + text)

# 1. docs/validation_cross_model.md: three line-end pointers + addendum at the end
xm = "docs/validation_cross_model.md"
append_to_line(xm, 262, "No band is widened; a failure is a finding. This subsection is not the cross-blade verdict (T11).", T.PTR_XM)
append_to_line(xm, 812, "failure is a finding. This subsection is not the cross-blade verdict (T11).", T.PTR_XM)
append_to_line(xm, 971, "Criterion as approved in feature document L9 (S7) before any IEA-22 number", T.PTR_XM)
append_end(xm, T.XM_ADDENDUM)

# 2. l3-outboard-section-stiffness.md: pointer on T9 task line (31) + L36
f = "odd/tasks/l3-outboard-section-stiffness.md"
append_to_line(f, 31, "- T9 | S2, D1-D2 | worker W2", " [2026-12-21: the SONATA cap area quoted here is a `cutoff_style` 2 number; style 0 beside it, see L36]")
append_end(f, T.L3_OUTBOARD_L36 + "\n")

# 3. l3-v2-closure.md: R3 / R4 pointers + L135 (entries are separated by a blank line in this file)
f = "odd/tasks/l3-v2-closure.md"
replace_once(f, "shell and three section solvers agree outboard (verdict a) |", "shell and three section solvers agree outboard (verdict a) [the SONATA-2026 numbers behind it are style 2; style 0 beside them: see L135] |")
replace_once(f, "(SONATA layer-end rounding), verdict a;", "(SONATA layer-end rounding [a style-2 parameter; style 0 beside it: see L135]), verdict a;")
append_end(f, "\n" + T.L3V2_L135 + "\n")

# 4. l3-closure.md: pointers on T9 (46) and T6 (47) + L35
f = "odd/tasks/l3-closure.md"
ptr = " [2026-12-21: the SONATA convention / numbers here are `cutoff_style` 2; style 0 beside them, see L35]"
append_to_line(f, 46, "- T9 | S7 S4 |", ptr)
append_to_line(f, 47, "- T6 | S6 S4 |", ptr)
append_end(f, T.L3C_L35 + "\n")

# 5. l5-causal-study.md: pointer + section K
f = "odd/tasks/l5-causal-study.md"
replace_once(f, T.CAUSAL_PTR_OLD, T.CAUSAL_PTR_NEW)
append_end(f, T.CAUSAL_K)

# 6. l5-two-way.md: L207
f = "odd/tasks/l5-two-way.md"
append_end(f, T.L5_L207 + "\n")
print("ok")
