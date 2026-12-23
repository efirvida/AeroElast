"""T115 (0): run the pinned tests against each mutant of the read stage / shell driver: apply the mutant to the tool file, run the named tests, ALWAYS restore the file byte for byte (sha256 checked).

    scripts/aeroenv.sh python logs/l5_twoway/t115/mutants.py <name> [<name> ...]
Prints one line per mutant: name, tests selected, pytest exit code (non-zero = the mutant was KILLED), the failing test names, and whether the restored file is identical.
"""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
TOOLS = REPO / "tools"
READ, T112 = TOOLS / "l5tw_t113_read.py", TOOLS / "l5tw_t112.py"
R115, D115 = TOOLS / "l5tw_t115_read.py", TOOLS / "l5tw_t115.py"
T_R115, T_D115 = "tools/tests/test_l5tw_t115_read.py", "tools/tests/test_l5tw_t115.py"
T_PR = "tools/tests/test_l5tw_t115_read_path_rule.py"
T_READ = "tools/tests/test_l5tw_t113_read.py"
T_DRV = "tools/tests/test_l5tw_t113.py"
SEL_READ = "reproduces or k_eff_stored_load"
MUTANTS = {
    "M1_read_axis_end_difference_reversed": (READ, "    return d[1] - d[0], {", "    return d[0] - d[1], {", T_READ, SEL_READ),
    "M2_keff_fed_aero_only_loads": (READ, '        Xb, Fb = _blade(ar["X"], ar["F"])\n        sup = ar["sup"]', '        Xb, Fb = T112._stored_loads_blade(n)\n        sup = ar["sup"]', T_READ, SEL_READ),
    "M3_a_k_on_the_t112_station_list": (READ, 'r = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, prisms_n, axis, etas=ETAS)', 'r = T112.a_k_at_radius(f, js["ref_r"], js["box_strip_deg"], Xb, Fb, prisms_n, axis, etas=T112.ETAS)', T_READ, SEL_READ),
    "M4_g_mesh_pair_uses_n20_run": (READ, 'for v in ("N20_t14", "N30_t14")]', 'for v in ("N20_run", "N30_t14")]', T_READ, SEL_READ),
    "M5_f_cf_dropped_from_the_keff_shell_load": (T112, "f = cx.dof(f64) + f_cf", "f = cx.dof(f64)", T_DRV, "smoke_run"),
    # T115 tools (the tests were written with the code in one pass: the rule of each test is shown by killing a mutant of it)
    "T1_station_terms_without_abs": (R115, "row[key] = abs(a_k(q) - a0)", "row[key] = a_k(q) - a0", T_R115, ""),
    "T2_tolerance_0p013": (R115, "GSC_A_TOL = 0.012 ", "GSC_A_TOL = 0.013 ", T_R115, ""),
    "T3_ring_rule_dropped_in_gsc_a": (R115, " or not B.ring_comparable(int(c[\"rings\"]), int(f[\"rings\"])):", ":", T_R115, ""),
    "T4_gate_strict_at_the_tolerance": (R115, "bool(total <= tol + 1e-12)", "bool(total < tol - 1e-12)", T_R115, ""),
    "T5_store_be_threshold_1e-11": (R115, "STORE_BE = 1.0e-12 ", "STORE_BE = 1.0e-11 ", T_R115, ""),
    "T6_store_be_without_sha_check": (R115, "eta <= STORE_BE and work_rel <= STORE_WORK and sha_ok)", "eta <= STORE_BE and work_rel <= STORE_WORK)", T_R115, ""),
    "T7_conserve_moment_1e-3": (R115, "CONSERVE_FORCE, CONSERVE_MOMENT = 1.0e-9, 1.0e-4", "CONSERVE_FORCE, CONSERVE_MOMENT = 1.0e-9, 1.0e-3", T_R115, ""),
    "T8_fine_pair_for_every_radius": (R115, "if (variant == \"N30_t14\" and frac >= 0.9) else", "if (variant == \"N30_t14\") else", T_R115, ""),
    "T9_n30_finer_level_is_n30w": (R115, 'FINE_FAMILY = {20: "F30w", 30: "F40x"}', 'FINE_FAMILY = {20: "F30w", 30: "F30w"}', T_R115, ""),
    "T10_work_root_not_restored": (D115, "B.check_preset, B.WORK_ROOT = saved", "pass", T_D115, ""),
    "T11_shell_driver_without_t115_preset": (D115, "a.preset_fn = check_preset", "pass", T_D115, ""),
    "T12_backward_error_with_all_dofs_norm": (T112, "kff = sp.csr_matrix(K)[free][:, free]", "kff = sp.csr_matrix(K)", "tools/tests/test_l5tw_t112.py", "backward"),
    "T13_arclength_factor_dropped": (T112, "(corr / n if arclength else corr)", "corr", "tools/tests/test_l5tw_t112.py", "torsion"),
    # follow-up 1 of the independent verification: the path rule (tests/test_l5tw_t115_read_path_rule.py, no untracked field needed, the slow end-to-end test deselected)
    "P1_path_rule_without_g_sc_a_of_both_meshes": (R115, 'mesh_ok and all(A.get(f"{m}_{op}", {}).get(k, {}).get("G-sc-A", {}).get("pass", False) for m in MESH_PAIR) and all(', "mesh_ok and all(", T_PR, "not cmd_read"),
    "P2_path_rule_without_g_store_be_of_both_meshes": (R115, ' and all(be.get(f"{m}_{op}", False) for m in MESH_PAIR))', ")", T_PR, "not cmd_read"),
    "P3_g_mesh_pair_uses_n20_run": (R115, 'MESH_PAIR = ("N20_t14", "N30_t14")', 'MESH_PAIR = ("N20_run", "N30_t14")', T_PR, "not cmd_read"),
    "P4_fine_pair_path_without_g_conserve": (R115, 'mesh_ok and gates["G-conserve"]["pass"] and all(', "mesh_ok and all(", T_PR, "not cmd_read"),
    "P5_gate_on_the_signed_change": (R115, "bool(total <= tol + 1e-12)", "bool(abs(delta) <= tol + 1e-12)", T_PR, "not cmd_read"),
    "P6_fine_pair_path_without_g_store_be_of_the_pair_runs": (R115, ' and all(be.get(f"{p}_{op}", False) for p in PAIR))', ")", T_PR, "not cmd_read"),
}
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()  # noqa: E731
for name in sys.argv[1:]:
    path, old, new, tests, sel = MUTANTS[name]
    orig = path.read_bytes()
    s0 = hashlib.sha256(orig).hexdigest()
    text = orig.decode()
    assert text.count(old) == 1, (name, text.count(old))
    try:
        path.write_text(text.replace(old, new))
        env = {**os.environ, "IEA15_DECK_DIR": str(REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT")}
        r = subprocess.run([sys.executable, "-m", "pytest", tests, "-q", "-p", "no:cacheprovider", *(["-k", sel] if sel else []), "--tb=line"], cwd=REPO, env=env, capture_output=True, text=True)
    finally:
        path.write_bytes(orig)
    failed = [ln.split(" - ")[0] for ln in r.stdout.splitlines() if ln.startswith("FAILED")]
    tail = r.stdout.strip().splitlines()[-1]
    print(f"{name}: tests '{sel}' in {tests}: pytest exit {r.returncode} ({'KILLED' if r.returncode else 'SURVIVED'}); {tail}; failed: {failed}; restored identical: {sha(path) == s0}", flush=True)
