"""Print the result of the T15d K_eff diagnostics: python3 -I summarize.py keff_A.json [keff_B.json ...]  (stdlib only)."""
import json
import sys
from pathlib import Path

import numpy as np  # noqa: E402 (numpy only, no repo import)

DT, BETA, GAMMA = 0.01, 0.25, 0.5  # the production window (dt 1e-2 s, Newmark average acceleration)


def newmark_growth(lam: float, c: float, h: float = DT) -> float:
    """Growth rate [1/s] of the SDOF m=1, c, k=lam under Newmark(beta, gamma) with step h: ln(spectral radius of the one-step map)/h."""
    # unknown a1: a1 = -(c v1 + k u1), u1 = u + h v + h^2 ((.5-b) a + b a1), v1 = v + h ((1-g) a + g a1)
    den = 1.0 + c * h * GAMMA + lam * h * h * BETA
    rows = []
    for u, v, a in np.eye(3):
        rhs = -(c * (v + h * (1 - GAMMA) * a) + lam * (u + h * v + h * h * (0.5 - BETA) * a))
        a1 = rhs / den
        rows.append([u + h * v + h * h * ((0.5 - BETA) * a + BETA * a1), v + h * ((1 - GAMMA) * a + GAMMA * a1), a1])
    rho = max(abs(np.linalg.eigvals(np.array(rows).T)))
    return float(np.log(rho) / h)


for p in map(Path, sys.argv[1:]):
    d = json.loads(p.read_text())
    print(f"== {p.name}: {d['describe']}")
    print(f"   nodes {d['nodes']} elements {d['elements']} free DOFs {d['n_free_dofs']}  surfaces {d['mesh_facts']['surfaces']}")
    print(f"   inertia M {d['inertia_M']}  inertia A {d['inertia_A']}  shifted {{ {', '.join(f'{k}: {v['negative']}' for k, v in d['inertia_shifted'].items())} }}")
    print(f"   eta_k {d['eta_k']:.4e} eta_m {d['eta_m']:.4e}; lambda (omega^2) found: {[round(v, 4) for v in d['eigs']['lambda_omega2'][:14]]}")
    for m in d["modes"]:
        if m["omega2"] >= 0:
            continue
        print(f"   NEG mode {m['index']}: omega2 {m['omega2']:.6g}  growth sqrt(-w2) {m['growth_rate_undamped_per_s']:.4g} /s (e-fold {m['efold_s_undamped']:.4g} s)  rayleigh-damped growth {m['growth_rate_rayleigh_per_s']:.4g} /s")
        c_st = d["eta_k"] * m["rayleigh"]["K"]  # stiffness-proportional damping of the mode (the mass-proportional part is eta_m, negligible for these modes)
        print(f"      Newmark(dt {DT}) discrete growth with c = eta_k*K/M + eta_m = {c_st + d['eta_m']:.4g}: {newmark_growth(m['omega2'], c_st + d['eta_m']):.4g} /s;  undamped: {newmark_growth(m['omega2'], 0.0):.4g} /s")
        print(f"      per-unit-mass: K {m['rayleigh']['K']:.4g}  K_G {m['rayleigh']['K_G']:.4g}  K_SP {m['rayleigh']['K_SP']:.4g}")
        print(f"      support 90%: {m['n_support_nodes_90pct']} nodes, z {m['z_support_min_max'][0]:.3f}..{m['z_support_min_max'][1]:.3f}; share by class {({k: round(v, 3) for k, v in m['weight_share_by_node_class'].items()})}; counts {m['support_node_class_counts']}")
        print(f"      web end {m['weight_share_on_web_free_end_nodes']:.3f} web last row {m['weight_share_on_web_last_row_nodes']:.3f} cap ring {m['weight_share_on_cap_ring_nodes']:.3f}; DOF share {m['dof_family_share']}; probe {m['probe_node']}")
        for t in m["top_nodes"][:4]:
            els = "; ".join(f"e{e['id']} {e['surface']} {e['n_nodes']}n h={e['thickness_mm']:.3f}mm A={e['area_m2']:.3e} asp={e['aspect_edge']:.2f}" for e in t["elements"])
            print(f"        node {t['node']} share {t['weight_share']:.3f} z {t['z_blade']:.4f} {t['class']} te {t['te_distance']:.3f} amp {t['dof_amp_rel']} :: {els}")
    mc = d["M_checks"]
    print("   M checks:", {k: v for k, v in mc.items() if k != "all_nodes"})
