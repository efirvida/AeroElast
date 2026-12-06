"""L5 two-way T12 (S8.1): tables of the tip-cap comparison from ``t12_<rev>_N8_tipcap{0,1}.json`` and the L15/L16 references of ``logs/l5_twoway/t9``.

    scripts/aeroenv.sh python tools/l5tw_t12_report.py [--dir logs/l5_twoway/t12] [--t9 logs/l5_twoway/t9] [--out logs/l5_twoway/t12/tables.md]

Columns: ``L15/16`` = the T9 numbers on our src (c2359195), ``False`` / ``True`` = the --rev snapshot, tip_cap off / on, ``T/F - 1`` = relative change of the cap.
Pure builders take the loaded JSON dicts (tested in ``tools/tests/test_l5tw_t12_report.py``); missing keys print ``-``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t12_core as C  # noqa: E402

HEAD = ["quantity", "L15/16 (our src)", "snapshot False", "snapshot True", "True/False - 1"]


def dig(d, *path, default=None):
    for k in path:
        if isinstance(d, dict) and k in d:
            d = d[k]
        elif isinstance(d, list) and isinstance(k, int) and -len(d) <= k < len(d):
            d = d[k]
        else:
            return default
    return d


def fmt(x, nd: int = 5) -> str:
    if x is None:
        return "-"
    if isinstance(x, float):
        return "nan" if x != x else f"{x:.{nd}g}"
    return str(x)


def row(name, ref, f, t, nd: int = 5, change: bool = True):
    ch = C.rel_change(t, f) if change and isinstance(f, (int, float)) and isinstance(t, (int, float)) else float("nan")
    return [name, fmt(ref, nd), fmt(f, nd), fmt(t, nd), "-" if ch != ch else f"{100 * ch:+.3f} %"]


def linear_rows(f0, f1, ref_items, ref_shape):
    """Linear field per unit load (parked, channel a)."""
    rk = dig(ref_items, "item1", "response_K")
    r = [row("tip flap [m]", dig(rk, "tip_flap_y_m"), dig(f0, "lin", "summ", "tip_flap_y_m"), dig(f1, "lin", "summ", "tip_flap_y_m")),
         row("tip edge [m]", dig(rk, "tip_edge_x_m"), dig(f0, "lin", "summ", "tip_edge_x_m"), dig(f1, "lin", "summ", "tip_edge_x_m"))]
    for q in ("0.6", "0.8", "0.95"):
        r.append(row(f"twist r/R {q} [deg]", dig(rk, "twist_deg", q), dig(f0, "lin", "summ", "twist_deg", q), dig(f1, "lin", "summ", "twist_deg", q), nd=6))
    lp = dig(ref_shape, "fields", "lin_per_unit")
    r += [row("W = 1/2 f.u [J]", dig(ref_items, "item1", "W_half_fu_J", "K"), dig(f0, "lin", "W_half_fu_J"), dig(f1, "lin", "W_half_fu_J"), nd=8),
          row("theta_max [rad]", dig(lp, "max_rot_rad"), dig(f0, "lin", "rotation", "max_rot"), dig(f1, "lin", "rotation", "max_rot")),
          row("z at theta_max [m]", dig(lp, "max_rot_node_xyz", 2), dig(f0, "lin", "rotation", "z_at_max"), dig(f1, "lin", "rotation", "z_at_max"), nd=5, change=False),
          row("core (>= 0.5 max) nodes", dig(lp, "core", "n_nodes"), dig(f0, "lin", "rotation", "core_n"), dig(f1, "lin", "rotation", "core_n"), change=False),
          row("core z min [m]", dig(lp, "core", "z_min"), dig(f0, "lin", "rotation", "core_z_min"), dig(f1, "lin", "rotation", "core_z_min"), change=False),
          row("core z max [m]", dig(lp, "core", "z_max"), dig(f0, "lin", "rotation", "core_z_max"), dig(f1, "lin", "rotation", "core_z_max"), change=False),
          row("core bending share of theta^2", dig(lp, "core_bending_share_of_theta2"), dig(f0, "lin", "analysis", "core_bending_share_of_theta2"),
              dig(f1, "lin", "analysis", "core_bending_share_of_theta2"))]
    return r


def eig_rows(f0, f1, ref_eig, label: str):
    """Generalised K phi = w2 M phi eigenvalues of K_T at ``label`` (``lam0`` / ``lam0.04875`` ...); modes 1-8."""
    out = []
    for i in range(8):
        out.append(row(f"w2 mode {i + 1} ({label})", dig(ref_eig, "eig", label, "generalized_w2", "eigenvalues", i),
                       dig(f0, "eig", label, "generalized_w2", "eigenvalues", i), dig(f1, "eig", label, "generalized_w2", "eigenvalues", i)))
    out.append(row(f"smallest scaled eig ({label})", dig(ref_eig, "eig", label, "scaled", "eigenvalues", 0), dig(f0, "eig", label, "scaled", "eigenvalues", 0),
                   dig(f1, "eig", label, "scaled", "eigenvalues", 0), nd=4))
    return out


def mode_support_rows(f0, f1, label: str):
    """Support (90 % of phi^2) z range of modes 5-8 of K phi = w2 M phi."""
    out = []
    for i in range(4):
        def cell(f):
            m = dig(f, "eig", label, "modes_5_8", "G_phi", i)
            return "-" if m is None else f"z {m['z_min']:.1f}-{m['z_max']:.1f}, {m['n_support_nodes']} nodes, bend {m['bending_share']:.2f}"

        out.append([f"mode {5 + i} support ({label})", "-", cell(f0), cell(f1), "-"])
    return out


def barrier_of(f) -> dict:
    """Barrier bracket recomputed from the logged attempts (genuine Newton failures only)."""
    att = dig(f, "march", "attempts")
    return C.barrier_summary(att) if att else {}


def march_rows(f0, f1, ref_item4):
    b0, b1 = barrier_of(f0), barrier_of(f1)
    ra = dig(ref_item4, "item4", "attempts", default=[])
    rb = C.barrier_summary([{"lam": a["lam"], "converged": a["converged"]} for a in ra if a["tag"] == "small_step"] + [{"lam": 0.04, "converged": True}]) if ra else {}
    r = [row("last converged lambda", rb.get("last_converged"), b0.get("last_converged"), b1.get("last_converged"), nd=6),
         row("first failed lambda above", rb.get("first_failed_above"), b0.get("first_failed_above"), b1.get("first_failed_above"), nd=6, change=False),
         row("attempts / failed", f"{rb.get('n_attempts', '-')} / {rb.get('n_failed', '-')}",
             f"{b0.get('n_attempts')} / {b0.get('n_failed')}", f"{b1.get('n_attempts')} / {b1.get('n_failed')}", change=False),
         row("all fine targets reached (to 0.1)", "-", dig(f0, "march", "reached_all_targets"), dig(f1, "march", "reached_all_targets"), change=False)]
    for lam in ("0.04875",):
        for key, nm, nd in (("max_rot_rad", "max |theta| [rad]", 5), ):
            r.append(row(f"{nm} at lambda {lam}", None, dig(f0, "march", "analysis", f"lam{lam}", key), dig(f1, "march", "analysis", f"lam{lam}", key), nd=nd))
        r.append(row(f"core |theta_NL|/(lam |theta_lin|) at {lam}", None, dig(f0, "march", "analysis", f"lam{lam}", "nl_over_lin_rotation", "core_median"),
                     dig(f1, "march", "analysis", f"lam{lam}", "nl_over_lin_rotation", "core_median"), nd=4))
    return r


def build(f0, f1, ref_items, ref_shape, ref_eig, ref_item4) -> str:
    parts = ["## Linear field per unit load (parked, channel a, L15/16 load mapped by coordinates)", C.md_table(HEAD, linear_rows(f0, f1, ref_items, ref_shape)),
             "## K_T(0) eigenpairs", C.md_table(HEAD, eig_rows(f0, f1, ref_eig, "lam0") + mode_support_rows(f0, f1, "lam0")),
             "## K_T at lambda 0.04875 (the L16 state)", C.md_table(HEAD, eig_rows(f0, f1, ref_eig, "lam0.04875") + mode_support_rows(f0, f1, "lam0.04875")),
             "## TL march (T9 sub-steps, T8 criteria)", C.md_table(HEAD, march_rows(f0, f1, ref_item4))]
    return "\n\n".join(parts) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=Path("logs/l5_twoway/t12"))
    ap.add_argument("--t9", type=Path, default=Path("logs/l5_twoway/t9"))
    ap.add_argument("--rev", default="95e9904b", help="snapshot commit of the t12_<rev>_N8_tipcap{0,1}.json files")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    load = lambda p: json.loads(p.read_text()) if p.exists() else {}  # noqa: E731
    txt = build(load(a.dir / f"t12_{a.rev}_N8_tipcap0.json"), load(a.dir / f"t12_{a.rev}_N8_tipcap1.json"), load(a.t9 / "t9_N8_items12.json"), load(a.t9 / "t9_N8_eig_shape.json"),
                load(a.t9 / "t9_N8_eig.json"), load(a.t9 / "t9_N8_item4.json"))
    (a.out or a.dir / f"tables_{a.rev}.md").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
