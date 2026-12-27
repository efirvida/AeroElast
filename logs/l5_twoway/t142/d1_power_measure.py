"""T142 item 2 (measurement only; `tools/l5tw_t65_nodal.py` is NOT changed): D1 nodal with the flexible power formed as omega x torque, and where the csv power differs.

    scripts/aeroenv.sh python logs/l5_twoway/t142/d1_power_measure.py > logs/l5_twoway/t142/d1_power_measure.txt   (writes d1_power_measure.json beside it)

Inputs: the stored nodal products `logs/l5_twoway/t128/cut_n{20,30}/nodal/table.json` (values, references) and, for the cause, the run's own
`results/rotor_performance.csv` (read only).  The windows and the delta are the tool's functions (`l5tw_t5_core.rev_mask`, `l5tw_t63_rigid.delta_pp`, `verdict_row`)."""

import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t63_rigid as R63  # noqa: E402

T_REV, BLADES, T_END = 60.0 / 7.56, 3, 60.0
out = {}
for case in ("cut_n20", "cut_n30"):
    tab = json.loads((REPO / f"logs/l5_twoway/t128/{case}/nodal/table.json").read_text())
    fx, rg, ref = tab["values"]["flex"]["nodal"], tab["values"]["rigid"]["nodal"], tab["references"]
    omega_rigid = rg["power"] / rg["torque"]
    d1_csv, d2 = R63.delta_pp(fx["power"], rg["power"]), R63.delta_pp(fx["torque"], rg["torque"])
    d1_wq = R63.delta_pp(omega_rigid * fx["torque"], rg["power"])
    rows = {k: R63.verdict_row(v, ref["D1"]["stored"], ref["D1"]["q0"], ref["D1"]["loose"]) for k, v in (("csv", d1_csv), ("omega_x_torque", d1_wq))}
    o = {
        "stored": {"D1": tab["rows"]["nodal"]["D1"]["ours"], "D2": tab["rows"]["nodal"]["D2"]["ours"]},
        "omega_rigid_twin_rad_s": omega_rigid,
        "D1_csv_power_pp": d1_csv,
        "D2_pp": d2,
        "D1_omega_x_torque_pp": d1_wq,
        "D1_minus_D2_now_pp": d1_csv - d2,
        "D1_minus_D2_proposed_pp": d1_wq - d2,
        "move_of_D1_pp": d1_wq - d1_csv,
        "flex_power_csv_over_omega_x_torque_minus_1": fx["power"] / (omega_rigid * fx["torque"]) - 1.0,
        "D1_row_now": rows["csv"],
        "D1_row_proposed": rows["omega_x_torque"],
        "strings_that_change": sorted(k for k in rows["csv"] if isinstance(rows["csv"][k], str) and rows["csv"][k] != rows["omega_x_torque"][k]),
    }
    # ---- the cause, on the run's csv
    run = Path(tab["run"])
    with open(run / "results/rotor_performance.csv") as f:
        r = list(csv.DictReader(f))
    col = lambda k: np.array([float(x[k]) for x in r])  # noqa: E731
    t, q, p1, p3, om = col("Time [s]"), col("Aero Torque [Nm]"), col("Aero Power Single Blade [W]"), col("Aero Power Rotor Equivalent [W]"), col("Omega [rad/s]")
    m = C5.rev_mask(t, T_END, T_REV)
    lag = T_REV / BLADES
    # the solver's column: P(t) + P(t - T/3) + P(t - 2T/3), linear interpolation of the single-blade history (rotor.py `_rotor_power_phase_sum`)
    rebuilt = p1 + np.interp(t - lag, t, p1) + np.interp(t - 2 * lag, t, p1)
    w = float(np.mean(om[m]))  # 4 decimals in the csv: not usable as omega
    means = [float(np.mean(np.interp(t[m] - k * lag, t, p1))) for k in range(BLADES)]
    # the same three windows on the torque, to separate "another window" from rounding / interpolation
    qmeans = [float(np.mean(np.interp(t[m] - k * lag, t, q))) for k in range(BLADES)]
    o["cause"] = {
        "run": str(run),
        "n_samples_window": int(m.sum()),
        "window_s": [float(t[m][0]), float(t[m][-1])],
        "window_minus_one_revolution_s": float(m.sum() * 0.01 - T_REV),
        "csv_omega_column_mean (4 decimals)": w,
        "single_blade_power_over_omega_torque_minus_1 (window mean)": float(np.mean(p1[m]) / (omega_rigid * np.mean(q[m])) - 1.0),
        "rotor_equivalent_column_rebuilt_from_single_blade_max_rel": float(np.max(np.abs(rebuilt[m] / p3[m] - 1.0))),
        "mean_rotor_equivalent_over_3_x_mean_single_minus_1": float(np.mean(p3[m]) / (BLADES * np.mean(p1[m])) - 1.0),
        "phase_window_means_over_current_window_minus_1 (power, lag 0, T/3, 2T/3)": [x / means[0] - 1.0 for x in means],
        "phase_window_means_over_current_window_minus_1 (torque, same windows)": [x / qmeans[0] - 1.0 for x in qmeans],
        "phase_windows_s": [[float(t[m][0] - k * lag), float(t[m][-1] - k * lag)] for k in range(BLADES)],
        "mean_of_the_three_torque_windows_over_current_minus_1": float(np.mean(qmeans) / qmeans[0] - 1.0),
        "torque_previous_revolution_over_last_minus_1": float(C5.rev_mean(t, q, T_END, T_REV, 1) / C5.rev_mean(t, q, T_END, T_REV) - 1.0),
    }
    out[case] = o
    print(f"== {case}")
    print(json.dumps({k: v for k, v in o.items() if not k.startswith("D1_row")}, indent=1))
    for k in ("gap_stored", "gap_q0", "gap_loose", "rel_stored", "rel_q0", "rel_loose"):
        print(f"  D1 {k}: {o['D1_row_now'][k]:+.4f} -> {o['D1_row_proposed'][k]:+.4f}")
(Path(__file__).parent / "d1_power_measure.json").write_text(json.dumps(out, indent=1) + "\n")
