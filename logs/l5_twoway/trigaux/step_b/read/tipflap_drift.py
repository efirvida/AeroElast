"""T118 read: the tip-flap drift the pre-set's G-H names (last revolution vs previous, limit 1e-4); the gates tool evaluates power / thrust / torque only. Ratio only."""
import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "tools"))
import l5tw_t5_core as C5
import l5tw_t118_read as R
for n in ("n20-11797715", "n30-11797716"):
    b = C5.read_csv_columns(Path(os.environ["SCRATCH"]) / "l5_twoway/t118" / n / "bem_fsi_results/bem_report.csv")
    print(n, "tip-flap drift last vs prev revolution", R.drift_relative(b["Time [s]"], b["Tip Disp Y [m]"], R.T_END, R.T_REV), "limit", R.DRIFT_LIMIT)
