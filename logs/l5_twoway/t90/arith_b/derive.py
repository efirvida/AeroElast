"""T90b: write the derived yaml (every master airfoil resampled to 201 points, LE at index 100, cosine chordwise distribution) under $SCRATCH/l5_twoway/t90/ and print the report (no SONATA)."""
import json, os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "tools"))
import l5tw_t90_blend as B
repo = Path(__file__).resolve().parents[4]
dst = Path(os.environ["SCRATCH"]) / "l5_twoway/t90/IEA-15-240-RWT_resampled.yaml"
rep = B.derive_yaml(repo / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", dst, 201, 100)
Path(__file__).with_name("derive_report.json").write_text(json.dumps(rep, indent=1))
print("source sha256", rep["source_sha256"]); print("derived", rep["derived"], rep["derived_sha256"])
for m in rep["masters"]:
    print(f"{m['name']:>16s} n {m['n_old']:>3d} LE {m['i_le_old']:>3d} | max dev new->old {m['max_dev_new_to_old']:.2e}  old->new {m['max_dev_old_to_new']:.2e} | max spacing old {m['max_spacing_old']:.2e} new {m['max_spacing_new']:.2e}")
