#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t90/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=t90_blend scripts/slurm/l5_t90_blend.sbatch
# L5 T90b (logs/l5_twoway/t90/README_b.md, sha256 in preset_b_sha256.txt, written before this job): SONATA c067e7a + ANBA4 9204862, cutoff_style 0, mesh 400, at eta 0.25 / 0.40 / 0.50 / 0.60.
#  (A) the original yaml: outline + areas (tools/l5tw_t90_sonata.py, mesh only) and the tables (tools/l7n_sonata.py, the adopted driver, --cutoff-style 0);
#  (A2) the same outline read at cutoff_style 2, eta 0.50 only;  (B) the same on the derived yaml with every master airfoil resampled (201 points, LE at index 100, cosine distribution).
# New output directories only (l7n_sonata refuses a directory recorded with another key). cwd = a scratch directory: beam_struct_eval writes anbax_BAR00.txt there. Never edit this script while the job is pending or running.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/t90/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YA=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
YB=$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml
OUT=$R/logs/l5_twoway/t90/sonata
TAB=$SCRATCH/l5_twoway/t90
ETAS=0.25,0.4,0.5,0.6
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc) TMPDIR=$TMPDIR"
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
sha256sum "$YA" "$YB"
cd "$TMPDIR/cwd" || exit 2
echo "== A outline, original yaml, style 0"
$E/bin/python -u "$R/tools/l5tw_t90_sonata.py" outline "$YA" "$OUT/outline_A.json" 0 $ETAS 400 > "$OUT/outline_A.log" 2>&1; echo "A exit $? $(date -Is)"; grep -E "^eta |^done|Error|Traceback|FAILED" "$OUT/outline_A.log"
echo "== A2 outline, original yaml, style 2, eta 0.5"
$E/bin/python -u "$R/tools/l5tw_t90_sonata.py" outline "$YA" "$OUT/outline_A2_style2.json" 2 0.5 400 > "$OUT/outline_A2.log" 2>&1; echo "A2 exit $? $(date -Is)"; grep -E "^eta |^done|Error|Traceback|FAILED" "$OUT/outline_A2.log"
echo "== B outline, resampled yaml, style 0"
$E/bin/python -u "$R/tools/l5tw_t90_sonata.py" outline "$YB" "$OUT/outline_B.json" 0 $ETAS 400 > "$OUT/outline_B.log" 2>&1; echo "B exit $? $(date -Is)"; grep -E "^eta |^done|Error|Traceback|FAILED" "$OUT/outline_B.log"
echo "== A tables (tools/l7n_sonata.py, cutoff style 0)"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YA" "$TAB/tables_A" $ETAS 400 base --cutoff-style 0 > "$OUT/tables_A.log" 2>&1; echo "A tables exit $? $(date -Is)"; grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take" "$OUT/tables_A.log"
echo "== B tables"
$E/bin/python -u "$R/tools/l7n_sonata.py" "$YB" "$TAB/tables_B" $ETAS 400 base --cutoff-style 0 > "$OUT/tables_B.log" 2>&1; echo "B tables exit $? $(date -Is)"; grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take" "$OUT/tables_B.log"
sha256sum "$YA" "$YB"
echo "end $(date -Is)"
