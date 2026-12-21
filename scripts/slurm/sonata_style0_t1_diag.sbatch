#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t1/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t1_diag scripts/slurm/sonata_style0_t1_diag.sbatch
# sonata-style0-adoption T1, diagnosis of the G-a miss at eta 0.1 (logs/sonata_style0/t1/README.md section 5, written before this job): station 0.1, style 0, mesh 400, base variant.
# A1-A3 = tools/l7n_sonata.py (default style), cwd = scratch; B = tools/l5tw_t84_sonata.py tables (T84's tool), cwd = scratch; C = tools/l7n_sonata.py with cwd = the repository root (as T84's job).
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/sonata_style0_t1/diag-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t1/diag
mkdir -p "$OUT"
FILTER='^yaml|^eta |^done|Error|Traceback|FAILED|refusing'
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) TMPDIR=$TMPDIR"
cd "$TMPDIR/cwd" || exit 2
for r in a1 a2 a3; do
  echo "== $r"; $E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/$r" 0.1 400 base 2>&1 | grep -E "$FILTER"; echo "$r exit ${PIPESTATUS[0]} $(date -Is)"
done
echo "== b"; $E/bin/python -u "$R/tools/l5tw_t84_sonata.py" tables "$YAML" "$OUT/b" 0 0.1 2>&1 | grep -E "$FILTER"; echo "b exit ${PIPESTATUS[0]} $(date -Is)"
cd "$R" || exit 2
echo "== c (cwd = repo root)"; $E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/c" 0.1 400 base 2>&1 | grep -E "$FILTER"; echo "c exit ${PIPESTATUS[0]} $(date -Is)"
[ -f "$R/anbax_BAR00.txt" ] && mv "$R/anbax_BAR00.txt" "$OUT/c_anbax_BAR00.txt" && echo "moved anbax_BAR00.txt into $OUT"
echo "end $(date -Is)"
