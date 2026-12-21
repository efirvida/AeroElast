#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t2/massprobe/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t2_massprobe scripts/slurm/sonata_style0_t2_massprobe.sbatch
# sonata-style0-adoption T2 mass probe (logs/sonata_style0/t2/massprobe/README.md, written and hashed BEFORE this job): per-layer cell area and exact layer region at eta 0.40, 0.45, 0.50, 0.53, 0.54,
# 0.55, 0.555, 0.56, 0.57, 0.58, 0.60, 0.65, SONATA mesh 400, base variant, cutoff_style 0 then 2 (logs/sonata_style0/t2/massprobe/layer_read.py, mesh only). A failed build is recorded and NOT retried.
# Output directories are new (layers3_s0, layers3_s2); the reader refuses an existing one. (Job 11794898 wrote layers_s0 / layers_s2 and job 11794909 layers2_s0 / layers2_s2 with a reader that
# missed the sibling triangles of SONATA's in-place quad split: per-layer cell areas were half, see RESULT.md. This script was edited only after those jobs ended, never while one was pending or running.)
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=01943458ff75a47cc8d30998c6319eba721539ababcf5a94d4dfc97045c4f8ec
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t2/massprobe/README.md" | sha256sum -c - || { echo "README of the probe does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0_t2_massprobe/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t2/massprobe
ETAS=0.4,0.45,0.5,0.53,0.54,0.55,0.555,0.56,0.57,0.58,0.6,0.65
cd "$TMPDIR/cwd" || exit 2
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
for STYLE in 0 2; do
  echo "== style $STYLE $(date -Is)"
  $E/bin/python -u "$R/logs/sonata_style0/t2/massprobe/layer_read.py" "$YAML" "$OUT/layers3_s$STYLE" $STYLE $ETAS 400 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take|exists"
  echo "style $STYLE exit ${PIPESTATUS[0]} $(date -Is)"
done
echo "end $(date -Is)"
