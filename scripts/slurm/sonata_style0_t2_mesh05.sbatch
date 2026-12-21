#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t2/mesh05/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t2_m05_s0 scripts/slurm/sonata_style0_t2_mesh05.sbatch 0      (and ... --job-name=s0t2_m05_s2 ... 2)
# sonata-style0-adoption T2 part B (logs/sonata_style0/t2/mesh05/README.md, written and hashed BEFORE this job): stations 0.45, 0.50, 0.55, 0.555, 0.60, 0.65, base variant, cutoff_style <arg>,
# SONATA mesh 200, 300, 400, 500, 600, 800 (tools/l7n_sonata.py: K and M), then the mesh-only material areas (tools/l5tw_t84_sonata.py areas) at mesh 200 and 400.
# A failed build is recorded as FAILED and NOT retried. Output directories are new: logs/sonata_style0/t2/mesh05/s<style>/m<mesh>, areas_s<style>_m<mesh>.json. cwd = a scratch directory (anbax_BAR00.txt).
set -u
STYLE=${1:?cutoff_style (0 or 2) as the first argument}
case "$STYLE" in 0|2) ;; *) echo "style must be 0 or 2"; exit 2;; esac
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=b1043979851bed390c2092adc5db1ffeb0790f8d9bcc3ceb5ee1585f83720cb0
echo "job ${SLURM_JOB_ID:-login} style $STYLE start $(date -Is) host $(hostname) nproc $(nproc)"
echo "$README_SHA  logs/sonata_style0/t2/mesh05/README.md" | sha256sum -c - || { echo "README of part B does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/sonata_style0_t2_mesh05/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t2/mesh05
ETAS=0.45,0.5,0.55,0.555,0.6,0.65
cd "$TMPDIR/cwd" || exit 2
echo "env PYTHONHASHSEED=${PYTHONHASHSEED-unset} OMP_NUM_THREADS=${OMP_NUM_THREADS-unset} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS-unset} MKL_NUM_THREADS=${MKL_NUM_THREADS-unset}"
echo "SONATA $(git -C $SCRATCH/tmp/sonata-src/SONATA rev-parse --short HEAD) ANBA4 $(git -C $SCRATCH/tmp/sonata-src/anba4 rev-parse --short HEAD)"
for MESH in 200 300 400 500 600 800; do
  echo "== build style $STYLE mesh $MESH $(date -Is)"
  $E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/s$STYLE/m$MESH" $ETAS $MESH base --cutoff-style $STYLE 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take"
  echo "build style $STYLE mesh $MESH exit ${PIPESTATUS[0]} $(date -Is)"
done
for MESH in 200 400; do
  echo "== areas style $STYLE mesh $MESH $(date -Is)"
  $E/bin/python -u "$R/tools/l5tw_t84_sonata.py" areas "$YAML" "$OUT/areas_s${STYLE}_m$MESH.json" $STYLE $ETAS $MESH 2>&1 | grep -E "^eta |Error|Traceback|FAILED"
  echo "areas style $STYLE mesh $MESH exit ${PIPESTATUS[0]} $(date -Is)"
done
echo "end $(date -Is)"
