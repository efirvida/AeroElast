#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=01:00:00
#SBATCH --output=logs/sonata_style0/t2/job-%x-%j.out
# usage (from the repository root): sbatch --partition=<sequana_cpu or sequana_cpu_bigmem, the one with fewer of the user's running jobs> --job-name=s0t2_conv scripts/slurm/sonata_style0_t2_conv.sbatch
# sonata-style0-adoption T2, convergence of the section discretisation (logs/sonata_style0/t2/README.md section 4, written before this job): tools/l7n_sonata.py, base variant,
# --cutoff-style 0, stations 0.1, 0.25, 0.5, 0.55, 0.8, 0.95, SONATA mesh 200, then 400, then 800 (mesh-major order: a time-out leaves the coarser meshes complete).
# Output logs/sonata_style0/t2/conv/m<mesh>; re-submission is safe (stations already written under their own stamp are skipped). cwd = a scratch directory (anbax_BAR00.txt).
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/sonata_style0_t2/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t2
ETAS=0.1,0.25,0.5,0.55,0.8,0.95
cd "$TMPDIR/cwd" || exit 2
echo "job ${SLURM_JOB_ID:-login} convergence start $(date -Is) host $(hostname) nproc $(nproc) TMPDIR=$TMPDIR"
echo "env PYTHONHASHSEED=${PYTHONHASHSEED-unset} OMP_NUM_THREADS=${OMP_NUM_THREADS-unset} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS-unset} MKL_NUM_THREADS=${MKL_NUM_THREADS-unset}"
for MESH in 200 400 800; do
  echo "== mesh $MESH $(date -Is)"
  $E/bin/python -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/conv/m$MESH" $ETAS $MESH base --cutoff-style 0 2>&1 | grep -E "^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take"
  echo "mesh $MESH exit ${PIPESTATUS[0]} $(date -Is)"
done
echo "end $(date -Is)"
