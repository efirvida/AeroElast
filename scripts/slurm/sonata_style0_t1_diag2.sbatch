#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/sonata_style0/t1/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=s0t1_diag2 scripts/slurm/sonata_style0_t1_diag2.sbatch
# sonata-style0-adoption T1, diag2 (logs/sonata_style0/t1/README.md section 6, written before this job): is the eta 0.1 style-0 spread removed by pinning the hash seed and the thread count?
# station 0.1, style 0 (the driver's default), mesh 400, base, tools/l7n_sonata.py, one process per run, cwd = scratch.
#   P p1-p3: PYTHONHASHSEED=0 + OMP/OPENBLAS/MKL_NUM_THREADS=1;  H h1-h3: PYTHONHASHSEED=0 only;  T t1-t3: the thread pins only.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export TMPDIR=$SCRATCH/tmp/sonata_style0_t1/diag2-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR/cwd" "$TMPDIR/mpl"
E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig MPLBACKEND=Agg MPLCONFIGDIR=$TMPDIR/mpl
unset PYTHONHASHSEED OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS
YAML=$R/tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml
OUT=$R/logs/sonata_style0/t1/diag2
mkdir -p "$OUT"
FILTER='^yaml|^eta |^done|Error|Traceback|FAILED|refusing|did not take'
cd "$TMPDIR/cwd" || exit 2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) TMPDIR=$TMPDIR nproc=$(nproc) affinity=$(taskset -cp $$ 2>&1 | sed 's/.*: //')"
run() {  # run <name> <env assignments...>
  local name=$1; shift
  { echo "run=$name pinned: $*"; env "$@" bash -c 'for v in PYTHONHASHSEED OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS; do echo "$v=${!v-<unset>}"; done; echo "nproc=$(nproc)"; echo "affinity=$(taskset -cp $$ 2>&1 | sed "s/.*: //")"'; } > "$OUT/$name.env"
  echo "== $name ($*)"; cat "$OUT/$name.env" | tr '\n' ' '; echo
  env "$@" "$E/bin/python" -u "$R/tools/l7n_sonata.py" "$YAML" "$OUT/$name" 0.1 400 base 2>&1 | grep -E "$FILTER"; echo "$name exit ${PIPESTATUS[0]} $(date -Is)"
}
PIN="OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"
for i in 1 2 3; do run p$i PYTHONHASHSEED=0 $PIN; done
for i in 1 2 3; do run h$i PYTHONHASHSEED=0; done
for i in 1 2 3; do run t$i $PIN; done
echo "end $(date -Is)"
