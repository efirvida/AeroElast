#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t99/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=t99_stations scripts/slurm/l5_t99_stations.sbatch
# L5 T99 (logs/l5_twoway/t99/README.md + README_addendum1.md, both hashed before this job): the solid-2D solves of the yaml at eta 0.25 / 0.40 / 0.50 / 0.60 with b3_secfem in the isolated env $SCRATCH/envs/t99_secfem.
# The commands are in logs/l5_twoway/t99/job_list.txt (`python tools/l5tw_t99_run.py plan`): Y and C at m1-m4, O at m2-m3, S1 and S2 at m2; independent single-process solves, heaviest first, SLURM_NTASKS at a time.
# Each solve skips itself when its json exists (a second submission completes what a first one did not).  Never edit this script while the job is pending or running.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export R
export TMPDIR=$SCRATCH/tmp/t99_job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
E=$SCRATCH/envs/t99_secfem; export PATH=$E/bin:$PATH; unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) ntasks ${SLURM_NTASKS:-8} TMPDIR=$TMPDIR"
sha256sum tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml logs/l5_twoway/t99/README.md logs/l5_twoway/t99/README_addendum1.md tools/l5tw_t99_*.py
python -I -c "import importlib.metadata as m; print({p: m.version(p) for p in ('fenics-dolfinx','petsc4py','b3_secfem','numpy','scipy','shapely','triangle')})"
# one shared FFCx cache would race between the concurrent processes: every command gets its own
run1() { export XDG_CACHE_HOME=$TMPDIR/xdg_$$_$RANDOM; mkdir -p "$XDG_CACHE_HOME"; mkdir -p "$TMPDIR/work_$$"; bash -c "$1 --work $TMPDIR/work_$$" ; }
export -f run1
cat logs/l5_twoway/t99/job_list.txt | xargs -P "${SLURM_NTASKS:-8}" -I{} bash -c 'run1 "{}"'
echo "xargs exit $?"
ls logs/l5_twoway/t99/stations | wc -l
echo "end $(date -Is)"
