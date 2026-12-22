#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t99/job-%x-%j.out
# usage (from the repository root): sbatch --partition=sequana_cpu_dev --job-name=t99_opensg scripts/slurm/l5_t99_opensg.sbatch
# L5 T99 addendum 2 (logs/l5_twoway/t99/README_addendum2_opensg.md, hashed before this job): the OpenSG 2.4.0 (tri3, direct solver) solves of the same meshes as the b3_secfem job, in the isolated venv $SCRATCH/envs/t99_opensg.
# The commands are in logs/l5_twoway/t99/job_list_opensg.txt (`python tools/l5tw_t99_run.py plan --solver opensg`): Y and C at m1-m4, O at m2-m3, S1 and S2 at m2; heaviest first, SLURM_NTASKS at a time.
# Each solve skips itself when its json exists.  Never edit this script while the job is pending or running.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
export R
export TMPDIR=$SCRATCH/tmp/t99_opensg_job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
E=$SCRATCH/envs/t99_opensg; export PATH=$E/bin:$PATH; unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
echo "job ${SLURM_JOB_ID:-login} start $(date -Is) host $(hostname) ntasks ${SLURM_NTASKS:-8} TMPDIR=$TMPDIR"
sha256sum tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml logs/l5_twoway/t99/README.md logs/l5_twoway/t99/README_addendum1.md logs/l5_twoway/t99/README_addendum2_opensg.md tools/l5tw_t99_*.py
python -I -c "import importlib.metadata as m; print({p: m.version(p) for p in ('opensg','jax','pypardiso','pyamg','numpy','scipy','shapely','triangle')})"
run1() { mkdir -p "$TMPDIR/work_$$"; bash -c "$1 --work $TMPDIR/work_$$" ; }
export -f run1
cat logs/l5_twoway/t99/job_list_opensg.txt | xargs -P "${SLURM_NTASKS:-8}" -I{} bash -c 'run1 "{}"'
echo "xargs exit $?"
ls logs/l5_twoway/t99/stations_opensg | wc -l
echo "end $(date -Is)"
