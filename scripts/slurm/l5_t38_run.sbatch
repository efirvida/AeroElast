#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --output=logs/l5_twoway/t38/%x-%j.out
# L5 T38 (odd/tasks/l5-two-way.md T38): OpenFAST v5.0.0 (double precision) decks of tools/l5tw_t38_fluid_term.py.  Compute only through SLURM; nothing runs on the login node.
# usage (repo root; --ntasks is the only resource request; --partition, --time on the command line):
#   scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py decks
#   sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=t38_bem_a --export=ALL,CASES="flex_bem flex_bem_g" scripts/slurm/l5_t38_run.sbatch      # cases one after the other (BEM cases ~4 min each)
#   sbatch --partition=sequana_cpu --ntasks=11 --time=12:00:00 --job-name=t38_multi --export=ALL,STAGE=multi,CASES="a b ... (11 names)" scripts/slurm/l5_t38_run.sbatch   # one case per task, restart-aware
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t38_proxy --export=ALL,STAGE=proxy scripts/slurm/l5_t38_run.sbatch
# OpenFAST is single-threaded here (OPENMP OFF in the build), so one case = one core.  The run directory is $SCRATCH/l5_twoway/t38/<case>/ (run.out, run.log, checkpoints run.<step>.chkp).
# STAGE=multi: --ntasks = number of cases; srun places one single-threaded OpenFAST per task.  A case whose run.log says "terminated normally" is skipped; a case with a checkpoint (ChkptTime of the OLAF decks)
#   continues from the latest one (`openfast -restart run.<step>`), otherwise it starts from t = 0.  A job that hits its time limit is resubmitted with the same command and continues from the checkpoints.
# STAGE=proxy: the static proxy of tools/l5tw_t38_fluid_term.py (production operator on the straight Zhou-configuration N20 mesh, frozen T22 snapshot, one solve per load set; needs ``strips`` run first).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t38/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
if [ "${STAGE:-openfast}" = proxy ]; then
  SNAP=$SCRATCH/tmp/l5_t22/snap
  export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
  export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
  echo "job ${SLURM_JOB_ID:-nojob} STAGE=proxy snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t38_fluid_term.py proxy 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
  echo "end $(date -Is)"
  exit 0
fi
: "${CASES:?space separated case names of tools/l5tw_t38_fluid_term.py}"
export OPENFAST=$SCRATCH/openfast-5.0.0-dp/bin/openfast
export RUNS=$SCRATCH/l5_twoway/t38
if [ "${STAGE:-openfast}" = multi ]; then
  echo "job ${SLURM_JOB_ID:-nojob} STAGE=multi cases [$CASES] nodes ${SLURM_JOB_NODELIST:-?} start $(date -Is)"
  srun --ntasks="$SLURM_NTASKS" --exclusive bash -c 'set -u; cs=($CASES); c=${cs[$SLURM_PROCID]}; cd "$RUNS/$c" || exit 2
    if grep -q "terminated normally" run.log 2>/dev/null; then echo "case $c already complete"; exit 0; fi
    ck=$(ls run.*.chkp 2>/dev/null | sed "s/run\.\([0-9]*\)\.chkp/\1/" | sort -n | tail -1)
    if [ -n "$ck" ]; then echo "case $c restart run.$ck $(date -Is) on $(hostname)"; "$OPENFAST" -restart "run.$ck" >> run.log 2>&1; rc=$?
    else echo "case $c start $(date -Is) on $(hostname)"; "$OPENFAST" run.fst > run.log 2>&1; rc=$?; fi
    echo "case $c rc $rc end $(date -Is) last time $(tail -n 1 run.out | cut -c1-12)"; exit $rc'
  echo "end $(date -Is)"
  exit 0
fi
echo "job ${SLURM_JOB_ID:-nojob} cases [$CASES] node ${SLURMD_NODENAME:-?} start $(date -Is)"
rc_all=0
for c in $CASES; do
  cd "$RUNS/$c" || { echo "no deck $c"; rc_all=2; continue; }
  echo "case $c start $(date -Is)"
  "$OPENFAST" run.fst > run.log 2>&1
  rc=$?
  echo "case $c rc $rc end $(date -Is); $(tr '\r' '\n' < run.log | grep -E 'Simulated Time|Simulation CPU Time|terminated normally|FATAL' | tr '\n' ' ')"
  [ $rc -eq 0 ] || rc_all=$rc
  cd /scratch/leahk/eduardo.donestevez/fem-shell
done
echo "end $(date -Is) rc $rc_all"
exit $rc_all
