#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --output=logs/l5_twoway/t38/%x-%j.out
# L5 T38 (odd/tasks/l5-two-way.md T38): OpenFAST v5.0.0 (double precision) decks of tools/l5tw_t38_fluid_term.py, one or more cases run one after the other.
# usage (repo root; --ntasks=1 is the only resource request; --partition, --time on the command line):
#   scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py decks
#   sbatch --partition=sequana_cpu_bigmem --time=08:00:00 --job-name=t38_flex_w4 --export=ALL,CASES="flex_w4" scripts/slurm/l5_t38_run.sbatch
#   sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=t38_bem_a --export=ALL,CASES="flex_bem flex_bem_g" scripts/slurm/l5_t38_run.sbatch
# OpenFAST is single-threaded here (OPENMP OFF in the build), so one case = one core.  The run directory is $SCRATCH/l5_twoway/t38/<case>/ (run.out, run.log, the OpenFAST summary).
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t38_proxy --export=ALL,STAGE=proxy scripts/slurm/l5_t38_run.sbatch
#   STAGE=login CASES=<case> nohup bash scripts/slurm/l5_t38_run.sbatch   # login node, restarts from the checkpoint after the 30-min CPU kill
#   sbatch --partition=sequana_cpu_dev --ntasks=3 --time=00:19:00 --job-name=t38_chain --export=ALL,STAGE=chain,CASES="a b c",CHAIN_N=1 scripts/slurm/l5_t38_run.sbatch
# STAGE=chain: the same cases in 19-min dev-partition slices restarted from checkpoints, successor jobs submitted by the job itself (see the block below).
# STAGE=proxy: the static proxy of tools/l5tw_t38_fluid_term.py (production operator on the straight Zhou-configuration N20 mesh, frozen T22 snapshot, one solve per load set; needs ``strips`` run first).
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t38/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if [ "${STAGE:-openfast}" = proxy ]; then
  SNAP=$SCRATCH/tmp/l5_t22/snap
  export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
  export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
  echo "job ${SLURM_JOB_ID:-login} STAGE=proxy snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t38_fluid_term.py proxy 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
  echo "end $(date -Is)"
  exit 0
fi
: "${CASES:?space separated case names of tools/l5tw_t38_fluid_term.py}"
OPENFAST=$SCRATCH/openfast-5.0.0-dp/bin/openfast
RUNS=$SCRATCH/l5_twoway/t38
if [ "${STAGE:-openfast}" = login ]; then
  # STAGE=login (login node only, one case per process): the login shell kills a process at 1800 s of CPU time (ulimit -t, SIGKILL, rc 137), so the case is restarted from its latest checkpoint
  # (ChkptTime of the deck) until its run.log says "terminated normally"; at most 12 slices.
  c=${CASES%% *}; cd "$RUNS/$c" || exit 2
  for n in $(seq 1 12); do
    grep -q "terminated normally" run.log 2>/dev/null && break
    ck=$(ls run.*.chkp 2>/dev/null | sed "s/run\.\([0-9]*\)\.chkp/\1/" | sort -n | tail -1)
    if [ -n "$ck" ]; then echo "case $c slice $n restart run.$ck $(date -Is)"; nice -n 10 "$OPENFAST" -restart "run.$ck" >> run.log 2>&1; rc=$?
    else echo "case $c slice $n start $(date -Is)"; nice -n 10 "$OPENFAST" run.fst > run.log 2>&1; rc=$?; fi
    echo "case $c slice $n rc $rc end $(date -Is) last time $(tail -n 1 run.out | cut -c1-12)"
  done
  exit 0
fi
if [ "${STAGE:-openfast}" = chain ]; then
# STAGE=chain: dev-partition slices (< 20 min) of long OLAF runs, one case per task.  Each slice starts the case, or restarts it from its latest checkpoint (ChkptTime in the deck, run.<step>.chkp),
  # and is stopped by `timeout` before the walltime; the job then submits its successor for the cases whose run.log does not yet say "terminated normally" (at most 40 links, CHAIN_N counts).
  LIMIT=${LIMIT:-1000}; CHAIN_N=${CHAIN_N:-1}
  echo "job ${SLURM_JOB_ID:-login} STAGE=chain link $CHAIN_N cases [$CASES] nodes ${SLURM_JOB_NODELIST:-?} start $(date -Is)"
  export LIMIT OPENFAST RUNS
  srun --ntasks="$SLURM_NTASKS" --exclusive bash -c 'set -u; cs=($CASES); c=${cs[$SLURM_PROCID]}; cd "$RUNS/$c" || exit 2
    if grep -q "terminated normally" run.log 2>/dev/null; then echo "case $c already complete"; exit 0; fi
    ck=$(ls run.*.chkp 2>/dev/null | sed "s/run\.\([0-9]*\)\.chkp/\1/" | sort -n | tail -1)
    if [ -n "$ck" ]; then echo "case $c restart run.$ck $(date -Is) on $(hostname)"; timeout "$LIMIT" "$OPENFAST" -restart "run.$ck" >> run.log 2>&1; rc=$?
    else echo "case $c start $(date -Is) on $(hostname)"; timeout "$LIMIT" "$OPENFAST" run.fst > run.log 2>&1; rc=$?; fi
    echo "case $c slice rc $rc end $(date -Is) last time $(tail -n 1 run.out | cut -c1-12)"
    [ "$rc" -eq 0 ] || [ "$rc" -eq 124 ] || { echo "case $c FAILED rc $rc" > chain_failed; exit "$rc"; }'
  left=""; n=0
  for c in $CASES; do
    if ! grep -q "terminated normally" "$RUNS/$c/run.log" 2>/dev/null && [ ! -e "$RUNS/$c/chain_failed" ]; then left="$left $c"; n=$((n+1)); fi
  done
  echo "cases not complete:[$left] end $(date -Is)"
  if [ "$n" -gt 0 ] && [ "$CHAIN_N" -lt 40 ]; then
    sbatch --partition=sequana_cpu_dev --ntasks="$n" --time=00:19:00 --job-name=t38_chain --export=ALL,STAGE=chain,CASES="${left# }",CHAIN_N=$((CHAIN_N+1)) scripts/slurm/l5_t38_run.sbatch
  fi
  exit 0
fi
echo "job ${SLURM_JOB_ID:-login} cases [$CASES] node ${SLURMD_NODENAME:-$(hostname)} start $(date -Is)"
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
