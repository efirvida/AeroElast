#!/bin/bash
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t38/%x-%j.out
# L5 T38 option (b) (odd/tasks/l5-two-way.md T38, README section 14 of logs/l5_twoway/t38): one coupled flexible OLAF case at the 8 D wake (flex_w8 = guideline regularisation, flex_w8z = Zhou's set),
# OpenFAST v5.0.0 double precision WITH OpenMP ($SCRATCH/openfast-5.0.0-dp-omp, built by logs/l5_twoway/t38b/build_omp.sbatch), 8 threads on ONE node.  Compute only through SLURM.
# usage (repo root; --ntasks=8 is the only resource request, --partition and --time on the command line; TMPDIR under $SCRATCH/tmp at submission):
#   decks first: scripts/aeroenv.sh python tools/l5tw_t38_fluid_term.py decks --only flex_w8 flex_w8z
#   TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu --ntasks=8 --time=24:00:00 --job-name=t38_flex_w8  --export=ALL,CASE=flex_w8  scripts/slurm/l5_t38_coupled.sbatch
#   TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu --ntasks=8 --time=24:00:00 --job-name=t38_flex_w8z --export=ALL,CASE=flex_w8z scripts/slurm/l5_t38_coupled.sbatch
# Restart-aware: a case whose run.log says "terminated normally" is skipped; a case with a checkpoint (ChkptTime 8 s of the deck) continues from the latest one (`openfast -restart run.<step>`), else it starts from
# t = 0.  A job that hits its time limit, or that aborts because the allocation was split, is resubmitted with the same command.  The job stops at once (exit 6, nothing run) if `nproc` < 8: `--ntasks=8`
# does not guarantee one node (1 of 6 such jobs was split 4 + 4 in T38b) and 8 threads on 4 cores would be slow and meaningless.
# Harvest (when both cases are COMPLETE): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu --ntasks=8 --time=01:00:00 --job-name=t38_cpl_read --export=ALL,STAGES="means coupled" scripts/slurm/l5_t38_read.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${CASE:?flex_w8 or flex_w8z}"
THREADS=8
export TMPDIR=$SCRATCH/tmp/l5_t38/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
EXE=$SCRATCH/openfast-5.0.0-dp-omp/bin/openfast
RUN=$SCRATCH/l5_twoway/t38/$CASE
export OMP_NUM_THREADS=$THREADS
echo "job ${SLURM_JOB_ID:-nojob} case $CASE node ${SLURMD_NODENAME:-?} nodelist ${SLURM_JOB_NODELIST:-?} tasks_per_node ${SLURM_TASKS_PER_NODE:-?} nproc $(nproc) cpuset $(taskset -cp $$ | cut -d: -f2) OMP_NUM_THREADS $OMP_NUM_THREADS start $(date -Is)"
[ -x "$EXE" ] || { echo "no OpenMP binary $EXE"; exit 2; }
cd "$RUN" || { echo "no deck $RUN (run the decks command first)"; exit 2; }
if [ "$(nproc)" -lt "$THREADS" ]; then echo "SPLIT ALLOCATION: nproc $(nproc) < $THREADS threads; abort without running anything, resubmit"; exit 6; fi
if grep -q "terminated normally" run.log 2>/dev/null; then echo "case $CASE already complete"; exit 0; fi
ck=$(ls run.*.chkp 2>/dev/null | sed "s/run\.\([0-9]*\)\.chkp/\1/" | sort -n | tail -1)
t0=$(date +%s)
if [ -n "$ck" ]; then echo "restart run.$ck $(date -Is)"; "$EXE" -restart "run.$ck" >> run.log 2>&1; rc=$?
else echo "start from t = 0 $(date -Is)"; "$EXE" run.fst > run.log 2>&1; rc=$?; fi
echo "end $(date -Is) rc $rc wall_s $(( $(date +%s) - t0 )) last time $(tail -n 1 run.out | cut -c1-12)"
tr '\r' '\n' < run.log | grep -E 'OpenMP|Simulation CPU Time|Simulated Time|terminated|FATAL|SEVERE|ERROR' | tail -8
exit $rc
