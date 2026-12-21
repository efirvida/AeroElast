#!/bin/bash
#SBATCH --export=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --no-requeue
#SBATCH --output=logs/sonata_style0/t7/job-%x-%j.out
# sonata-style0-adoption T7 (logs/sonata_style0/t7/README.md, pre-set and hashed BEFORE this job): one coupled flexible OLAF case at the 8 D wake on the STYLE-0 SONATA blade,
# OpenFAST v5.0.0 double precision WITH OpenMP, 8 threads on ONE node; the deck is a copy of the stored T38 deck with only the blade file replaced (deck_sha_<case>.txt, gate G-C2).
# usage (repo root; --partition and --time on the command line; the case name selects the deck):
#   TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_bigmem --time=36:00:00 --job-name=s0t7_flex_w8  --export=ALL,CASE=flex_w8  scripts/slurm/sonata_style0_t7_olaf.sbatch
#   TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_bigmem --time=36:00:00 --job-name=s0t7_flex_w8z --export=ALL,CASE=flex_w8z scripts/slurm/sonata_style0_t7_olaf.sbatch
# NOT restart-safe by default: it refuses a directory that already has output (no silent overwrite, no silent requeue: --no-requeue).  After a time-out the parent resubmits the same command with RESUME=1 in
# --export, which continues from the latest checkpoint (ChkptTime 8 s of the deck; T38 saw restarted OLAF runs 3.0-3.3 x slower, cause not isolated).
# Waits (at most 60 min) for logs/sonata_style0/t7/gate_prefix.json with pass true (G-C1: the old blade reproduces the stored rows) and exits 7 otherwise.  Never edit this script while a job runs.
set -u
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
: "${CASE:?flex_w8 or flex_w8z}"
README_SHA=e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22
THREADS=8
WORK=$SCRATCH/tmp/sonata_style0/t7
RUN=$WORK/$CASE
export TMPDIR=$WORK/job-${SLURM_JOB_ID:-nojob}; mkdir -p "$TMPDIR"
EXE=$SCRATCH/openfast-5.0.0-dp-omp/bin/openfast
export OMP_NUM_THREADS=$THREADS
echo "job ${SLURM_JOB_ID:-nojob} case $CASE node ${SLURMD_NODENAME:-?} nodelist ${SLURM_JOB_NODELIST:-?} tasks_per_node ${SLURM_TASKS_PER_NODE:-?} nproc $(nproc) cpuset $(taskset -cp $$ | cut -d: -f2) OMP_NUM_THREADS $OMP_NUM_THREADS start $(date -Is) RESUME=${RESUME:-0}"
echo "$README_SHA  logs/sonata_style0/t7/README.md" | sha256sum -c - || { echo "README does not match the sha256 this script was submitted against: refusing to run"; exit 3; }
[ -x "$EXE" ] || { echo "no OpenMP binary $EXE"; exit 2; }
echo "binary sha256 $(sha256sum "$EXE" | cut -c1-64)"
(cd "$RUN" && sha256sum -c "$R/logs/sonata_style0/t7/deck_sha_$CASE.txt") || { echo "deck $RUN does not match deck_sha_$CASE.txt: refusing to run"; exit 3; }
[ -e "$WORK/common" ] || { echo "no $WORK/common"; exit 2; }
if [ "$(nproc)" -lt "$THREADS" ]; then echo "SPLIT ALLOCATION: nproc $(nproc) < $THREADS threads; abort without running anything, resubmit"; exit 6; fi
cd "$RUN" || exit 2
if grep -q "terminated normally" run.log 2>/dev/null; then echo "case $CASE already complete"; exit 0; fi
if [ "${RESUME:-0}" != 1 ] && { [ -e run.log ] || [ -e run.out ] || ls run.*.chkp >/dev/null 2>&1; }; then echo "output already present in $RUN and RESUME is not 1: refusing (never overwrite)"; exit 4; fi
cd "$R" || exit 2
n=0
until scripts/aeroenv.sh python -c "import json,sys; sys.exit(0 if json.load(open('logs/sonata_style0/t7/gate_prefix.json')).get('pass') is True else 1)" >/dev/null 2>&1; do
  n=$((n+1)); [ "$n" -gt 120 ] && { echo "gate_prefix.json has no pass true after 60 min: not running (exit 7)"; exit 7; }
  sleep 30
done
echo "G-C1 gate_prefix.json pass true $(date -Is)"
cd "$RUN" || exit 2
ck=$(ls run.*.chkp 2>/dev/null | sed "s/run\.\([0-9]*\)\.chkp/\1/" | sort -n | tail -1)
t0=$(date +%s)
if [ "${RESUME:-0}" = 1 ] && [ -n "$ck" ]; then echo "restart run.$ck $(date -Is)"; "$EXE" -restart "run.$ck" >> run.log 2>&1; rc=$?
else echo "start from t = 0 $(date -Is)"; "$EXE" run.fst > run.log 2>&1; rc=$?; fi
echo "end $(date -Is) rc $rc wall_s $(( $(date +%s) - t0 )) last time $(tail -n 1 run.out | cut -c1-12)"
tr '\r' '\n' < run.log | grep -E 'OpenMP|Total Real Time|Simulated Time|terminated|FATAL|SEVERE|ERROR' | tail -8
exit $rc
