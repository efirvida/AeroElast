#!/bin/bash
# L5 T114 Step A (odd/tasks/l5-two-way.md T114; pre-set logs/l5_twoway/trigaux/STEP_A_PRESET.md): the OpenFAST cases of tools/l5tw_t114_trigaux_stepa.py, one single-threaded OpenFAST per task.
# Decks: scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py decks   ($SCRATCH/l5_twoway/t114/<case>, written before the submission; never edited while the job is pending or running)
#   sbatch --partition=sequana_cpu_dev --ntasks=6 --time=00:19:00 --job-name=l5t114_a --export=ALL,CASES="nom_flex nom_rigid chk_edge90 chk_edge270 chk_tilt chk_cone" scripts/slurm/l5_t114_run.sbatch
# One task per case (--ntasks = number of cases, nothing else is requested).  The job refuses to run when the pre-set no longer matches its sha256, records the git commit and the sha256 and exact
# bytes of the tool files it runs, and exits non-zero when ANY case fails (the exit code of every task is kept: no pipeline hides it).  The reading (means / report) is a login-node stage.
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/trigaux/step_a/job-%x-%j.out
set -uo pipefail
REPO=${REPO:-/scratch/leahk/eduardo.donestevez/fem-shell}
cd "$REPO" || exit 2
STEPA=${STEPA:-$REPO/logs/l5_twoway/trigaux/step_a}
( cd "$STEPA" && sha256sum -c preset_sha256.txt ) || { echo "pre-set changed or missing: refusing to run"; exit 2; }
JOB=${SLURM_JOB_ID:-login$$}
export TMPDIR=${SCRATCH:?}/tmp/l5_t114/job-$JOB; mkdir -p "$TMPDIR" || exit 2
export OMP_NUM_THREADS=1
export OPENFAST=${OPENFAST:-$SCRATCH/openfast-5.0.0-dp/bin/openfast}
export RUNS=${RUNS:-$SCRATCH/l5_twoway/t114}
: "${CASES:?CASES must list the case names}"
N=$(echo $CASES | wc -w)
[ "$N" -eq "${SLURM_NTASKS:-$N}" ] || { echo "ntasks ${SLURM_NTASKS:-?} != $N cases"; exit 2; }
for c in $CASES; do [ -f "$RUNS/$c/run.fst" ] || { echo "no deck $c"; exit 2; }; done

# provenance: commit, working-tree state of the tool files, and the exact bytes (the tool is uncommitted)
SNAP="$STEPA/provenance_job-$JOB"; mkdir -p "$SNAP" || exit 2
{ echo "commit $(git rev-parse HEAD 2>&1)"; git status --short -- tools/l5tw_t114_trigaux_stepa.py scripts/slurm/l5_t114_run.sbatch tools/l5_twoway_openfast_deck.py tools/l5tw_t38_fluid_term.py 2>&1; } > "$SNAP/git.txt"
for f in tools/l5tw_t114_trigaux_stepa.py tools/l5_twoway_openfast_deck.py tools/l5tw_t38_fluid_term.py scripts/slurm/l5_t114_run.sbatch; do cp "$f" "$SNAP/$(basename "$f")" || exit 2; done
( cd "$SNAP" && sha256sum -- *.py *.sbatch > sha256.txt )
echo "job $JOB T114 Step A start $(date -Is) nodes ${SLURM_JOB_NODELIST:-?} cases: $CASES"
echo "openfast: $("$OPENFAST" -v 2>&1 | head -2 | tr '\n' ' ')"; cat "$SNAP/git.txt" "$SNAP/sha256.txt"

SRUN_LOG="$TMPDIR/srun.out"
srun --ntasks="$N" --exclusive bash -c 'set -u; cs=($CASES); c=${cs[$SLURM_PROCID]}; cd "$RUNS/$c" || { echo "no deck $c"; exit 2; }
  t0=$(date +%s); echo "case $c start $(date -Is) on $(hostname)"; "$OPENFAST" run.fst > run.log 2>&1; rc=$?; echo "$rc" > rc.txt
  echo "case $c rc $rc wall $(( $(date +%s) - t0 )) s; $(tr "\r" "\n" < run.log | grep -E "terminated normally|FATAL|Simulation CPU" | tr "\n" " ")"; exit $rc' > "$SRUN_LOG" 2>&1
SRUN_RC=$?
grep -v -i 'openib\|mlx5\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$' "$SRUN_LOG" || true
echo "runs end $(date -Is) srun rc $SRUN_RC"

# the job fails when any case failed: srun's code, each case's rc file, and the "terminated normally" line of each log
BAD=0
for c in $CASES; do
  rc=$(cat "$RUNS/$c/rc.txt" 2>/dev/null || echo 99)
  # rc.txt and run.log must be from THIS job (newer than the provenance record written at its start): a stale pass of an earlier run is not a pass
  if [ "$rc" != 0 ] || [ ! "$RUNS/$c/rc.txt" -nt "$SNAP/git.txt" ] || [ ! "$RUNS/$c/run.log" -nt "$SNAP/git.txt" ] \
     || ! tr "\r" "\n" < "$RUNS/$c/run.log" 2>/dev/null | grep -q "OpenFAST terminated normally"; then echo "FAILED case $c (rc $rc)"; BAD=$((BAD + 1)); fi
done
echo "end $(date -Is) failed cases: $BAD"
[ "$SRUN_RC" -eq 0 ] && [ "$BAD" -eq 0 ]
