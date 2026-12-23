#!/bin/bash
# L5 T118 (odd/tasks/l5-two-way.md T118, S20): the missing OpenFAST case of the 0R reference pair at the Trigaux point: table0r_rigid = the L5 q0 (style 0R) blade table with every BeamDyn stiffness x1e3, otherwise the
# Step A nominal rigid deck (tools/l5tw_t118_ref0r.py decks; $SCRATCH/l5_twoway/t118/ref0r/table0r_rigid, written before the submission and never edited while the job is pending or running).  A REFERENCE-SIDE number:
# it is run BEFORE the Step B pre-set is frozen, because the pre-set quotes the OpenFAST 0R pair.  One single-threaded OpenFAST (v5.0.0, double precision, the binary of Step A), TMax 120 s as Step A.
#   sbatch --partition=sequana_cpu_dev --ntasks=1 --time=00:19:00 --job-name=l5t118_ref0r scripts/slurm/l5_t118_ref0r.sbatch
# The job refuses to run when Step A's frozen pre-set no longer matches its sha256 (the deck recipe is Step A's), records the commit, the sha256 and the exact bytes of the files it runs, and exits non-zero when
# the case fails.  The reading is a login-node stage (tools/l5tw_t118_ref0r.py means).
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/trigaux/step_b/job-%x-%j.out
set -uo pipefail
REPO=${REPO:-/scratch/leahk/eduardo.donestevez/fem-shell}
cd "$REPO" || exit 2
( cd logs/l5_twoway/trigaux/step_a && sha256sum -c preset_sha256.txt ) || { echo "Step A pre-set changed or missing: refusing to run"; exit 2; }
JOB=${SLURM_JOB_ID:-login$$}
export TMPDIR=${SCRATCH:?}/tmp/l5_t118/job-$JOB; mkdir -p "$TMPDIR" || exit 2
export OMP_NUM_THREADS=1
OPENFAST=${OPENFAST:-$SCRATCH/openfast-5.0.0-dp/bin/openfast}
RUNS=${RUNS:-$SCRATCH/l5_twoway/t118/ref0r}
C=table0r_rigid
[ -f "$RUNS/$C/run.fst" ] || { echo "no deck $C"; exit 2; }
SNAP="$REPO/logs/l5_twoway/trigaux/step_b/provenance_job-$JOB"; mkdir -p "$SNAP" || exit 2
{ echo "commit $(git rev-parse HEAD 2>&1)"; git status --short -- tools/l5tw_t118_ref0r.py scripts/slurm/l5_t118_ref0r.sbatch tools/l5tw_t114_trigaux_stepa.py tools/l5_twoway_openfast_deck.py 2>&1; } > "$SNAP/git.txt"
for f in tools/l5tw_t118_ref0r.py tools/l5tw_t114_trigaux_stepa.py tools/l5_twoway_openfast_deck.py scripts/slurm/l5_t118_ref0r.sbatch; do cp "$f" "$SNAP/$(basename "$f")" || exit 2; done
( cd "$SNAP" && sha256sum -- *.py *.sbatch > sha256.txt ); ( cd "$RUNS/$C" && sha256sum -- * >> "$SNAP/sha256.txt" )
echo "job $JOB T118 ref0r start $(date -Is) on $(hostname) case $C"
echo "openfast: $("$OPENFAST" -v 2>&1 | head -2 | tr '\n' ' ')"; cat "$SNAP/git.txt" "$SNAP/sha256.txt"
cd "$RUNS/$C" || exit 2
t0=$(date +%s); "$OPENFAST" run.fst > run.log 2>&1; rc=$?; echo "$rc" > rc.txt
echo "case $C rc $rc wall $(( $(date +%s) - t0 )) s; $(tr "\r" "\n" < run.log | grep -E "terminated normally|FATAL|Simulation CPU" | tr "\n" " ")"
tr "\r" "\n" < run.log | grep -q "OpenFAST terminated normally" || { echo "FAILED case $C (rc $rc)"; exit 1; }
echo "end $(date -Is)"
[ "$rc" -eq 0 ]
