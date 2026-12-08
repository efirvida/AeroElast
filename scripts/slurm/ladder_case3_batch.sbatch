#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=16
#SBATCH --output=logs/ladder/case3/slurm-%x-%j.out
# FSI analytic ladder, case 3: several operating points in ONE allocation (the submit limit AssocMaxSubmitJobLimit blocks one job
# per point).  Runs scripts/slurm/ladder_case3_run.sbatch as a plain script once per spec, WAVE at a time (each point is two
# processes, ~4 cores).  Spec format "tag ratio ac extra-flags-or--" ; edit SPECS through the environment variable of the same name
# (newline separated) or use the default set of the case 3 report.
# usage (repo root): sbatch --partition=sequana_cpu --time=00:40:00 --job-name=c3_batch scripts/slurm/ladder_case3_batch.sbatch
set -uo pipefail
cd "$PWD"
: "${WAVE:=4}"
if [ -z "${SPECS:-}" ]; then
SPECS="tw02 0.2 0.25 -
tw04 0.4 0.25 -
tw06 0.6 0.25 -
tw08 0.8 0.25 -
sign06 0.6 0.75 -
eq06 0.6 0.25 --weights equal
wf06 0.6 0.25 --wall-flow"
fi
export DT=${DT:-0.01} MAXT=${MAXT:-12}
n=0
while read -r tag ratio ac extra; do
  [ -z "$tag" ] && continue
  [ "$extra" = "-" ] && extra=""
  TAG=$tag RATIO=$ratio AC=$ac EXTRA="$extra" bash scripts/slurm/ladder_case3_run.sbatch > "logs/ladder/case3/run-${tag}-${SLURM_JOB_ID:-login$$}.out" 2>&1 &
  n=$((n+1))
  if [ $((n % WAVE)) -eq 0 ]; then wait; fi
done <<< "$SPECS"
wait
echo "batch done $(date -Is)"
