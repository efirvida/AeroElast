#!/bin/bash
# L5 T61: the project's smoke gate on the working tree (AGENTS.md: scripts/check.sh quick, ~13 s).  The tool tests of T61 run in the same job.
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=l5t61_quick scripts/slurm/l5_t61_quick.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t61/quick-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
scripts/check.sh quick 2>&1 | tail -n 25
echo "check.sh exit: ${PIPESTATUS[0]}"
export TMPDIR=$SCRATCH/tmp/l5_t61/quick-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
( cd tools/tests && ../../scripts/aeroenv.sh python -m pytest test_l5tw_t61_health.py test_l5tw_t61_onepass.py -q -p no:cacheprovider --basetemp="$TMPDIR/bt" 2>&1 | tail -n 4 )
echo "end $(date -Is)"
