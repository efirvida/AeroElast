#!/bin/bash
# L5 T58: number of tests the PRESERVE suites collect (the pass/skip summary line of job 11789005 was filtered out of its log by the job's own grep -v PASSED).
#   sbatch --partition=sequana_cpu_dev --ntasks=2 --time=00:19:00 --job-name=l5t58_collect scripts/slurm/l5_t58_collect.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t58/collect-%x-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t58/collect-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
scripts/aeroenv.sh python -m pytest tests/validation/bem tests/bem --collect-only -q -p no:cacheprovider --basetemp="$TMPDIR/bt" 2>&1 | tail -n 3
