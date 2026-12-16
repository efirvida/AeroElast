#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=1
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t62/census_%x-%j.out
# L5 T62 M1: census of the CCBlade "NaNs at" lines and of the zeroed-strip fingerprint in the 6000 per-window sectional tables of run 11789095 (T59) and of the reference run 11786724 (T51).
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=1 --job-name=t62_census scripts/slurm/l5_t62_census.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t62/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
T59=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095
T51=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724
for pair in "t59:$T59" "t51:$T51"; do
  lab=${pair%%:*}; run=${pair#*:}
  echo "== census $lab $run $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t62_census.py --run "$run" --out logs/l5_twoway/t62/census_$lab.json --npz logs/l5_twoway/t62/census_$lab.npz 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
done
echo "end $(date -Is)"
