#!/bin/bash
# L5 T63 follow-up (Q2 / Q3): the rigid twin in the nodal definition, the four delta tables, the ds / dr rule split (pre-set readings: logs/l5_twoway/t63/README.md "T63 follow-up").
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t63r scripts/slurm/l5_t63_rigid.sbatch
# Runs the torque tool first (the rule split at the T51 mean state needs it), then the rigid tool (builds the N20 participant, ~4 min).
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t63/rigid-%x-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t63/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
ON=$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095; OFF=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t63_torque.py --off "$OFF" --on "$ON" --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --out logs/l5_twoway/t63/torque.json 2>&1 | grep -v -i "$F" | tail -n 3
scripts/aeroenv.sh python -u tools/l5tw_t63_rigid.py --run "$ON" --off-report logs/l5_twoway/t51/report.json --on-report logs/l5_twoway/t59/report.json --refs logs/l5_twoway/t44/dt_refs5.json \
  --torque-json logs/l5_twoway/t63/torque.json --out logs/l5_twoway/t63/rigid.json 2>&1 | grep -v -i "$F"
echo "end $(date -Is)"
