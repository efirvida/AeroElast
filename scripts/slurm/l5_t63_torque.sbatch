#!/bin/bash
# L5 T63 (odd/tasks/l5-two-way.md S5 S11): torque / thrust decomposition of the nodal aerodynamic forces of runs 11786724 (key off) and 11789095 (key on); pre-set reading in
# logs/l5_twoway/t59/README.md section "T63".   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t63 scripts/slurm/l5_t63_torque.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t63/torque-%x-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t63/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job ${SLURM_JOB_ID:-login} start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t63_torque.py --off "$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724" --on "$SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095" \
  --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --out logs/l5_twoway/t63/torque.json 2>&1 | grep -v -i 'openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "end $(date -Is)"
