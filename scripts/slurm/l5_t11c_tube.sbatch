#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --job-name=t11ctube
#SBATCH --output=logs/l5_twoway/t11c/t11c-tube-%x-%j.out
# L5 two-way T11c (odd/tasks/l5-two-way.md S8): thin circular tube cantilever, OUR TL static path, tools/l5tw_t11c_tube.py (ccx runs on the login node, ~80 s).
# usage (repo root): sbatch scripts/slurm/l5_t11c_tube.sbatch   (defaults: meshes 24x80 then 24x160, alphas 0.5 1, 4 load steps; the JSON is rewritten after each mesh)
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
export TMPDIR=$SCRATCH/tmp/l5_t11c/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} nproc=$(nproc) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t11c_tube.py logs/l5_twoway/t11c/tube_ours.json --code ours --meshes ${MESHES:-24x80 24x160} --alphas ${ALPHAS:-0.5 1} --steps ${STEPS:-4} 2>&1 \
  | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|^\s*$" > logs/l5_twoway/t11c/tube_ours.log
tail -n 30 logs/l5_twoway/t11c/tube_ours.log
echo "end $(date -Is)"
