#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t11c/t11c-annulus-%x-%j.out
# L5 two-way T11c (odd/tasks/l5-two-way.md S8): Sze 2004 slit annular plate, tools/l5tw_t11c_annulus.py.
# usage (repo root): sbatch --job-name=t11cann_ours --export=ALL,CODE=ours,MESHES="40x4 80x8 160x16" scripts/slurm/l5_t11c_annulus.sbatch
#                    sbatch --job-name=t11cann_ccx  --export=ALL,CODE=ccx,MESHES="40x4 80x8 160x16" scripts/slurm/l5_t11c_annulus.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
CODE=${CODE:-ours}; MESHES=${MESHES:-"40x4 80x8"}
export TMPDIR=$SCRATCH/tmp/l5_t11c/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
echo "job ${SLURM_JOB_ID:-login} code=$CODE meshes=[$MESHES] nproc=$(nproc) start $(date -Is)"
scripts/aeroenv.sh python -u tools/l5tw_t11c_annulus.py logs/l5_twoway/t11c/annulus_$CODE.json --code $CODE --meshes $MESHES --steps 16 2>&1 \
  | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|^\s*$" > logs/l5_twoway/t11c/annulus_$CODE.log
tail -n 30 logs/l5_twoway/t11c/annulus_$CODE.log
echo "end $(date -Is)"
