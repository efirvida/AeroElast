#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=24
#SBATCH --output=logs/l5_twoway/t10/t10-%x-%j.out
# L5 two-way T10, N20 CalculiX linear cases only (shell + BeamDyn merged from the first N20 job, 11773628, which died OUT_OF_MEMORY in its batch step:
# with --ntasks only the batch node held 2 of the 16 CPUs, hence ~2 x 15 GB; four ccx runs at once did not fit).  This script sizes the ccx runs to the CPUs of
# the batch node (threads = CPUs, one case at a time) and stops before any work when the node is too small.
# usage: sbatch --partition=sequana_cpu_bigmem --time=02:00:00 --job-name=l5t10N20b scripts/slurm/l5_t10_n20.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t10/snapshot/b0ce3533}
export TMPDIR=$SCRATCH/tmp/l5_t10/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
C=$(taskset -cp $$ | sed 's/.*: //' | tr ',' '\n' | awk -F- 'NF==2{n+=$2-$1+1} NF==1{n+=1} END{print n}')
MEM=$(cat /sys/fs/cgroup/memory.max 2>/dev/null || cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || echo unknown)
echo "job ${SLURM_JOB_ID:-login} host $(hostname) cpus_here=$C cgroup_mem=$MEM cpus_per_node=${SLURM_JOB_CPUS_PER_NODE:-?} nodes=${SLURM_JOB_NODELIST:-?} start $(date -Is)"
if [ "$C" -lt 6 ]; then echo "only $C CPUs on the batch node: ccx at N20 needs ~6+ CPUs of memory; stopping before any work"; exit 3; fi
if [ ! -d "$SNAP/src/aeroelast" ] || [ -d "$SNAP/src/_aeroelast" ]; then echo "bad snapshot $SNAP"; exit 2; fi
export PYTHONPATH=$SNAP/src:$PWD V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export CCX_BIN=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8 CCX_BIN_NL=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso
out=logs/l5_twoway/t10/run
W=$SCRATCH/tmp/l5_t10/work_N20b_${SLURM_JOB_ID:-login$$}
mkdir -p "$W"
filter() { grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"; }
scripts/aeroenv.sh python -u tools/l5tw_t10_run.py 20 "$out/t10_N20.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat \
  --workdir "$W" --groups main --only s8r_ps_parked_lin_a s8r_ps_rot_lin_a s8r_ps_parked_lin_full s8r_ps_rot_lin_full \
  --parallel 1 --threads "$C" --no-shell --no-bd --merge-json "$out/t10_N20_first.json" 2>&1 | filter > "$out/t10_N20.log"
tail -n 25 "$out/t10_N20.log"
echo "end $(date -Is)"
