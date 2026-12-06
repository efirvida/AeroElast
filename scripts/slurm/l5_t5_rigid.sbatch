#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=2
#SBATCH --output=logs/l5_twoway/t5/t5rigid-%x-%j.out
# L5 two-way T5: the rigid twin (same BEM, zero displacement) through the production participant; tools/l5tw_t5_rigid.py.
# usage: sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=l5t5_rigid \
#          --export=ALL,SNAP=$SCRATCH/tmp/l5_t5/<rev>,N=20 scripts/slurm/l5_t5_rigid.sbatch
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${SNAP:?}" "${N:?}"
export TMPDIR=$SCRATCH/tmp/l5_t5/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src:$PWD
RUN=$SCRATCH/l5_twoway/t5/rigid-N${N}-${SLURM_JOB_ID:-login$$}
mkdir -p "$RUN"
sed -e "s|@REPO@|$PWD|g" -e "s|@N@|$N|g" -e "s|@WF@|false|g" tools/l5tw_t5_cases/fluid.yaml.in > "$RUN/fluid.yaml"
echo "job ${SLURM_JOB_ID:-login} rigid N=$N snapshot $SNAP ($(cat "$SNAP/COMMIT" 2>/dev/null)) start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)" 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local "
scripts/aeroenv.sh python -u tools/l5tw_t5_rigid.py "$RUN/fluid.yaml" logs/l5_twoway/t5/rigid_N${N}.json 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active" | tail -n 20
echo "end $(date -Is)"
