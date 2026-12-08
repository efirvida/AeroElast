#!/bin/bash
# L5 T16 item 3: the default (option off) mesh against the base commit.  Builds GmshBladeMesh at chord_divisions=N (production settings of the L5 case:
# skin_reference mid, span_aspect 1, h_range [0.05, 0.25], renumber rcm) with the src given in SNAP and prints a sha256 of coordinates, connectivity,
# every node / element set and every section.  Run it twice (SNAP = git archive of the base commit, SNAP = the working tree snapshot) and compare.
# usage: sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=t16d_<tag>_<N> --export=ALL,N=<20|30>,SNAP=<src snapshot>,TAG=<base|new>[,WF=<metres>] scripts/slurm/l5_t16_digest.sbatch
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t15/diag/digest-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd $REPO
: "${N:?}" "${SNAP:?}" "${TAG:?}"
export TMPDIR=$SCRATCH/tmp/t16/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4
echo "job ${SLURM_JOB_ID:-login} tag=$TAG N=$N snapshot=$SNAP ($(head -c 200 $SNAP/COMMIT)) start $(date -Is)"
$REPO/scripts/aeroenv.sh python $REPO/logs/l5_twoway/t15/diag/t16_digest.py $N ${WF:-none} 2>&1 | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
