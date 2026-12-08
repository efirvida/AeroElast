#!/bin/bash
# L5 T16 item 3: production-path confirmation of web_min_thickness.  One (configuration, floor): the case yaml of the T15 diagnostics
# (logs/l5_twoway/t15/diag, configurations E = N20, A = N30) with `web_min_thickness: <WF>` added to the generator block (WF=off: unchanged), the
# mesh built by GmshBladeMesh through FSIRunner._setup_mesh (no array patch), then the same measurements as the T15v variants (diag_variant.py --variant P).
# usage: sbatch --partition=sequana_cpu --ntasks=4 --time=01:00:00 --job-name=t16p_<TAG>_<WF> --export=ALL,TAG=<E|A>,WF=<off|0.00075|...>,SNAP=<frozen src snapshot> scripts/slurm/l5_t16_prod.sbatch
#SBATCH --export=ALL
#SBATCH --output=logs/l5_twoway/t15/diag/prod-%x-%j.out
set -uo pipefail
REPO=/scratch/leahk/eduardo.donestevez/fem-shell
cd $REPO
: "${TAG:?}" "${WF:?}" "${SNAP:?}"
case $TAG in E) ETAS="--eta-k 0.007941045 --eta-m 0.11117012";; A) ETAS="--eta-k 0.0079414 --eta-m 0.11117";; *) echo bad TAG; exit 2;; esac
V=$SCRATCH/tmp/t16/prod_${TAG}_${WF}
mkdir -p $V/case
cp $SCRATCH/tmp/l5_t15/diag/$TAG/case/solid.yaml $V/case/solid.yaml
if [ "$WF" != off ]; then sed -i "s|^\( *\)h_range: \(.*\)\$|\1h_range: \2\n\1web_min_thickness: $WF|" $V/case/solid.yaml; fi
grep -n "chord_divisions\|web_min_thickness\|tip_cap" $V/case/solid.yaml
export TMPDIR=$SCRATCH/tmp/t16/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export PYTHONPATH=$SNAP/src
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
ulimit -n 65535 >/dev/null 2>&1 || true
echo "job ${SLURM_JOB_ID:-login} tag=$TAG floor=$WF snapshot=$SNAP ($(head -c 200 $SNAP/COMMIT)) start $(date -Is)"
cd $V
$REPO/scripts/aeroenv.sh python $REPO/logs/l5_twoway/t15/diag/diag_variant.py case/solid.yaml $V/work $REPO/logs/l5_twoway/t15/diag/prod_${TAG}_${WF}.json --variant P $ETAS --save-modes $V/modes.npz 2>&1 | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active"
echo "end $(date -Is)"
