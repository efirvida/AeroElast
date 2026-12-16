#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 H-E1b README 2.6: work-conjugate reciprocity of the shell tip probes and symmetry of K_eff (tools/l5tw_t52_recip.py), the same mesh / snapshot as the probe job.
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t52_recip scripts/slurm/l5_t52_recip.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}" "${SNAP:=$SCRATCH/tmp/l5_t51/snap}"
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
L=logs/l5_twoway/t52
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} of $RUN, snapshot $SNAP start $(date -Is); README md5: $(md5sum $L/README.md)"
scripts/aeroenv.sh python -u tools/l5tw_t52_recip.py --run-case-solid "$RUN/case/solid.yaml" --out $L/recip.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "python exit ${PIPESTATUS[0]}"
echo "end $(date -Is)"
