#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t56/%x-%j.out
# L5 T56 (W3 0.95 R twist: TE-panel rotation and nonlinearity): STAGE=twin (static twin + load variants of one mesh) | reads (the 0.95 R reads of the twin fields, login-sized).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t56_twin_n20 --export=ALL,STAGE=twin,TAG=n20 scripts/slurm/l5_t56_twin.sbatch
#   sbatch --partition=sequana_cpu     --ntasks=8 --time=01:30:00 --job-name=t56_twin_n30 --export=ALL,STAGE=twin,TAG=n30 scripts/slurm/l5_t56_twin.sbatch
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t56_reads --export=ALL,STAGE=reads scripts/slurm/l5_t56_twin.sbatch   (STAGE=twin,reads runs both; reads skips the fields already read)
# TAG n20 = the T51 run 11786724 (its own stored loads and displacement are the gate), n30 = the N30 run 11781412 (its case/ and node order; the loads are the T51 strips).
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t56 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STAGE:?twin|reads}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
export TMPDIR=$SCRATCH/tmp/l5_t56/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STAGE=$STAGE TAG=${TAG:-} snapshot $SNAP ($(head -c 100 "$SNAP/COMMIT" 2>/dev/null)) tree $(git rev-parse --short HEAD) start $(date -Is)"
echo "README (pre-run text) md5: $(md5sum logs/l5_twoway/t56/README.md)"
for ST in ${STAGE//,/ }; do
case "$ST" in
  twin)
    case "$TAG" in
      n20) RUN=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724; LIKE=logs/l5_twoway/t51/means.npz ;;
      n30) RUN=$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412; LIKE=logs/l5_twoway/t28/means.npz ;;
      *) echo "TAG $TAG"; exit 2 ;;
    esac
    scripts/aeroenv.sh python -u tools/l5tw_t56_twin.py solve --run "$RUN" --tag "$TAG" --strips-from logs/l5_twoway/t51/means.npz --like "$LIKE" --snap "$SNAP" 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  reads)
    scripts/aeroenv.sh python -u tools/l5tw_t56_reads.py --snap "$SNAP" --skip-existing ${FIELDS:+--fields $FIELDS} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  *) echo "STAGE $ST"; exit 2 ;;
esac
done
echo "end $(date -Is)"
