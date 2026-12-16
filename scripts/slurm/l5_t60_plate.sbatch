#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t60/%x-%j.out
# L5 T60 Q1b (README Part 3 + amendment A1): the plate of the lowest te_95 mode of the N20 modes file, ours MITC4 and CalculiX S8R against the classical closed form (tools/l5tw_t60_plate.py).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t60_plate scripts/slurm/l5_t60_plate.sbatch                       # compression (plate.json)
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t60_plate_s --export=ALL,LOAD=shear scripts/slurm/l5_t60_plate.sbatch   # tension + shear (plate_shear.json)
# TMPDIR is a per-job directory under $SCRATCH/tmp/l5_t60 and is never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
CCX=${CCX:-/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso}
export TMPDIR=$SCRATCH/tmp/l5_t60/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then echo "snapshot $SNAP carries the tracked shim without its .so"; exit 2; fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} plate T60 snapshot $SNAP tree $(git rev-parse --short HEAD) start $(date -Is)"
mkdir -p logs/l5_twoway/t60/plate
{ scripts/aeroenv.sh python -u tools/l5tw_t60_plate.py spec --modes logs/l5_twoway/t60/modes/modes_n20.json --out logs/l5_twoway/t60/plate/spec.json \
  && scripts/aeroenv.sh python -u tools/l5tw_t60_plate.py run --spec logs/l5_twoway/t60/plate/spec.json --out logs/l5_twoway/t60/plate/plate${LOAD:+_$LOAD}.json --ccx-bin "$CCX" --threads 4 ${LOAD:+--load $LOAD} ${LEVELS:+--levels $LEVELS}; } 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
# the exit status is the Python stage's (PIPESTATUS[0]), not the filter greps' (grep exits 1 when it keeps no line): a crashed stage must not leave the job COMPLETED 0:0
rc=${PIPESTATUS[0]}
echo "end $(date -Is)"
exit "$rc"
