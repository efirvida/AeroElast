#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t85/%x-%j.out
# L5 T85: several patch / full cases of tools/l5tw_t85_panel.py in ONE job (the user's submit limit refuses a second job while another worker's jobs run).
# usage (repo root; --ntasks, --partition, --time on the command line, nothing else):
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t85_c1 --export=ALL,SPECS="p20:20:0.72 full20:20:0" scripts/slurm/l5_t85_chain.sbatch
# SPECS = space-separated tag:N:ETA_LO.  Each case is the same call as scripts/slurm/l5_t85_patch.sbatch.  TMPDIR per job under $SCRATCH/tmp/l5_t85, never cleaned here.
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${SPECS:?SPECS}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t51/snap}
BASE=${BASE:-$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml}
export TMPDIR=$SCRATCH/tmp/l5_t85/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
worst=0
for spec in $SPECS; do
  IFS=: read -r TAG N ETA <<<"$spec"
  echo "job ${SLURM_JOB_ID:-login} T85 case TAG=$TAG N=$N ETA_LO=$ETA start $(date -Is)"
  scripts/aeroenv.sh python -u tools/l5tw_t85_panel.py patch --tag "$TAG" --n "$N" --eta-lo "$ETA" --base-case "$BASE" --snap "$SNAP" ${NEV:+--nev $NEV} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
  rc=${PIPESTATUS[0]}; echo "case $TAG exit $rc end $(date -Is)"; [ "$rc" -ne 0 ] && worst=$rc
done
exit $worst
