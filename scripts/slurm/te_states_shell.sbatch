#!/bin/bash
# Trailing-edge states of the shell blade (logs/te_states/PRESET_shell.md), seven cases side by side.
#   sbatch --partition=sequana_cpu --ntasks=28 --time=01:00:00 scripts/slurm/te_states_shell.sbatch
#SBATCH --job-name=teshell
#SBATCH --output=logs/te_states/shell-job-%j.out
set -u; cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
sha256sum -c logs/te_states/PRESET_shell.sha256 || exit 2
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"; [ -s "$IEA15_DECK_DIR/IEA-15-240-RWT_BeamDyn.dat" ] || exit 2
export TMPDIR=$SCRATCH/tmp/teshell-$SLURM_JOB_ID OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4; mkdir -p "$TMPDIR" logs/te_states/shell
for c in "open 20" "base 20" "soft 20" "glue 20" "hard 20" "base 30" "glue 30"; do ( scripts/aeroenv.sh python -u tools/te_states_shell.py $c > "logs/te_states/shell/${c// /_n}.log" 2>&1; echo "$c rc $? $SECONDS s" ) & done; wait
