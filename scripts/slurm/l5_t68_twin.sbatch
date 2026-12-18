#!/bin/bash
# L5 T68 item A (README 6.1): the static shell twin of run 11790528 under its own mean nodal loads (tools/l5tw_t56_twin.py solve: production operator K + K_G + K_SP + centrifugal, clamped coned root, N20),
# imported from the run's own snapshot snap60 (import proof, exit 5 otherwise).  Gate G-A1 (README 6.1) is read from the product (gate_displacement of twin_n20.json), not here.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t68_twin --export=ALL scripts/slurm/l5_t68_twin.sbatch
# Output: logs/l5_twoway/t68/shell_twin/{twin_n20.json, var_n20*.npz}; job log logs/l5_twoway/t68/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t68/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528
SNAP=$SCRATCH/tmp/l5_t64/snap60
MEANS=logs/l5_twoway/t64/long/means.npz
export TMPDIR=$SCRATCH/tmp/l5_t68/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T68 shell twin start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
scripts/aeroenv.sh python -u tools/l5tw_t56_twin.py solve --run "$RUN" --tag n20 --strips-from "$MEANS" --like "$MEANS" --snap "$SNAP" --out-dir logs/l5_twoway/t68/shell_twin 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "twin rc $rc end $(date -Is)"
exit "$rc"
