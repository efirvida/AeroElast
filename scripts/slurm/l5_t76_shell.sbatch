#!/bin/bash
# L5 T76 (README logs/l5_twoway/t76/README.md 2-3): the shell side of the flap-stiffness reconciliation, tools/l5tw_t76_shell.py `solve`: three nodal load fields (tip force, uniform line load, the run's mean field), the
# reproduction gate first (exit 4 on failure), then K_eff / K + K_G / K solves of each.  Imports aeroelast from the run's own snapshot snap60 (import proof, exit 5 otherwise).  Copied from scripts/slurm/l5_t68_twin.sbatch;
# no existing sbatch is edited.
#   sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=t76_shell --export=ALL,TAG=m5 scripts/slurm/l5_t76_shell.sbatch
#   M3' (README 2, the closest the current mesher gets to the L3 mesh): TAG=m3p RUN=$SCRATCH/tmp/l5_t76/m3p (a scratch copy of the run's case/ with tip_cap false and no web_min_thickness; see tools/l5tw_t76_read.py `m3p-case`)
# Output: logs/l5_twoway/t76/shell_<TAG>.json; load fields $SCRATCH/l5_twoway/t76/<TAG>/loadcase_{a,b,c}.npz (outside the repository); job log logs/l5_twoway/t76/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t76/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${TAG:=m5}" "${RUN:=$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}"
SNAP=$SCRATCH/tmp/l5_t64/snap60
MEANS=logs/l5_twoway/t64/long/means.npz
export TMPDIR=$SCRATCH/tmp/l5_t76/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t76/$TAG"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} T76 shell TAG=$TAG start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT"); run $RUN"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
scripts/aeroenv.sh python -u tools/l5tw_t76_shell.py solve --run "$RUN" --snap "$SNAP" --means "$MEANS" --of logs/l5_twoway/t68/of_sets.json --tag "$TAG" --out "logs/l5_twoway/t76/shell_${TAG}.json" --fields-dir "$SCRATCH/l5_twoway/t76/$TAG" 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "shell rc $rc end $(date -Is)"
exit "$rc"
