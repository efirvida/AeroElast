#!/bin/bash
# L5 T86 (odd/tasks/l5-causal-study.md H.2 test 5, S5 S11; README logs/l5_twoway/t86/README.md): the T73 recipe on the T71 (Zhou 0 / 0, N20) field with OpenFAST's Zhou-configuration profiles (T38 flex_bem_lc),
# tools/l5tw_t86_zhou_bands.py `carrier` (re-reads the profiles, gate G-R) then `run` (static replay of the mean field of the T71 run at 24 azimuths, one field at a time swapped; CCBlade integral); imports aeroelast
# from the T69 snapshot the run used (the import proof is printed, exit 5 otherwise).  The `report` step runs on the login node afterwards.
#   sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t86_zhou scripts/slurm/l5_t86_zhou.sbatch
# Output: logs/l5_twoway/t86/bands.json and the job log logs/l5_twoway/t86/job-<name>-<jobid>.out
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t86/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=$SCRATCH/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251
SNAP=$SCRATCH/tmp/l5_t69/snap
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t86/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILT='openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "job ${SLURM_JOB_ID:-login} T86 zhou bands start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT" | cut -c1-60)"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t86_zhou_bands.py carrier --out logs/l5_twoway/t86/carrier.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
[ "$rc" -eq 0 ] || { echo "G-R failed (rc $rc): the replay is not run"; exit "$rc"; }
scripts/aeroenv.sh python -u tools/l5tw_t86_zhou_bands.py run --run "$RUN" --snap-src "$SNAP/src" --out logs/l5_twoway/t86/bands.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bands rc $rc end $(date -Is)"
exit "$rc"
