#!/bin/bash
# L5 T108 (logs/l5_twoway/t108/README.md section 6 step 2): the ours-side companion, the T103 replay of the stored N20 mean field (run 11790528, snapshot snap60) with one CCBlade option forced per process:
# S0 (no-op control), S3 tiploss=False, S4 hubloss=False, S5 wakerotation=False, S6 usecd=False.  No shell solve, no coupled run, nothing under src/.
#   sbatch --partition=sequana_cpu_dev --ntasks=5 --time=00:19:00 --job-name=l5t108_ours scripts/slurm/l5_t108_ours.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=5
#SBATCH --output=logs/l5_twoway/t108/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
RUN=${RUN:-$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t64/snap60}
MEANS=${MEANS:-logs/l5_twoway/t64/long/means.npz}
export PYTHONPATH=$SNAP/src
export TMPDIR=$SCRATCH/tmp/l5_t108/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=${OMP:-1} OPENBLAS_NUM_THREADS=${OMP:-1}
echo "job ${SLURM_JOB_ID:-login} T108 ours start $(date -Is); snapshot commit: $(head -n 1 "$SNAP/COMMIT")"
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep --line-buffered -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
# SWITCHES: the processes to run (default all five); PARALLEL=0 runs them one after the other (login node, the T103 / T107 precedent)
for s in ${SWITCHES:-S0 S3 S4 S5 S6}; do
  if [ "${PARALLEL:-1}" = "1" ]; then
    ( scripts/aeroenv.sh python -u tools/l5tw_t108_run.py ours "$s" --run "$RUN" --means "$MEANS" --snap-src "$SNAP/src" --out "logs/l5_twoway/t108/ours_replay_$s.json" 2>&1 | grep --line-buffered -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$' > "logs/l5_twoway/t108/ours_$s.out"; echo "$s rc ${PIPESTATUS[0]}" ) &
  else
    scripts/aeroenv.sh python -u tools/l5tw_t108_run.py ours "$s" --run "$RUN" --means "$MEANS" --snap-src "$SNAP/src" --out "logs/l5_twoway/t108/ours_replay_$s.json" 2>&1 | grep --line-buffered -v -i 'openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$' > "logs/l5_twoway/t108/ours_$s.out"; echo "$s rc ${PIPESTATUS[0]}"
  fi
done
wait
echo "ours end $(date -Is)"
