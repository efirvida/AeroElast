#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --no-requeue
#SBATCH --output=logs/sonata_style0/t7/job-%x-%j.out
# sonata-style0-adoption T7 C07 (logs/sonata_style0/t7/README.md, hashed BEFORE this job): the T86 recipe (copy of scripts/slurm/l5_t86_zhou.sbatch, which is NOT edited) with the carrier = the style-0 flex_bem_lc profiles:
# `l5tw_t86_zhou_bands.py carrier` (re-reads the profiles, gate G-R against the style-0 means) then `run` (static replay of the T71 mean field, CCBlade integral); aeroelast from the T69 snapshot (import proof, exit 5 otherwise).
# Needs means_style0.json with flex_bem_lc COMPLETE (job s0t7_short).  The `report` step runs on the login node afterwards.
# usage (repo root): TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=s0t7_c07 scripts/slurm/sonata_style0_t7_c07.sbatch
set -uo pipefail
R=/scratch/leahk/eduardo.donestevez/fem-shell
cd "$R" || exit 2
README_SHA=e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22
RUN=$SCRATCH/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251
SNAP=$SCRATCH/tmp/l5_t69/snap
WORK=$SCRATCH/tmp/sonata_style0/t7
O=logs/sonata_style0/t7/c07
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$WORK/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$O"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
FILT='openib\|mlx5\|^---\|not what you wanted\|ignored for this job\|but there are no active\|WARNING: There\|Local host\|^$'
echo "job ${SLURM_JOB_ID:-login} s0t7 C07 start $(date -Is); snapshot: $(head -n 1 "$SNAP/COMMIT" | cut -c1-60)"
echo "$README_SHA  logs/sonata_style0/t7/README.md" | sha256sum -c - || { echo "README mismatch: refusing to run"; exit 3; }
scripts/aeroenv.sh python -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if aeroelast.__file__.startswith('$SNAP/src') and _aeroelast.__file__.startswith('$SNAP/src') else 5)" 2>&1 | grep -v -i "$FILT"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from $SNAP: not measuring"; exit 5; }
st=$(sacct -j "${RUN##*-}" -X -n -P -o State,ExitCode 2>/dev/null | head -1); echo "run job state: $st"
[ "$st" = "COMPLETED|0:0" ] || { echo "run ${RUN##*-} is not COMPLETED 0:0"; exit 2; }
scripts/aeroenv.sh python -c "import json,sys; d=json.load(open('logs/sonata_style0/t7/means_style0.json')); sys.exit(0 if d['flex_bem_lc']['complete'] and d['rigid_bem_lc']['complete'] else 1)" || { echo "means_style0.json has no COMPLETE flex_bem_lc / rigid_bem_lc"; exit 2; }
scripts/aeroenv.sh python -u tools/l5tw_t86_zhou_bands.py carrier --run-out "$WORK/flex_bem_lc/run.out" --means38 logs/sonata_style0/t7/means_style0.json --out $O/carrier.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
[ "$rc" -eq 0 ] || { echo "G-R failed (rc $rc): the replay is not run"; exit "$rc"; }
scripts/aeroenv.sh python -u tools/l5tw_t86_zhou_bands.py run --run "$RUN" --carrier $O/carrier.json --snap-src "$SNAP/src" --out $O/bands.json 2>&1 | grep -v -i "$FILT"
rc=${PIPESTATUS[0]}
echo "bands rc $rc end $(date -Is)"
exit "$rc"
