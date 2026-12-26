#!/bin/bash
# T130 addendum 1, item 4: the committed cmd_shell of tools/l5tw_t130_terms.py for N30 into logs/l5_twoway/t130/addendum1/rerun_n30/ (the equivalent of
# scripts/slurm/l5_t130_read.sbatch STEP=shell TAGS=n30, with the output directory redirected; the stored logs/l5_twoway/t130/n30/ products are not written).
# sbatch --ntasks=4 --job-name=t130a1_shell logs/l5_twoway/t130/addendum1/rerun_n30.sbatch
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:20:00
#SBATCH --output=logs/l5_twoway/t130/addendum1/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:=$SCRATCH/tmp/l5_t126/snap}"
A=logs/l5_twoway/t130/addendum1
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t130/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$A/rerun_n30/n30"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T130 addendum1 shell n30 start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd logs/l5_twoway/t93 && sha256sum --quiet -c rule.sha256 ) || { echo "RULE.md of T93 does not match rule.sha256"; exit 4; }
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
sha256sum tools/l5tw_t130_terms.py tools/l5tw_t80_reverse_swap.py tools/l5tw_t93_swap.py $A/rerun_n30_shell.py "$0" | cut -c1-120
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
$PY -u $A/rerun_n30_shell.py "$SNAP/src" 2>&1 | grep --line-buffered -v -i "$FILT" > $A/rerun_n30/n30/shell.log; rc=${PIPESTATUS[0]}
echo "end $(date -Is) rc $rc"; exit $rc
