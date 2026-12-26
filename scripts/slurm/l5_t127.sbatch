#!/bin/bash
# L5 T127 (odd/tasks/l5-two-way.md T127, L281; pre-set logs/l5_twoway/t127/README.md): M1, the BEM suite (set A) and the consumers outside it (set B) on ONE frozen tree.
#   sbatch --job-name=t127_head --export=ALL,SIDE=head scripts/slurm/l5_t127.sbatch      (SIDE=after likewise)
# $SCRATCH/tmp/l5_t127/<SIDE>: head = git archive of 0c821d7f; after = the same archive + the working tree's changed files.  Both have logs/ linked to the repository's.
# Exit code 0 means every file ran to its junit file, NOT that the tests pass (tools/l5tw_t127.py compare reads them).
#SBATCH --partition=sequana_cpu_dev
#SBATCH --ntasks=20
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/scratch/leahk/eduardo.donestevez/fem-shell/logs/l5_twoway/t127/job-%x-%j.out
set -uo pipefail
: "${SIDE:?SIDE = head | after}"
OUT=/scratch/leahk/eduardo.donestevez/fem-shell/logs/l5_twoway/t127
TREE=$SCRATCH/tmp/l5_t127/$SIDE
cd "$TREE" || exit 2
export TMPDIR=$SCRATCH/tmp/l5_t127/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR/pp"
ln -s "$TREE/src/aeroelast" "$TMPDIR/pp/aeroelast"
export VENV_DIR=/scratch/leahk/eduardo.donestevez/venv PYTHONPATH=$TMPDIR/pp PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "job $SLURM_JOB_ID T127 SIDE=$SIDE start $(date -Is) node $(hostname) tree $TREE src digest $(cd "$TREE" && find src/aeroelast tests -name '*.py' | sort | xargs -d '\n' sha256sum | sha256sum | cut -c1-16)"
scripts/aeroenv.sh python -c "import aeroelast, _aeroelast; print('aeroelast', aeroelast.__file__); print('_aeroelast', _aeroelast.__file__)" | tee "$TMPDIR/imp" ; grep -q "aeroelast $TMPDIR/pp\|aeroelast $TREE" "$TMPDIR/imp" || { echo "the import is not the frozen tree's"; exit 3; }
run() { local s=$1 f=$2 n; n=${s}_$(basename "$f" .py); [ -s "$OUT/xml_$SIDE/$n.xml" ] && return
  scripts/aeroenv.sh python -m pytest "$f" -q -p no:cacheprovider -o junit_logging=all -o junit_family=xunit1 --basetemp="$TMPDIR/bt_$n" --junitxml="$OUT/xml_$SIDE/$n.xml" > "$OUT/xml_$SIDE/$n.log" 2>&1
  echo "$n rc $? $(date -Is): $(tail -n 1 "$OUT/xml_$SIDE/$n.log")"; }
mkdir -p "$OUT/xml_$SIDE"
# one process per test file (a finished file is skipped, so a job that hits the time limit is resubmitted for the rest)
for f in $(find tests/validation/bem tests/bem -name 'test_*.py' | sort); do echo "A $f"; done > "$TMPDIR/list"
for f in tests/validation/rotor/test_bem_*.py tests/software/test_ring_rotation_tilt.py tests/software/test_ring_skin_weights.py tests/software/test_fsi_output_switch.py tests/validation/fsi_analytic/test_case3_*.py \
  tests/test_deformed_presweep_default.py tests/validation/blade/test_blade_twist_anchor_beam.py tests/validation/blade/test_blade_deloading_vs_reference.py; do echo "B $f"; done >> "$TMPDIR/list"
export -f run; export OUT SIDE TMPDIR
xargs -P "${SLURM_NTASKS:-16}" -L 1 bash -c 'run "$@"' _ < "$TMPDIR/list"
N=$(wc -l < "$TMPDIR/list"); M=$(ls "$OUT/xml_$SIDE"/*.xml | wc -l)
echo "end $(date -Is): $M of $N files have a junit file"
[ "$M" -eq "$N" ]
