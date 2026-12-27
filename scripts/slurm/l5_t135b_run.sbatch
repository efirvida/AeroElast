#!/bin/bash
# L5 T135b (odd/tasks/l5-two-way.md T135, L310; pre-set logs/l5_twoway/t135/t135b/README.md): OpenFAST fixed-geometry twins, FIXED-FIELD ESTIMATE. No coupled run.
# One task per (tag, case) of CASES; decks by `tools/l5tw_t135b_hybrid.py decks` on the login node first. Environment as scripts/slurm/l5_t132_run.sbatch (STEPS=of).
# sbatch --ntasks=8 --job-name=t135b_of  --export=ALL,CASES="H06 H07 H08 I07" scripts/slurm/l5_t135b_run.sbatch
# sbatch --ntasks=4 --job-name=t135b_of2 --export=ALL,CASES="H07s I07s" scripts/slurm/l5_t135b_run.sbatch
#SBATCH --export=ALL
#SBATCH --partition=sequana_cpu_dev
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t135/t135b/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${CASES:?twin names}" "${SNAP:=$SCRATCH/tmp/l5_t126/snap}" "${TAGS:=n20 n30}" "${SLURM_JOB_ID:=login$$}"
B=logs/l5_twoway/t135/t135b
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$SCRATCH/tmp/l5_t135b/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t135b"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|WARNING: There\|^\s*$'
echo "job $SLURM_JOB_ID T135b TAGS=$TAGS CASES=$CASES start $(date -Is) node $(hostname) snapshot $(cat "$SNAP/COMMIT")"
( cd logs/l5_twoway/t93 && sha256sum --quiet -c rule.sha256 ) || { echo "RULE.md of T93 does not match rule.sha256: refusing to run"; exit 4; }
( cd "$SNAP" && sha256sum --quiet -c SHA256 ) || { echo "snapshot files differ from its SHA256 list"; exit 2; }
( cd $B && tail -n +2 preset_sha256.txt | sha256sum --quiet -c ) || { echo "the pre-set differs from preset_sha256.txt: refusing to run"; exit 4; }
echo "pre-set: $(head -1 $B/preset_sha256.txt)"
sha256sum tools/l5tw_t135b_hybrid.py tools/l5tw_t132_d3.py $B/README.md "$0" | cut -c1-110
PY="scripts/aeroenv.sh python"
$PY -c "import sys, aeroelast, _aeroelast; print('IMPORT PROOF', aeroelast.__file__, _aeroelast.__file__); sys.exit(0 if all(m.__file__.startswith('$SNAP/src') for m in (aeroelast, _aeroelast)) else 5)" 2>&1 | grep 'IMPORT PROOF'
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "aeroelast is not imported from the snapshot"; exit 5; }
rc=0; pids=(); names=()
for t in $TAGS; do for c in $CASES; do
  ( export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; t0=$(date +%s); $PY -u tools/l5tw_t135b_hybrid.py of --tag "$t" "$c" 2>&1 | grep -v -i "$FILT"; r=${PIPESTATUS[0]}; echo "$t $c wall $(( $(date +%s) - t0 )) s"; exit "$r" ) & pids+=($!); names+=("of $t $c")
done; done
for i in "${!pids[@]}"; do wait "${pids[$i]}"; r=$?; echo "${names[$i]}: rc $r at $(date -Is)"; [ $r -eq 0 ] || rc=1; done
find "$SCRATCH/l5_twoway/t135b" \( -name '*.chkp' -o -name '*.outb' \) -delete
rm -rf "$TMPDIR"
echo "end $(date -Is) rc $rc"; exit $rc
