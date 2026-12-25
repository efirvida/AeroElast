#!/bin/bash
# L5 T126 Unit 1 (tools/l5tw_t126_check.py): the library's flat-cut read against T125's, and the production participants' cut heights and fallback strips.  Evidence only: no solve, no coupled run.
#   sbatch scripts/slurm/l5_t126_check.sbatch
#SBATCH --partition=sequana_cpu_dev
#SBATCH --ntasks=8
#SBATCH --time=00:20:00
#SBATCH --job-name=t126_check
#SBATCH --output=logs/l5_twoway/t126/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
O=logs/l5_twoway/t126
export TMPDIR=$SCRATCH/tmp/l5_t126/job-$SLURM_JOB_ID; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO V2_BLADE_CHORD_DIVISIONS
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "job $SLURM_JOB_ID T126 check start $(date -Is) node $(hostname); src digest $(find src/aeroelast -name '*.py' | sort | xargs sha256sum | sha256sum | cut -c1-64); tool $(sha256sum < tools/l5tw_t126_check.py | cut -c1-16)"
run() { local tag=$1; shift; scripts/aeroenv.sh env PYTHONPATH="$PWD" python -u tools/l5tw_t126_check.py "$@" --out "$TMPDIR/$tag.json" > "$TMPDIR/$tag.out" 2>&1; echo $? > "$TMPDIR/$tag.rc"; }
run a --part a &
for w in t125_n20 cut_n20 cut_n30; do run "$w" --part b --which "$w" & done
wait
{ for t in a t125_n20 cut_n20 cut_n30; do echo "== $t rc $(cat "$TMPDIR/$t.rc")"; grep '^\[\|Error\|Traceback' "$TMPDIR/$t.out" | cut -c1-1500; done
  scripts/aeroenv.sh python tools/l5tw_t126_check.py --merge "$TMPDIR"/{a,t125_n20,cut_n20,cut_n30}.json --out $O/check_t125_equality.json 2>&1 | grep 'MERGED\|Error'; } | tee $O/check_t125_equality.out
echo "end $(date -Is)"
grep -q MERGED $O/check_t125_equality.out
