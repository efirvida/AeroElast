#!/bin/bash
# L5 T61 (S5 S11): the PRESERVE differential (HEAD copy vs working tree, SHA-256 of the participant records, key absent / ring) and the focused tests of T61.
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t61_checks --export=ALL,HEADCOPY=<dir with src/ of git archive HEAD + the _aeroelast .so> scripts/slurm/l5_t61_checks.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/l5_twoway/t61/checks-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${HEADCOPY:?set HEADCOPY}"
export TMPDIR=$SCRATCH/tmp/l5_t61/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} start $(date -Is); HEAD $(git rev-parse HEAD); changed src paths: $(git status --short -- src | wc -l)"
echo "== PRESERVE: HEAD copy $HEADCOPY"
PYTHONPATH=$HEADCOPY/src scripts/aeroenv.sh python -u tools/l5tw_t61_preserve.py --out logs/l5_twoway/t61/preserve_head.json 2>&1 | grep -v -i "$FILT"
PYTHONPATH=$PWD/src scripts/aeroenv.sh python -u tools/l5tw_t61_preserve.py --out logs/l5_twoway/t61/preserve_tree.json 2>&1 | grep -v -i "$FILT"
python3 tools/l5tw_t61_preserve.py --compare logs/l5_twoway/t61/preserve_head.json logs/l5_twoway/t61/preserve_tree.json; echo "compare exit $?"
echo "== tests"
scripts/aeroenv.sh python -m pytest tests/validation/bem/test_twist_estimator_box_skin.py tools/tests/test_l5tw_t61_health.py tools/tests/test_l5tw_t61_onepass.py -q -p no:cacheprovider 2>&1 | grep -E "passed|failed|^FAILED|^ERROR"
echo "end $(date -Is)"
