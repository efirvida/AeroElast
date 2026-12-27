#!/bin/bash
# DRY VALIDATION (T135 reading chain): the rigid twin of the COMMITTED case cases/l5_twoway_rated/t135_box_n20/fluid.yaml (not a run: no T135 run is opened), frozen T135 snapshot,
# with the participant's INFO log on, so that its own `box_skin` construction lines on the corrected mesher exist for tools/l5tw_t135_read.py box_gate.
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
SNAP=$SCRATCH/tmp/l5_t135/snap; C=logs/l5_twoway/t135/read_chain_check/boxcase
export PYTHONPATH=$SNAP/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TMPDIR=$SCRATCH/tmp/l5_t135/job-${SLURM_JOB_ID:-login$$}
mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
echo "start $(date -Is) env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u -c "
import logging, sys
logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s', stream=sys.stdout)
sys.path.insert(0, 'tools')
import l5tw_t128_read as R
sys.exit(R.main(['rigid', '--yaml', 'cases/l5_twoway_rated/t135_box_n20/fluid.yaml', '--src-root', '$SNAP/src', '--out', '$C/rigid_n20.json']))
" > $C/rigid_n20.log 2>&1
rc=$?; echo "end $(date -Is) rc $rc"; exit $rc
