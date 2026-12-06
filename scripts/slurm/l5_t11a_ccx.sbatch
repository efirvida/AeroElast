#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t11a/t11a-%x-%j.out
# L5 two-way T11a (odd/tasks/l5-two-way.md S8 S2): the T10 uniform-thickness isotropic proxy ROTATING in CalculiX (CENTRIF 7.56 rpm; linear perturbation + NLGEOM), N8;
# tools/l5tw_t11a_ccx.py regenerates the T10 decks (checked against the T10 parked deck).  Frozen source: git archive HEAD src/aeroelast (no _aeroelast shim).
# T10 saw OOM when 4 parallel ccx pardiso (~8-9 GB each) landed on 2 CPUs of the batch node; here one NLGEOM case runs at a time (the two linear cases are serial SPOOLES, ~2 GB),
# so the batch node needs >= 3 CPUs (7.8 GB each, the first attempt 11773838 stopped on a 3-CPU batch node with the earlier < 4 guard) and the job stops early otherwise.
# usage (repo root, after `mkdir -p logs/l5_twoway/t11a/run`):
#   sbatch --partition=sequana_cpu --time=01:30:00 --job-name=t11accx scripts/slurm/l5_t11a_ccx.sbatch
#   T11b (N20 parked): --export=ALL,N=20,OUT=logs/l5_twoway/t11a/N20,MINCPU=6,EXTRA="--cases uni_parked_lin_a uni_parked_nl_a --lams 0.1 0.5 1"
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${N:-8}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t11a/snapshot/aeroelast_6a5a00e7}
export TMPDIR=$SCRATCH/tmp/l5_t11a/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if [ ! -d "$SNAP/src/aeroelast" ] || [ -d "$SNAP/src/_aeroelast" ]; then echo "bad snapshot $SNAP (needs src/aeroelast, no src/_aeroelast shim)"; exit 2; fi
NP=$(nproc)
if [ "$NP" -lt "${MINCPU:-3}" ]; then echo "batch node has only $NP CPUs (nodes=${SLURM_JOB_NUM_NODES:-?}): ccx pardiso would be OOM-killed, stopping"; exit 3; fi
THR=$NP; [ "$THR" -gt 8 ] && THR=8
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export CCX_BIN=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8 CCX_BIN_NL=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso
out=${OUT:-logs/l5_twoway/t11a/run}
YOUNG=${YOUNGJSON:-logs/l5_twoway/t10/run/t10_N8.json}                     # the proxy modulus: N8 calibration, the same E at every N (T11b)
T10ARG=""; [ -f "logs/l5_twoway/t10/run/t10_N${N}.json" ] && T10ARG="--t10-json logs/l5_twoway/t10/run/t10_N${N}.json"
W=$SCRATCH/tmp/l5_t11a/work_N${N}_${SLURM_JOB_ID:-login$$}
mkdir -p "$out" "$W"
echo "job ${SLURM_JOB_ID:-login} N=$N snapshot $SNAP work $W nodes=${SLURM_JOB_NUM_NODES:-?} nproc=$NP threads=$THR start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
scripts/aeroenv.sh python -u tools/l5tw_t11a_ccx.py "$N" "$out/t11a_ccx_N${N}${TAG:-}.json" $T10ARG --young-json "$YOUNG" --workdir "$W" --threads "$THR" ${EXTRA:-} 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  > "$out/t11a_ccx_N${N}${TAG:-}.log"
tail -n 40 "$out/t11a_ccx_N${N}${TAG:-}.log"
echo "end $(date -Is)"
