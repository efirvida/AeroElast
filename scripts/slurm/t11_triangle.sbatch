#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --output=logs/l5_twoway/t11a_triangle/%x-%j.out
# Repeat of T11a / T11b with the nonlinear triangle before and after its correction (private builds of the extension, everything else equal).
# isotropic proxy, N8: linear, TL march to lambda 1, rotating; tools/l5tw_t11a_ours.py.  Frozen source: git archive HEAD src/aeroelast (no _aeroelast shim: the venv extension is used).
# usage (repo root, after `mkdir -p logs/l5_twoway/t11a/run`):
#   T11b (N20 / N15, parked, vs the ccx json of the same mesh): --export=ALL,N=20,STATES=parked,OUT=logs/l5_twoway/t11a/N20,TAG=_lam,EXTRA="--lams 0.1 0.5 1 --ccx-json logs/l5_twoway/t11a/N20/t11a_ccx_N20.json --ccx-wait-min 40"
#   sbatch --partition=sequana_cpu --time=02:00:00 --job-name=t11aours --export=ALL,KIND=lam,STATES="parked rot",TAG=_lam scripts/slurm/l5_t11a_ours.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
N=${N:-8}; KIND=${KIND:-lam}; STATES=${STATES:-parked rot}
SNAP=${SNAP:-$SCRATCH/tmp/l5_t11a/snapshot/aeroelast_6a5a00e7}
if [ "$(nproc)" -lt "${MINCPU:-1}" ]; then echo "batch node has only $(nproc) CPUs (nodes=${SLURM_JOB_NUM_NODES:-?}), MINCPU=${MINCPU:-1}: MUMPS would be OOM-killed, stopping"; exit 3; fi
export TMPDIR=$SCRATCH/tmp/l5_t11a/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if [ ! -d "$SNAP/src/aeroelast" ] || [ -d "$SNAP/src/_aeroelast" ]; then echo "bad snapshot $SNAP (needs src/aeroelast, no src/_aeroelast shim)"; exit 2; fi
EXT=${EXT:?folder holding the private _aeroelast}; export PYTHONPATH=$EXT:$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
out=${OUT:-logs/l5_twoway/t11a/run}
YOUNG=${YOUNGJSON:-logs/l5_twoway/t10/run/t10_N8.json}                     # the proxy modulus: N8 calibration, the same E at every N (T11b)
T10ARG=""   # no identity check against the T10 run: today's mesh is not that of December 5 (both cases here share one mesh)
mkdir -p "$out"
echo "job ${SLURM_JOB_ID:-login} N=$N kind=$KIND states=[$STATES] snapshot $SNAP nodes=${SLURM_JOB_NUM_NODES:-?} nproc=$(nproc) extra=[${EXTRA:-}] start $(date -Is)"
scripts/aeroenv.sh python -c 'import aeroelast, _aeroelast; print("aeroelast from", aeroelast.__file__, "extension", _aeroelast.__file__)'
scripts/aeroenv.sh python -u tools/l5tw_t11a_ours.py "$N" "$out/t11a_ours_N${N}${TAG:-}.json" $T10ARG --young-json "$YOUNG" --kind "$KIND" --states $STATES ${EXTRA:-} 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active" \
  > "$out/t11a_ours_N${N}${TAG:-}.log"
tail -n 40 "$out/t11a_ours_N${N}${TAG:-}.log"
echo "end $(date -Is)"
