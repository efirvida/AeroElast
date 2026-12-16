#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 H-E1a: the T5f cross-application (shell + BeamDyn SONATA, our loads and AeroDyn loads) on the T51 run, the AeroDyn loads of the OpenFAST DT 0.00125 run re-run with Mm (`l5_t52_openfast.sbatch`).
# STEP=cross  tools/l5tw_t5f_cross.py  (unchanged tool)      -> logs/l5_twoway/t52/cross_t51${TAG}.json
# STEP=decomp tools/l5tw_t52_decomp.py (needs cross_t51.json) -> logs/l5_twoway/t52/decomp${TAG}.{json,md}
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t52_cross --export=ALL,STEP=cross scripts/slurm/l5_t52_cross.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:?set STEP=cross|decomp}"
: "${RUN:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}" "${SNAP:=$SCRATCH/tmp/l5_t51/snap}"
: "${OFRUN:=$SCRATCH/l5_twoway/t52/of_dt00125/flex/run.out}" "${TAG:=}"   # TAG=_dt001 with OFRUN=$SCRATCH/l5_twoway/t5d/of_flex/run.out: the secondary (DT 0.01 loads)
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
L=logs/l5_twoway/t52
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP of $RUN, snapshot $SNAP ($(head -c 160 "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "README (pre-run text) md5: $(md5sum $L/README.md)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
case "$STEP" in
  cross)
    export PYTHONPATH=$SNAP/src:$PWD
    scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means logs/l5_twoway/t51/means.npz --of-run "$OFRUN" \
      --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t52/bd-${SLURM_JOB_ID:-login$$}" --run-case-solid "$RUN/case/solid.yaml" --out $L/cross_t51${TAG}.json 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  decomp)
    export PYTHONPATH=$SNAP/src:$PWD
    scripts/aeroenv.sh python -u tools/l5tw_t52_decomp.py --cross $L/cross_t51${TAG}.json --coupled-table logs/l5_twoway/t51/table.json --refs logs/l5_twoway/t44/dt_refs5.json \
      --of-run "$OFRUN" --stored-cross logs/l5_twoway/t24/tight60_false_cross.json --stored-of-run $W/t5d/of_flex/run.out --out $L/decomp${TAG} 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  *) echo "unknown STEP=$STEP"; exit 2 ;;
esac
echo "end $(date -Is)"
