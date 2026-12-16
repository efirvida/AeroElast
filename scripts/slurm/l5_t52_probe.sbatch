#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 H-E1b: tip probes, rated-load split and the sign-convention 2 x 2 (tools/l5tw_t52_probe.py), N20 run-case mesh of the T51 run, coned shell vs BeamDyn (SONATA and stock deck).
# Needs a cross json of the T51 run for the consistency gate (CROSS=..., default cross_t51.json; the shell total does not depend on the OpenFAST run) and the OpenFAST run with Mm (OFRUN).  usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t52_probe scripts/slurm/l5_t52_probe.sbatch
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}" "${SNAP:=$SCRATCH/tmp/l5_t51/snap}"
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
L=logs/l5_twoway/t52
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} of $RUN, snapshot $SNAP ($(head -c 160 "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "README (pre-run text) md5: $(md5sum $L/README.md)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
scripts/aeroenv.sh python -u tools/l5tw_t52_probe.py --run-case-solid "$RUN/case/solid.yaml" --means logs/l5_twoway/t51/means.npz --l106-loads logs/l3v2/p7k66/loads_pm4.npz \
  --cross ${CROSS:-$L/cross_t51.json} --of-run "${OFRUN:-$SCRATCH/l5_twoway/t52/of_dt00125/flex/run.out}" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$SCRATCH/l5_twoway/t52/bd-probe-${SLURM_JOB_ID:-login$$}" --out $L/probe.json 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "python exit ${PIPESTATUS[0]}"
echo "end $(date -Is)"
