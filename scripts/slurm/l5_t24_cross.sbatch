#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t24/t24-%x-%j.out
# L5 T24 (odd/tasks/l5-two-way.md T24, S5 S9, L66): the K_G-reference-coordinates twin 11779467 read exactly as T23 read 11778983.
# One script, one STEP per job (each < 19 min, sequana_cpu_dev):
#   STEP=core    tools/l5tw_t5f_core.py <run> n20_means.npz            (snapshots 54/56/58/60 s, last whole revolution)
#   STEP=cross   tools/l5tw_t5f_cross.py on the run's own shell mesh   (copy of l5_t23_cross.sbatch, T24 paths; needs n20_means.npz)
#   STEP=spread  logs/l5_twoway/t23/sampling_spread.py <run> logs/l5_twoway/t24/sampling_spread.json   (needs nothing but the run)
#   STEP=report  tools/l5tw_t5f_report.py with the T23 rigid twin (BEM-only, independent of K_G) and the cross json
# usage (repo root): sbatch --partition=sequana_cpu_dev --job-name=t24_core --export=ALL,STEP=core scripts/slurm/l5_t24_cross.sbatch   [RUN=<run dir> SNAP=<snapshot>]
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${STEP:?set STEP=core|cross|spread|report}"
: "${RUN:=$SCRATCH/l5_twoway/t24/n20_sv_kgu0-11779467}" "${SNAP:=$SCRATCH/tmp/l5_t22/snap}"
export TMPDIR=$SCRATCH/tmp/l5_t24/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
W=$SCRATCH/l5_twoway
L=logs/l5_twoway/t24
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP of $RUN, snapshot $SNAP ($(head -c 120 "$SNAP/COMMIT" 2>/dev/null || echo no COMMIT file)) start $(date -Is)"
echo "env overrides that reach the mesher: [$(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ')]"
case "$STEP" in
  core)
    scripts/aeroenv.sh python -u tools/l5tw_t5f_core.py "$RUN" $L/n20_means.npz 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  cross)
    export PYTHONPATH=$SNAP/src:$PWD
    scripts/aeroenv.sh python -u tools/l5tw_t5f_cross.py --means $L/n20_means.npz --of-run "$W/t5d/of_flex/run.out" \
      --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$W/t24/bd-${SLURM_JOB_ID:-login$$}" --run-case-solid "$RUN/case/solid.yaml" --out $L/cross_n20.json 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  spread)
    scripts/aeroenv.sh python -u logs/l5_twoway/t23/sampling_spread.py "$RUN" $L/sampling_spread.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  report)
    scripts/aeroenv.sh python -u tools/l5tw_t5f_report.py --out $L/report --run n20="$RUN" --means n20=$L/n20_means.npz \
      --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --cross $L/cross_n20.json 2>&1 | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" ;;
  *) echo "unknown STEP=$STEP"; exit 2 ;;
esac
echo "end $(date -Is)"
