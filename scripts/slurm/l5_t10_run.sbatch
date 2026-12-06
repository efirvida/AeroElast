#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=16
#SBATCH --output=logs/l5_twoway/t10/t10-%x-%j.out
# L5 two-way T10 (odd/tasks/l5-two-way.md S8.2 S2, user L14 item 2): CalculiX linear / NLGEOM on OUR shell model of the rotating IEA-15 blade vs BeamDyn;
# tools/l5tw_t10_run.py (cases) or tools/l5tw_t10_probe.py (why NLGEOM does not converge).  Frozen source: git archive HEAD src/aeroelast (no _aeroelast shim).
# usage (repo root, after `mkdir -p logs/l5_twoway/t10/run`):
#   sbatch --partition=<p> --time=<t> --job-name=l5t10N8 --export=ALL,N=8,MODE=run,EXTRA="--groups study main --proxy" scripts/slurm/l5_t10_run.sbatch
#   sbatch ... --export=ALL,N=8,MODE=probe scripts/slurm/l5_t10_run.sbatch        (decks of the N8 run must exist: the probe job writes them first)
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${N:?}"; : "${MODE:?}"
SNAP=${SNAP:-$SCRATCH/tmp/l5_t10/snapshot/b0ce3533}
export TMPDIR=$SCRATCH/tmp/l5_t10/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if [ ! -d "$SNAP/src/aeroelast" ] || [ -d "$SNAP/src/_aeroelast" ]; then echo "bad snapshot $SNAP (needs src/aeroelast, no src/_aeroelast shim)"; exit 2; fi
export PYTHONPATH=$SNAP/src:$PWD
export V2_BLADE_MESHER=gmsh
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export CCX_BIN=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8 CCX_BIN_NL=/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso
out=logs/l5_twoway/t10/run
W=$SCRATCH/tmp/l5_t10/work_N${N}_${SLURM_JOB_ID:-login$$}
mkdir -p "$out" "$W"
filter() { grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active"; }
echo "job ${SLURM_JOB_ID:-login} N=$N mode=$MODE snapshot $SNAP work $W extra=[${EXTRA:-}] start $(date -Is)"
scripts/aeroenv.sh python -c "import aeroelast; print('aeroelast from', aeroelast.__file__)"
case $MODE in
  run)
    scripts/aeroenv.sh python -u tools/l5tw_t10_run.py "$N" "$out/t10_N${N}${TAG:-}.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat \
      --workdir "$W" --parallel ${PAR:-4} --threads ${THR:-4} ${EXTRA:-} 2>&1 | filter > "$out/t10_N${N}${TAG:-}.log" ;;
  probe)
    scripts/aeroenv.sh python -u tools/l5tw_t10_run.py "$N" "$W/deck_only.json" --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat \
      --workdir "$W" --groups study main --deck-only 2>&1 | filter > "$out/t10_N${N}_probe_decks.log"
    scripts/aeroenv.sh python -u tools/l5tw_t10_probe.py "$W" "$out/t10_N${N}_probe.json" --timeout ${PTO:-240} --parallel ${PAR:-4} --threads ${THR:-4} 2>&1 | filter > "$out/t10_N${N}_probe.log" ;;
  *) echo "unknown MODE"; exit 2 ;;
esac
tail -n 40 "$out"/t10_N${N}${TAG:-}*.log
echo "end $(date -Is)"
