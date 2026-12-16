#!/bin/bash
# L5 T61 long-run read, the parts the T51 pipeline (l5_t61_read.sbatch) does not do.  STEP=longread: tools/l5tw_t61_longread.py (T53 reads on the T61 mean field, the participant's ring / box_skin reads, fallback counter,
# the 0.95 R twist under each read against OpenFAST).  STEP=nodal: tools/l5tw_t63_torque.py + tools/l5tw_t63_rigid.py (D1-D3 in the nodal definition at deformed positions, INFORMATION; the tools are not edited).
# Every python imports aeroelast from the RUN's snapshot (PYTHONPATH) and prints aeroelast.__file__; the working tree may carry another writer's uncommitted src edits.
# usage (repo root): sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t61_longread --export=ALL,STEP=longread scripts/slurm/l5_t61_longread.sbatch      (and STEP=nodal, --job-name=t61_nodal)
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t61/long/%x-%j.out
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${STEP:?longread | nodal}"
: "${SNAP:=$SCRATCH/tmp/l5_t61long/snap}" "${RUN:=$SCRATCH/l5_twoway/t61/n20_sv_tight60_box_kgu_false-11789299}" "${OFF:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}"
export PYTHONPATH=$SNAP/src TMPDIR=$SCRATCH/tmp/l5_t61long/read-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
F='openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
OUT=logs/l5_twoway/t61/long
echo "job ${SLURM_JOB_ID:-login} STEP=$STEP start $(date -Is) snapshot=$SNAP run=$RUN"
case "$STEP" in
  longread)
    scripts/aeroenv.sh python -u tools/l5tw_t61_longread.py --snap "$SNAP" --run "$RUN" --means $OUT/means.npz --out-dir $OUT 2>&1 | grep -v -i "$F"; echo "python exit ${PIPESTATUS[0]}" ;;
  nodal)
    scripts/aeroenv.sh python -c "import aeroelast; print('IMPORT PROOF aeroelast', aeroelast.__file__)" 2>&1 | grep 'IMPORT PROOF'
    scripts/aeroenv.sh python -u tools/l5tw_t63_torque.py --off "$OFF" --on "$RUN" --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --out $OUT/nodal/torque.json 2>&1 | grep -v -i "$F" | tail -n 12; echo "torque exit ${PIPESTATUS[0]}"
    scripts/aeroenv.sh python -u tools/l5tw_t63_rigid.py --run "$RUN" --off-report logs/l5_twoway/t51/report.json --on-report $OUT/report.json --refs logs/l5_twoway/t44/dt_refs5.json \
      --torque-json $OUT/nodal/torque.json --out $OUT/nodal/rigid.json 2>&1 | grep -v -i "$F"; echo "rigid exit ${PIPESTATUS[0]}" ;;
  *) echo "unknown STEP=$STEP"; exit 2 ;;
esac
echo "end $(date -Is)"
