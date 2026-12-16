#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=8
#SBATCH --time=00:19:00
#SBATCH --output=logs/l5_twoway/t52/t52-%x-%j.out
# L5 T52 follow-up, group 1 (README 4.1): BeamDyn static case tests under the AeroDyn mean loads of the DT 0.00125 OpenFAST run (tools/l5tw_t52_static.py).
# usage (repo root): group1: sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t52_g1 scripts/slurm/l5_t52_static.sbatch
# group3 (README 4.7): ... --export=ALL,GROUP=group3,OFRUN=<DT 0.00125 run.out>,OFR0=$SCRATCH/l5_twoway/t52/of_g2/R0/flex/run.out,MEANS=logs/l5_twoway/t51/means.npz,CTABLE=logs/l5_twoway/t51/table.json,OUT=logs/l5_twoway/t52/static_group3.json
# group2 (README 4.2 / 4.4): sbatch ... --export=ALL,GROUP=group2,OFRUN=$SCRATCH/l5_twoway/t52/of_g2/R0/flex/run.out,OFRUN1=$SCRATCH/l5_twoway/t52/of_g2/R1/flex/run.out,OUT=logs/l5_twoway/t52/static_group2.json
set -u
cd /scratch/leahk/eduardo.donestevez/fem-shell
: "${RUN:=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724}" "${SNAP:=$SCRATCH/tmp/l5_t51/snap}" "${EXTRA:=}"
: "${OFRUN1:=}" "${OFRUN:=$SCRATCH/l5_twoway/t52/of_dt00125/flex/run.out}" "${OUT:=logs/l5_twoway/t52/static_group1.json}" "${GROUP:=group1}"
export TMPDIR=$SCRATCH/tmp/l5_t52/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
if ! ls "$SNAP"/src/_aeroelast/*.so >/dev/null 2>&1 && [ -d "$SNAP/src/_aeroelast" ]; then
  echo "snapshot $SNAP carries the tracked _aeroelast shim without its .so: it would shadow the venv package"; exit 2
fi
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH=$SNAP/src:$PWD
L=logs/l5_twoway/t52
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active'
echo "job ${SLURM_JOB_ID:-login} $GROUP of $RUN, snapshot $SNAP start $(date -Is); README md5: $(md5sum $L/README.md)"
scripts/aeroenv.sh python -u tools/l5tw_t52_static.py $GROUP --run-case-solid "$RUN/case/solid.yaml" --of-run "$OFRUN" --cross $L/cross_t51.json \
  --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work "$SCRATCH/l5_twoway/t52/bd-$GROUP-${SLURM_JOB_ID:-login$$}" --out "$OUT" ${OFRUN1:+--of-run1 $OFRUN1} ${MEANS:+--means $MEANS} ${CTABLE:+--coupled-table $CTABLE} ${OFR0:+--of-r0 $OFR0} $EXTRA 2>&1 \
  | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT"
echo "python exit ${PIPESTATUS[0]}"
echo "end $(date -Is)"
