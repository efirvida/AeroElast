#!/bin/bash
#SBATCH --export=ALL
#SBATCH --ntasks=4
#SBATCH --output=logs/ladder/case3/slurm-%x-%j.out
# FSI analytic ladder, case 3 (odd/tasks/fsi-analytic-ladder.md T4): two preCICE processes, the PRODUCTION rotor solid
# (aeroelast, LinearDynamicFSIRotor, omega = 0) on the box wing <-> the production BEM-FSI participant with the synthetic strip law
# (tools/ladder_case3_fluid.py).  One operating point per job.
# usage (repo root; mkdir -p logs/ladder/case3 first):
#   sbatch --partition=sequana_cpu_dev --time=00:20:00 --job-name=c3_<tag> \
#     --export=ALL,TAG=<tag>,RATIO=<q/q_ref>,AC=<0.25|0.75>,EXTRA="<setup flags: --one-way | --weights equal | --wall-flow>" \
#     scripts/slurm/ladder_case3_run.sbatch
# Output: $SCRATCH/ladder/case3/<tag>-<jobid>/ (case.json, static.json, result.json, solid.log, fluid.log, bem_fsi_results/) and the
# small files copied to logs/ladder/case3/<tag>-<jobid>/.  The code is the installed aeroelast (the main tree's editable install);
# its path is printed below.  TMPDIR is under $SCRATCH/tmp (a login-shell TMPDIR disappears mid-job).
set -uo pipefail
: "${TAG:?set TAG}" "${RATIO:?set RATIO}" "${AC:?set AC (0.25 e>0, 0.75 e<0)}"
: "${EXTRA:=}" "${MAXT:=12}" "${DT:=0.05}" "${MESH:=160 8}" "${STRIPS:=20}" "${ZETA:=0.7}" "${RAMP:=0}" "${DUMP:=40}"
REPO=$PWD
export TMPDIR=$SCRATCH/tmp/ladder_case3/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR"
RUN=$SCRATCH/ladder/case3/${TAG}-${SLURM_JOB_ID:-login$$}
KEEP=$REPO/logs/ladder/case3/${TAG}-${SLURM_JOB_ID:-login$$}
mkdir -p "$RUN" "$KEEP"
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_btl_openib_allow_ib=0
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RUST_LOG=${RUST_LOG:-info}
export PETSC_OPTIONS="-pc_factor_mat_solver_type mumps"
ulimit -n 65535 >/dev/null 2>&1 || true
export PYTHONPATH=$REPO
echo "job ${SLURM_JOB_ID:-login} tag=$TAG ratio=$RATIO ac=$AC extra=[$EXTRA] mesh=[$MESH] strips=$STRIPS maxt=$MAXT dt=$DT zeta=$ZETA ramp=$RAMP run=$RUN start $(date -Is)"
"$REPO/scripts/aeroenv.sh" python -c "import aeroelast, _aeroelast; print('aeroelast from', aeroelast.__file__, '| _aeroelast', _aeroelast.__file__, '| stepper-mass fix', hasattr(_aeroelast, 'run_newmark_reduced_response'))" 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|^---\|^$"
"$REPO/scripts/aeroenv.sh" python "$REPO/tools/ladder_case3_run.py" setup --out "$RUN" --tag "$TAG" --ratio "$RATIO" --ac "$AC" \
    --mesh $MESH --strips "$STRIPS" --max-time "$MAXT" --dt "$DT" --zeta "$ZETA" --ramp "$RAMP" --dump-every "$DUMP" $EXTRA 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|^---\|^$"
[ -f "$RUN/case.json" ] || { echo "setup failed"; exit 3; }
cd "$RUN"
# Solid is the preCICE acceptor: start it first, then the connector (same launch as scripts/slurm/l5_t5f_run.sbatch).
"$REPO/scripts/aeroenv.sh" python "$REPO/tools/ladder_case3_solid.py" solid.yaml --workdir "$RUN" > solid.log 2>&1 &
SOLID_PID=$!
sleep 5
"$REPO/scripts/aeroenv.sh" python "$REPO/tools/ladder_case3_fluid.py" fluid.yaml --workdir "$RUN" > fluid.log 2>&1 &
FLUID_PID=$!
wait "$FLUID_PID"; FLUID_RC=$?
wait "$SOLID_PID"; SOLID_RC=$?
echo "fluid exit $FLUID_RC, solid exit $SOLID_RC, end $(date -Is)"
grep -c "coupling iter" fluid.log | sed 's/^/fluid coupling iterations logged: /'
"$REPO/scripts/aeroenv.sh" python "$REPO/tools/ladder_case3_run.py" analyse "$RUN" 2>&1 | grep -v -i "openib\|mlx5\|cables\|subnet\|Local \|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|^---\|^$"
cp -f case.json static.json result.json fluid.yaml solid.yaml precice-config.xml "$KEEP"/ 2>/dev/null
tail -n 40 solid.log | cut -c1-300 > "$KEEP/solid.log.tail"; tail -n 40 fluid.log | cut -c1-300 > "$KEEP/fluid.log.tail"
cp -f precice-Solid-watchpoint-tip.log "$KEEP"/ 2>/dev/null
[ "$FLUID_RC" -eq 0 ] && [ "$SOLID_RC" -eq 0 ]
