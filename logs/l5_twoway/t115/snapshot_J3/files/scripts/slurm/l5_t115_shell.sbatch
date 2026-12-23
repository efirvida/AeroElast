#!/bin/bash
# L5 T115 J3 / J4 (logs/l5_twoway/t115/README.md, hashed BEFORE these jobs): the shell blade under a stored nodal load field with the displacement field STORED and the normwise backward error measured
# (tools/l5tw_t115.py shell -> tools/l5tw_t112.py cmd_shell), one process per entry of JOBS = "<name>:<N>:<op>:<omp threads>:<kind>[:<load field npz>]" (op K = K only, the aero load alone; Keff = K + K_G + K_SP
# with the centrifugal load; kind run | t14; without a load field the stored means of the run of this N).  Tool files are checked against the snapshot named by SNAP; a failed process fails the job.
#   J3 (the six T113 runs again): sbatch --partition=sequana_cpu_bigmem --ntasks=32 --time=02:00:00 --job-name=t115_rerun --export=ALL,SNAP=logs/l5_twoway/t115/snapshot_J3,JOBS="N20_run_K:20:K:4:run N20_run_Keff:20:Keff:4:run N20_t14_K:20:K:4:t14 N20_t14_Keff:20:Keff:4:t14 N30_t14_K:30:K:8:t14 N30_t14_Keff:30:Keff:8:t14" scripts/slurm/l5_t115_shell.sbatch
#   J4 (the finer pair, common load): sbatch --partition=sequana_cpu_bigmem --ntasks=32 --time=04:00:00 --job-name=t115_pair --export=ALL,SNAP=logs/l5_twoway/t115/snapshot_J4,JOBS="N30s_K:30:K:8:t14:logs/l5_twoway/t35/proxy_n30s.npz N30s_Keff:30:Keff:8:t14:logs/l5_twoway/t35/proxy_n30s.npz N40s_K:40:K:8:t14:logs/l5_twoway/t35/proxy_n40s.npz N40s_Keff:40:Keff:8:t14:logs/l5_twoway/t35/proxy_n40s.npz" scripts/slurm/l5_t115_shell.sbatch
#SBATCH --export=ALL
#SBATCH --ntasks=32
#SBATCH --output=logs/l5_twoway/t115/job-%x-%j.out
set -uo pipefail
cd /scratch/leahk/eduardo.donestevez/fem-shell || exit 2
: "${SNAP:?set SNAP to the snapshot directory}"
: "${JOBS:?set JOBS}"
(cd logs/l5_twoway/t115 && sha256sum -c preset_sha256.txt $(ls addendum*_sha256.txt 2>/dev/null)) || { echo "T115 pre-set / addendum do not match their hashes: refusing to run"; exit 3; }
sha256sum -c "$SNAP/tools_sha256.txt" > /dev/null || { echo "T115 tool files do not match the snapshot $SNAP: refusing to run"; exit 3; }
export TMPDIR=$SCRATCH/tmp/t115/job-${SLURM_JOB_ID:-login$$}; mkdir -p "$TMPDIR" "$SCRATCH/l5_twoway/t115" logs/l5_twoway/t115/fields
export IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
unset V2_BLADE_ELEMENT_SIZE V2_BLADE_COLLAPSE_RATIO
export V2_BLADE_MESHER=gmsh PYTHONDONTWRITEBYTECODE=1
FILT='openib\|mlx5\|cables\|subnet\|Local \|^---\|not what you wanted\|ignored for this job\|them)\.\|but there are no active\|OpenFabrics'
echo "job ${SLURM_JOB_ID:-login} T115 shell [$JOBS] start $(date -Is); tree $(git rev-parse --short HEAD 2>/dev/null || echo nogit); snapshot $SNAP; tool sha $(sha256sum tools/l5tw_t115.py | cut -c1-16); means N20 $(sha256sum logs/l5_twoway/t64/long/means.npz | cut -c1-16) N30 $(sha256sum logs/l5_twoway/t69/long/means.npz | cut -c1-16)"
n_jobs=0
for j in $JOBS; do
  IFS=: read -r name N op omp kind means <<< "$j"
  n_jobs=$((n_jobs+1))
  (
    export V2_BLADE_CHORD_DIVISIONS=$N
    echo "[$name] env: $(env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)' | tr '\n' ' ') load field: ${means:-the stored means of the run}"
    margs=(); [ -n "${means:-}" ] && margs=(--means "$means")
    scripts/aeroenv.sh env PYTHONPATH="$PWD" OMP_NUM_THREADS=$omp OPENBLAS_NUM_THREADS=$omp python -u tools/l5tw_t115.py shell --n "$N" --op "$op" --kind "$kind" "${margs[@]}" --out logs/l5_twoway/t115/shell_${name}.json --fields logs/l5_twoway/t115/fields/${name}.npz 2>&1 \
      | grep --line-buffered -v "^\s*$" | grep --line-buffered -v -i "$FILT" | sed "s/^/[$name] /"
    rc=${PIPESTATUS[0]}
    echo "[$name] rc $rc"
    echo "$rc" > "$TMPDIR/rc_$name"
  ) &
done
wait
bad=0
for j in $JOBS; do
  IFS=: read -r name N op omp kind means <<< "$j"
  [ "$(cat "$TMPDIR/rc_$name" 2>/dev/null || echo 99)" = 0 ] && [ -s logs/l5_twoway/t115/shell_${name}.json ] && [ -s logs/l5_twoway/t115/fields/${name}.npz ] || { echo "FAILED: $name"; bad=1; }
done
echo "end $(date -Is); failed=$bad of $n_jobs"
exit $bad
