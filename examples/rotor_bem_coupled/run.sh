#!/usr/bin/env bash
# Starts the two participants of the coupled case and waits for both. Logs: solid.log, fluid.log
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-2}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"

if [ -e results ] || [ -e bem_fsi_results ]; then
    echo "results/ or bem_fsi_results/ exists: the output files are appended to, not replaced." >&2
    echo "Remove the old output first:  ./clean.sh" >&2
    exit 1
fi
rm -rf precice-run   # connection files of an interrupted run

aeroelast-fsi solid.yaml > solid.log 2>&1 &
solid=$!
aeroelast-bem-fsi fluid.yaml > fluid.log 2>&1 &
fluid=$!
trap 'kill "$solid" "$fluid" 2>/dev/null' INT TERM

# If one participant fails, the other waits for it for ever: stop it.
status=0
wait -n "$solid" "$fluid" || { status=1; kill "$solid" "$fluid" 2>/dev/null; }
wait "$solid" || status=1
wait "$fluid" || status=1

if [ "$status" -eq 0 ]; then
    echo "Finished. See results/, bem_fsi_results/ and precice-Solid-iterations.log"
else
    echo "The run failed. Last lines of each log:" >&2
    tail -n 15 solid.log fluid.log >&2
fi
exit "$status"
