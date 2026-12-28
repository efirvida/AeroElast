#!/usr/bin/env bash
# Removes everything a run writes in this directory.
cd "$(dirname "$0")" || exit 1
rm -rf results bem_fsi_results precice-run precice-profiling
rm -f solid.log fluid.log interface_coords.csv precice-*.log
