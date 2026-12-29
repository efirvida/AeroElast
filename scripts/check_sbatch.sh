#!/usr/bin/env bash
# shellcheck shell=bash
#
# Submit scripts/check.sh to SLURM. Compute nodes have no git, so the revision and the file
# lists the gate needs (ruff's changed files, the mesh-size scan) are snapshotted here, on the
# login node, and handed to the job through CHECK_GIT_SNAPSHOT. The job tests the tree as it
# is when it starts; the snapshot records the tree at submission, so do not edit in between.
#
# Usage:
#   scripts/check_sbatch.sh full [--record] [-- extra sbatch options]
#   scripts/check_sbatch.sh full --only <file|node id> [--only ...] [--record]   # forwarded to check.sh
#   scripts/check_sbatch.sh quick [--record]
# Defaults: partition sequana_cpu, 240 min, 4 tasks (--ntasks only; no nodes, cpus-per-task or mem); the whole full
# suite takes 600 min, 16 tasks: it needs about 6.5 h serial (11801777 hit 4 h at 80 %) and the es 0.125 CalculiX
# modal deck of test_blade_iea15mw_mesh_convergence.py runs out of memory with 4 tasks (32 GB, 11802162); log logs/check/<mode>-slurm-%j.log.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

mode=full
record=""
only=""
sbatch_extra=()
while [ "$#" -gt 0 ]; do
    case "$1" in
        quick | full) mode="$1" ;;
        --record) record=" --record" ;;
        --only)
            [ "$#" -ge 2 ] || { echo "check_sbatch.sh: --only needs a file or node id" >&2; exit 2; }
            shift; only="$only --only $(printf %q "$1")" ;;
        --) shift; sbatch_extra=("$@"); break ;;
        -h | --help) sed -n '3,15p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "check_sbatch.sh: unknown argument '$1' (quick|full|--only <sel>|--record|-- sbatch options)" >&2; exit 2 ;;
    esac
    shift
done

command -v git >/dev/null || { echo "check_sbatch.sh: git not on PATH; run this on the login node" >&2; exit 2; }

snap="$REPO_ROOT/logs/check/git-snapshot-$(date +%Y%m%dT%H%M%S)-$$"
mkdir -p "$snap"
rev="$(git rev-parse --short HEAD)"
[ -z "$(git status --porcelain --untracked-files=no)" ] || rev="$rev+dirty"
echo "$rev" >"$snap/revision"
git ls-files --cached --others --exclude-standard tests tools src scripts >"$snap/tracked"
{
    git diff --name-only HEAD -- '*.py'
    git ls-files --others --exclude-standard -- '*.py'
} | sort -u >"$snap/changed_py"

minutes=240 tasks=4
if [ "$mode" = full ] && [ -z "$only" ]; then minutes=600 tasks=16; fi
sbatch --partition=sequana_cpu --time="$minutes" --ntasks="$tasks" \
    --job-name="check-$mode" --output="logs/check/$mode-slurm-%j.log" \
    --export="ALL,CHECK_GIT_SNAPSHOT=$snap,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,RAYON_NUM_THREADS=4,PYTHONDONTWRITEBYTECODE=1" \
    ${sbatch_extra[@]+"${sbatch_extra[@]}"} \
    --wrap="[ \"\${SLURM_JOB_NUM_NODES:-1}\" -eq 1 ] || { echo 'check_sbatch.sh: the allocation is split across nodes, so this job has only part of its memory (11802883: every CalculiX run was killed); resubmit' >&2; exit 3; }; scripts/check.sh $mode$only$record"
echo "check_sbatch.sh: snapshot ${snap#"$REPO_ROOT"/} (revision $rev)"
