#!/usr/bin/env bash
# shellcheck shell=bash
#
# Repo-local verification gate for fem-shell.
#
# The full pytest suite takes 20-26 minutes and ends with 190k-270k warnings, so it is a
# measurement run, not a smoke test. This gate exists so that "did I break something?" is
# a ~15 second question, and so that the documented-red tests stop being re-diagnosed from
# scratch every session (see scripts/known-red-<mode>.txt; the repo carries four
# documented-red tests, and the quick selection currently includes one of them).
#
# Usage:
#   scripts/check.sh quick [--record]   # Ruff on changed files + fast physical subset
#   scripts/check.sh full  [--record]   # the documented suite, quiet, log kept
#   scripts/check.sh full --only <file|node id> [--only ...] [--record]
#                                       # re-measure a few tests against the mode's registry
#   scripts/check.sh --list             # show the selections and the known-red registry
#
# --only runs just its selectors. Its scope is the test ids that run reports, and only those
# are classified (now-passes / now-runs) or, with --record, rewritten in the registries; every
# entry outside the scope is kept as recorded and a "# Partially re-derived" line says what
# was re-measured, when and at which revision. A test renamed or deleted keeps its old entry:
# that needs a full --record.
#
# Exit codes: 0 no new failures, 1 a failure outside the mode's registry, 2 the environment
# or pytest could not start. A known-red failure alone is exit 0 — that is the point of the
# registry — but it is always printed.
#
# A skipped test is not a passing one. A full run or any --record needs .sources/ (the
# reference decks; a9ca498 was recorded without it and three red guards read as green), and
# --record also writes scripts/known-skip-<mode>.txt: a test outside it that skips is NEW-SKIP
# (exit 1), because a test that ran before no longer runs.
#
# This is a smoke gate. It does not replace the physical validation anchors (S-2, S-4,
# S-5, S-7) or a full-suite measurement before a merge.

set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

# One registry per mode: a full-suite measurement must not clobber the quick registry.
KNOWN_RED=""
LOG_DIR="$REPO_ROOT/logs/check"
mkdir -p "$LOG_DIR"

# Fast physical subset: element/DOF conventions, laminate coupling, omega rebuild,
# section contour, rotor aero geometry, the box torsion benchmark, and the corotational
# tangent check. Measured at ~13 s together on the 2026-10-09 tree.
QUICK_TESTS=(
    tests/test_mixed_mesh_convention.py
    tests/test_omega_rebuild_predicate.py
    tests/test_laminate_bend_twist.py
    tests/test_laminate_shear_coupling.py
    tests/test_section_contour.py
    tests/test_rotor_aero_geometry.py
    tests/test_box_torsion_bending_benchmark.py
    tests/test_corotational_large_rotation_validation.py
)

# Machine-readable pytest: the project addopts (`-v --tb=short`) triples the output of a
# passing run and prints the per-test list nobody acts on. `--disable-warnings` drops the
# summary block; the warning count still appears in the final line.
PYTEST_OPTS=(-o addopts="" -q --tb=line --disable-warnings -p no:cacheprovider -rfEs --no-fold-skipped)

mode=""
record=0
only=()
while [ "$#" -gt 0 ]; do
    case "$1" in
        quick | full) mode="$1" ;;
        --record) record=1 ;;
        --list) mode="list" ;;
        --only)
            if [ "$#" -lt 2 ] || [ -z "$2" ] || [ "${2#--}" != "$2" ]; then
                echo "check.sh: --only needs a test file or node id" >&2
                exit 2
            fi
            only+=("$2")
            shift
            ;;
        -h | --help)
            sed -n '3,36p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
            exit 0
            ;;
        *)
            echo "check.sh: unknown argument '$1' (quick|full|--record|--only <test>|--list)" >&2
            exit 2
            ;;
    esac
    shift
done
mode="${mode:-quick}"
# CHECK_REGISTRY_DIR and CHECK_SELECTION let tests/software/test_check_sources_guard.py run the
# gate on a scratch registry and a two-test file; they are not for everyday use.
REGISTRY_DIR="${CHECK_REGISTRY_DIR:-$REPO_ROOT/scripts}"
KNOWN_RED="$REGISTRY_DIR/known-red-$mode.txt"
KNOWN_SKIP="$REGISTRY_DIR/known-skip-$mode.txt"

read_registry() {
    [ -f "$1" ] || return 0
    sed -e 's/#.*//' -e 's/[[:space:]]*$//' "$1" | grep -v '^$' || true
}
read_known_red() { read_registry "$KNOWN_RED"; }

if [ "$mode" = "list" ]; then
    echo "quick selection (${#QUICK_TESTS[@]} files):"
    printf '  %s\n' "${QUICK_TESTS[@]}"
    echo
    for candidate in "$REGISTRY_DIR"/known-red-*.txt "$REGISTRY_DIR"/known-skip-*.txt; do
        [ -f "$candidate" ] || continue
        echo "$(basename "$candidate"):"
        read_registry "$candidate" | sed 's/^/  /'
    done
    exit 0
fi

# ---- reference data -------------------------------------------------------------------
# The BeamDyn/ElastoDyn decks sit in the git-ignored .sources/, which a worktree does not
# have. Without it the reference tests skip, so a full measurement or a recorded registry
# would be silently incomplete.
SOURCES_DIR="${CHECK_SOURCES_DIR:-$REPO_ROOT/.sources}"
if [ ! -d "$SOURCES_DIR" ] && { [ "$mode" = "full" ] || [ "$record" = "1" ]; }; then
    echo "check: FAIL — $SOURCES_DIR is missing: the reference decks live there, so every test that needs one would skip and a full run or --record would read it as passing; link it (ln -s <main tree>/.sources) and rerun" >&2
    exit 2
fi

# The job id (or pid) keeps jobs that start in the same second apart: 11802160-11802162 shared a log.
log="$LOG_DIR/$mode${only[0]+-only}-$(date +%Y%m%dT%H%M%S)-${SLURM_JOB_ID:-$$}.log"

# ---- git facts ------------------------------------------------------------------------
# A SLURM compute node has no git (job 11617933): scripts/check_sbatch.sh snapshots the
# revision and the file lists on the login node. Without git or a complete snapshot the gate
# stops, because the ruff and mesh-size verdicts would be computed on an empty file list.
GIT_BIN="$(command -v "${CHECK_GIT:-git}" 2>/dev/null || true)"
snapshot="${CHECK_GIT_SNAPSHOT:-}"
if [ -n "$GIT_BIN" ]; then
    revision="$("$GIT_BIN" rev-parse --short HEAD 2>/dev/null || echo unknown)"
    changed_py_list() {
        "$GIT_BIN" diff --name-only HEAD -- '*.py' 2>/dev/null
        "$GIT_BIN" ls-files --others --exclude-standard -- '*.py' 2>/dev/null
    }
elif [ -n "$snapshot" ] && [ -f "$snapshot/revision" ] && [ -f "$snapshot/tracked" ] && [ -f "$snapshot/changed_py" ]; then
    revision="$(cat "$snapshot/revision") (git snapshot taken at submission)"
    changed_py_list() { cat "$snapshot/changed_py"; }
elif [ -n "$snapshot" ]; then
    echo "check: FAIL — git is not on PATH and the snapshot '$snapshot' lacks revision/tracked/changed_py" >&2
    exit 2
else
    echo "check: FAIL — git is not on PATH (compute node?) and CHECK_GIT_SNAPSHOT is unset; submit with scripts/check_sbatch.sh" >&2
    exit 2
fi

# ---- environment ---------------------------------------------------------------------
# shellcheck source=scripts/aeroenv.sh
if ! source "$REPO_ROOT/scripts/aeroenv.sh"; then
    echo "check: FAIL — aeroelast runtime could not be assembled; run scripts/aeroenv.sh --check" >&2
    exit 2
fi

# ---- Ruff: only the files this change touched -----------------------------------------
# A repo-wide `ruff check` reports 313 pre-existing errors (161 kB of output). pi-lens
# already lints edited files, so the gate checks the diff and says nothing when it is clean.
changed_py=()
while IFS= read -r path; do
    [ -n "$path" ] && [ -f "$path" ] && changed_py+=("$path")
done < <(
    changed_py_list | sort -u
)

ruff_status="clean"
if [ "${#changed_py[@]}" -gt 0 ]; then
    if ! ruff check --output-format=concise "${changed_py[@]}" >"$log.ruff" 2>&1; then
        ruff_status="issues in ${#changed_py[@]} changed file(s)"
    fi
else
    ruff check --statistics >"$log.ruff" 2>&1
    ruff_status="no changed .py files (repo total: $(grep -c $'\t' "$log.ruff" 2>/dev/null || echo 0) rule buckets)"
fi

# ---- Mesh size: no new coarse blade mesh (AGENTS.md rule 9) ----------------------------
mesh_rc=0
mesh_out=$(python3 "$REPO_ROOT/scripts/check_mesh_size.py" 2>&1) || mesh_rc=$?

# ---- scratch -------------------------------------------------------------------------
# The inherited TMPDIR is a per-login-session directory (job 11619021: it vanished mid-run
# and 152 tests errored in setup). Own the directory for the whole run, under $SCRATCH/tmp.
CHECK_TMP="${SCRATCH:-$REPO_ROOT/logs/check}/tmp/check-$mode-${SLURM_JOB_ID:-$$}"
mkdir -p "$CHECK_TMP"
export TMPDIR="$CHECK_TMP"

# ---- pytest ---------------------------------------------------------------------------
if [ "${#only[@]}" -gt 0 ]; then
    selection=("${only[@]}")
    PYTEST_OPTS+=(-rA)  # every outcome in the summary: the scope is what this run reports
elif [ -n "${CHECK_SELECTION:-}" ]; then
    read -ra selection <<<"$CHECK_SELECTION"
elif [ "$mode" = "quick" ]; then
    selection=("${QUICK_TESTS[@]}")
else
    selection=(tests/ tools/tests/)  # tools/tests: since 2026-12-27 (L5 T143); 10 reds had gone unseen there
fi

python -m pytest "${PYTEST_OPTS[@]}" --basetemp="$CHECK_TMP/pytest" "${selection[@]}" >"$log" 2>&1
pytest_rc=$?
[ -d "$CHECK_TMP" ] && rm -rf "$CHECK_TMP" 2>/dev/null

summary="$(grep -E '^[0-9]+ (passed|failed|error)|=+ .* (passed|failed|error).* =+$' "$log" | tail -1)"
[ -n "$summary" ] || summary="$(tail -1 "$log")"

failed_ids=()
while IFS= read -r line; do
    [ -n "$line" ] && failed_ids+=("${line#FAILED }")
done < <(grep -E '^FAILED [^ ]+\.py(::| |$)' "$log" || true)

# A setup/collection ERROR means the test never ran: it is never known-red and never
# recorded. Counting only FAILED hid 152 of them in job 11619021.
error_ids=()
while IFS= read -r line; do
    [ -n "$line" ] && error_ids+=("${line#ERROR }")
done < <(grep -E '^ERROR [^ ]+\.py(::| |$)' "$log" | sort -u || true)

skipped_ids=()
while IFS= read -r line; do
    [ -n "$line" ] && skipped_ids+=("$line")
done < <(grep -E '^SKIPPED [^ ]+\.py(::| |$)' "$log" | sed -e 's/^SKIPPED //' -e 's/ - .*$//' | sort -u || true)

# The ids this run reported, any outcome; with --only, the registries are read and written
# inside this scope alone.
scope_ids="$(grep -E '^(PASSED|FAILED|ERROR|SKIPPED|XFAIL|XPASS) [^ ]+\.py(::| |$)' "$log" \
    | sed -E -e 's/^[A-Z]+ //' -e 's/ - .*$//' | sort -u || true)"
in_scope() { [ "${#only[@]}" -eq 0 ] || printf '%s\n' "$scope_ids" | grep -qxF -- "$1"; }
outside_scope() { while IFS= read -r id; do [ -n "$id" ] && ! in_scope "$id" && echo "$id"; done; true; }
scope_count="$(printf '%s\n' "$scope_ids" | grep -c . || true)"

# Rewrite one registry inside the --only scope: the old header and every entry outside the
# scope are kept, the scope's entries become this run's.
record_scope() {
    local file="$1" kind="$2"
    shift 2
    local kept
    kept="$(read_registry "$file" | outside_scope)"
    {
        if [ -f "$file" ]; then grep -E '^#' "$file"; fi
        echo "# Partially re-derived by: scripts/check.sh $mode $(printf -- '--only %s ' "${only[@]}")--record"
        echo "#   at $(date -Iseconds), revision $revision: $scope_count test(s) re-measured"
        if [ -n "$kept" ]; then printf '%s\n' "$kept"; fi
        if [ "$#" -gt 0 ]; then printf '%s\n' "$@"; fi
    } >"$file.tmp" || return 1
    mv "$file.tmp" "$file"
    echo "check[$mode]: recorded $# $kind entry(ies) in scope ($scope_count test(s)), kept $(printf '%s\n' "$kept" | grep -c . || true) outside in ${file#"$REPO_ROOT"/}"
}

# ---- record ---------------------------------------------------------------------------
# Record before classifying: a recorded run must not also report its own entries as new.
if [ "$record" = "1" ] && [ "${#only[@]}" -gt 0 ]; then
    record_scope "$KNOWN_RED" known-red ${failed_ids[@]+"${failed_ids[@]}"}
    record_scope "$KNOWN_SKIP" known-skip ${skipped_ids[@]+"${skipped_ids[@]}"}
elif [ "$record" = "1" ]; then
    {
        echo "# Known-red registry for scripts/check.sh (mode: $mode)."
        echo "# Re-derived automatically by: scripts/check.sh $mode --record"
        echo "# Recorded: $(date -Iseconds) at revision $revision"
        echo "# Invalidated by: any change under crates/, a maturin rebuild, or a new failure"
        echo "# that appears here outside this list. Never hand-edit to make a run green."
        printf '%s\n' ${failed_ids[@]+"${failed_ids[@]}"}
    } >"$KNOWN_RED"
    echo "check[$mode]: recorded ${#failed_ids[@]} known-red entry(ies) in ${KNOWN_RED#"$REPO_ROOT"/}"
    {
        echo "# Known-skip registry for scripts/check.sh (mode: $mode)."
        echo "# Re-derived automatically by: scripts/check.sh $mode --record"
        echo "# Recorded: $(date -Iseconds) at revision $revision"
        echo "# A test outside this list that skips is NEW-SKIP. Never hand-edit to make a run green."
        printf '%s\n' ${skipped_ids[@]+"${skipped_ids[@]}"}
    } >"$KNOWN_SKIP"
    echo "check[$mode]: recorded ${#skipped_ids[@]} known-skip entry(ies) in ${KNOWN_SKIP#"$REPO_ROOT"/}"
fi

# ---- classify -------------------------------------------------------------------------
known="$(read_known_red)"
new_failures=()
known_failures=()
for id in ${failed_ids[@]+"${failed_ids[@]}"}; do
    if printf '%s\n' "$known" | grep -qxF -- "$id"; then
        known_failures+=("$id")
    else
        new_failures+=("$id")
    fi
done

# A registry entry that now passes is stale knowledge, and stale knowledge is the thing
# this gate is supposed to remove. With --only, an entry the run did not reach says nothing.
healed=()
while IFS= read -r id; do
    [ -n "$id" ] || continue
    in_scope "$id" || continue
    # an entry that errored did not run, so it did not pass (11802883 reported three of them as healed)
    printf '%s\n' ${failed_ids[@]+"${failed_ids[@]}"} ${error_ids[@]+"${error_ids[@]%% - *}"} | grep -qxF -- "$id" || healed+=("$id")
done <<<"$known"

# Skips are classified only against a recorded registry; without one they are just counted.
new_skips=()
unskipped=()
if [ -f "$KNOWN_SKIP" ]; then
    known_skip="$(read_registry "$KNOWN_SKIP")"
    for id in ${skipped_ids[@]+"${skipped_ids[@]}"}; do
        printf '%s\n' "$known_skip" | grep -qxF -- "$id" || new_skips+=("$id")
    done
    while IFS= read -r id; do
        [ -n "$id" ] || continue
        in_scope "$id" || continue
        printf '%s\n' ${skipped_ids[@]+"${skipped_ids[@]}"} | grep -qxF -- "$id" || unskipped+=("$id")
    done <<<"$known_skip"
fi

# ---- report ---------------------------------------------------------------------------
rerecord="scripts/check.sh $mode --record"
[ "${#only[@]}" -gt 0 ] && rerecord="scripts/check.sh $mode $(printf -- '--only %s ' "${only[@]}")--record"
echo "check[$mode]: ruff: $ruff_status"
echo "check[$mode]: $(printf '%s\n' "$mesh_out" | tail -1)"
echo "check[$mode]: pytest: ${summary:-no summary}"
echo "check[$mode]: log: ${log#"$REPO_ROOT"/}"
for id in ${known_failures[@]+"${known_failures[@]}"}; do
    echo "  KNOWN-RED  $id"
done
for id in ${error_ids[@]+"${error_ids[@]}"}; do
    echo "  ERROR      $id"
done
for id in ${new_failures[@]+"${new_failures[@]}"}; do
    echo "  NEW-FAIL   $id"
done
for id in ${healed[@]+"${healed[@]}"}; do
    echo "  now-passes $id   (re-record: $rerecord)"
done
for id in ${new_skips[@]+"${new_skips[@]}"}; do
    echo "  NEW-SKIP   $id"
done
for id in ${unskipped[@]+"${unskipped[@]}"}; do
    echo "  now-runs   $id   (re-record: $rerecord)"
done

if [ "$mesh_rc" -eq 2 ]; then
    printf '%s\n' "$mesh_out"
    echo "check[$mode]: FAIL — the mesh-size gate could not run (environment, not a coarse mesh)"
    exit 2
fi
if [ "$mesh_rc" -ne 0 ]; then
    printf '%s\n' "$mesh_out"
    echo "check[$mode]: FAIL - coarse blade mesh outside scripts/mesh-size-debt.txt"
    exit 1
fi
if [ "${#error_ids[@]}" -gt 0 ]; then
    echo "check[$mode]: FAIL — ${#error_ids[@]} test(s) errored before running (infrastructure, not physics); see ${log#"$REPO_ROOT"/}"
    exit 1
fi
if [ "${#new_failures[@]}" -gt 0 ]; then
    echo "check[$mode]: FAIL — ${#new_failures[@]} failure(s) outside ${KNOWN_RED#"$REPO_ROOT"/}"
    exit 1
fi
if [ "${#new_skips[@]}" -gt 0 ]; then
    echo "check[$mode]: FAIL — ${#new_skips[@]} test(s) skipped outside ${KNOWN_SKIP#"$REPO_ROOT"/} (a test that ran before no longer runs; missing reference data?)"
    exit 1
fi
if [ "$pytest_rc" -gt 1 ] || [ -z "$summary" ]; then
    echo "check[$mode]: FAIL — pytest did not complete (rc=$pytest_rc); see ${log#"$REPO_ROOT"/}"
    exit 2
fi
echo "check[$mode]: OK"
exit 0
