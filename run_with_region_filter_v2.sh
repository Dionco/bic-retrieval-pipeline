#!/bin/bash
# run_with_region_filter_v2.sh — two-phase ASAP retrieval runner with per-star
# spectral region filtering. Run with --help for full documentation.
#
# Phase 1: short diagnostic MCMC -> chi²/N per line-list region -> regions
#          above the threshold are commented out of a per-star filtered list
# Phase 2: full MCMC retrieval (fixed steps or convergence batches) on the
#          filtered (or original) line list

SCRIPT_START=$SECONDS

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECK_REGION="${SCRIPT_DIR}/check_region_quality.py"
CHECK_CONVERGENCE="${SCRIPT_DIR}/check_convergence.py"

# ── Defaults ──────────────────────────────────────────────────────────────────
THRESHOLD=50
DIAG_STEPS=2000
BATCH_STEPS=5000
MAX_BATCHES=10
FOLDER_ID="filtering_v1"
PHASE2_MODE="fixed"
STAR_FILTER=""
RETRIEVALS_DIR=""
SKIP_PHASE1=false
SKIP_PHASE2=false
USE_FILTERED_LIST=false

usage() {
    cat <<EOF
run_with_region_filter_v2.sh — two-phase ASAP retrieval with region filtering

SYNOPSIS
    bash run_with_region_filter_v2.sh [--retrievals-dir DIR] [OPTIONS]

DESCRIPTION
    For each star directory under the retrievals dir:
      Phase 1   Short diagnostic MCMC run, then chi²/N is computed per
                line-list region; regions above --threshold are commented
                out into <star>/line_list_filtered.txt.
      Phase 2   Full MCMC retrieval. If Phase 1 filtered any regions, the
                filtered line list is used (from a fresh start); otherwise
                the run continues from the Phase 1 backend. Afterwards, if
                the normalization factor moved by more than 20%, Phase 2 is
                re-run once with the updated factor.
    Each star's config.ini is snapshotted at the start and restored after
    the star finishes (also on failure).

OPTIONS
    -h, --help            Show this help and exit.
    --retrievals-dir DIR  Directory containing the per-star folders
                          (default: ./06_retrievals relative to the current
                          working directory). Only subdirectories that
                          contain a config.ini are treated as stars.
    --star ID             Process only this star        (default: all stars)
    --threshold N         chi²/N cutoff for filtering            (default: ${THRESHOLD})
    --diag-steps N        Phase 1 step count                     (default: ${DIAG_STEPS})
    --batch-steps N       Phase 2 batch size                     (default: ${BATCH_STEPS})
    --max-batches N       max Phase 2 batches (convergence mode) (default: ${MAX_BATCHES})
    --folder-id ID        ASAP output folder suffix              (default: ${FOLDER_ID})
    --phase2-mode MODE    convergence | fixed                    (default: ${PHASE2_MODE})
    --skip-phase1         Skip the diagnostic run + filter check.
    --skip-phase2         Skip the full MCMC run.
    --use-filtered-list   With --skip-phase1: use an existing
                          <star>/line_list_filtered.txt for Phase 2 (stars
                          without one fall back to their default line list).

STAR DIRECTORY CONTRACT
    <retrievals-dir>/<star>/config.ini must exist, with [PATHS] pointing at
    your grid (pathtogrid), observation templates (pathtodata), line list
    (linelistfile) and normFactors file. Outputs are written to
    <star>/output_<star>_<folder-id>/.

LOGS
    Console output is duplicated to <retrievals-dir>/logs/; per-star ASAP
    output goes to <output-dir>/asap_phase1.log and asap.log.
EOF
}

# ── Argument parsing (BEFORE log setup so FOLDER_ID is set) ──────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --retrievals-dir)
            [[ $# -gt 1 ]] || { echo "ERROR: --retrievals-dir requires a value" >&2; exit 1; }
            RETRIEVALS_DIR="$2"; shift 2 ;;
        --star)
            [[ $# -gt 1 ]] || { echo "ERROR: --star requires a value" >&2; exit 1; }
            STAR_FILTER="$2"; shift 2 ;;
        --threshold)
            [[ $# -gt 1 ]] || { echo "ERROR: --threshold requires a value" >&2; exit 1; }
            THRESHOLD="$2"; shift 2 ;;
        --diag-steps)
            [[ $# -gt 1 ]] || { echo "ERROR: --diag-steps requires a value" >&2; exit 1; }
            DIAG_STEPS="$2"; shift 2 ;;
        --batch-steps)
            [[ $# -gt 1 ]] || { echo "ERROR: --batch-steps requires a value" >&2; exit 1; }
            BATCH_STEPS="$2"; shift 2 ;;
        --max-batches)
            [[ $# -gt 1 ]] || { echo "ERROR: --max-batches requires a value" >&2; exit 1; }
            MAX_BATCHES="$2"; shift 2 ;;
        --folder-id)
            [[ $# -gt 1 ]] || { echo "ERROR: --folder-id requires a value" >&2; exit 1; }
            FOLDER_ID="$2"; shift 2 ;;
        --phase2-mode)
            [[ $# -gt 1 ]] || { echo "ERROR: --phase2-mode requires a value" >&2; exit 1; }
            PHASE2_MODE="$2"; shift 2 ;;
        --skip-phase1)
            SKIP_PHASE1=true; shift ;;
        --skip-phase2)
            SKIP_PHASE2=true; shift ;;
        --use-filtered-list)
            USE_FILTERED_LIST=true; shift ;;
        *) echo "ERROR: unknown argument: $1 (see --help)" >&2; exit 1 ;;
    esac
done

if [[ "$SKIP_PHASE1" == true && "$SKIP_PHASE2" == true ]]; then
    echo "ERROR: --skip-phase1 and --skip-phase2 together leave nothing to run" >&2
    exit 1
fi

if [[ "$PHASE2_MODE" != "convergence" && "$PHASE2_MODE" != "fixed" ]]; then
    echo "ERROR: --phase2-mode must be 'convergence' or 'fixed'" >&2
    exit 1
fi

# ── Resolve retrievals dir ────────────────────────────────────────────────────
if [[ -z "$RETRIEVALS_DIR" ]]; then
    RETRIEVALS_DIR="$(pwd)/06_retrievals"
fi
if [[ ! -d "$RETRIEVALS_DIR" ]]; then
    echo "ERROR: retrievals directory not found: $RETRIEVALS_DIR" >&2
    echo "       pass --retrievals-dir DIR, or run from a directory containing 06_retrievals/" >&2
    exit 1
fi
RETRIEVALS_DIR="$(cd "$RETRIEVALS_DIR" && pwd)"

for f in "$CHECK_REGION" "$CHECK_CONVERGENCE"; do
    [[ -f "$f" ]] || { echo "ERROR: required helper not found: $f" >&2; exit 1; }
done

# ── Log setup (AFTER arg parsing so FOLDER_ID is correct in filename) ────────
LOG_DIR="${RETRIEVALS_DIR}/logs"
LOG_FILE="${LOG_DIR}/run_filtered_${FOLDER_ID}_$(date +%Y-%m-%d_%H-%M-%S).log"
mkdir -p "${LOG_DIR}"
exec 1> >(tee -a "${LOG_FILE}")
exec 2>&1

set -euo pipefail

# ── Utility helpers ───────────────────────────────────────────────────────────

elapsed_hms() {
    local t=$(( SECONDS - SCRIPT_START ))
    printf "%02d:%02d:%02d" "$(( t/3600 ))" "$(( (t%3600)/60 ))" "$(( t%60 ))"
}

log_status() {
    printf "  [%s] %s\n" "$(elapsed_hms)" "$*"
}

star_header() {
    local idx="$1" total="$2" name="$3"
    printf "\n[%02d/%02d | %s] ══ %s ══\n" "$idx" "$total" "$(elapsed_hms)" "$name"
}

# Restore config.ini from the in-memory snapshot taken at the start of each star.
# Call this before every `continue` or error exit within the star loop.
restore_config() {
    if [[ -n "${ORIG_CONFIG:-}" ]]; then
        printf '%s' "${ORIG_CONFIG}" > config.ini
        ORIG_CONFIG=""
    fi
}

# ── Config helpers ────────────────────────────────────────────────────────────

# Modify a single key in config.ini using Python configparser.
# Usage: set_config_value <section> <key> <value>
set_config_value() {
    python3 -c "
import configparser, sys
cfg = configparser.ConfigParser()
cfg.read('config.ini')
section, key, value = sys.argv[1], sys.argv[2], sys.argv[3]
if not cfg.has_section(section):
    cfg.add_section(section)
cfg[section][key] = value
with open('config.ini', 'w') as f:
    cfg.write(f)
" "$1" "$2" "$3"
}

# Return 0 if norm_factor changed >20% between results.txt and normFactors.txt, 1 otherwise.
normfactor_changed() {
    local results_file="$1" normfactors_file="$2"
    local used new
    used=$(grep "norm_factor" "$results_file" | awk '{print $NF}')
    new=$(awk '{print $2}' "$normfactors_file")
    python3 -c "
a, b = float('$used'), float('$new')
exit(0 if abs(a - b) / max(abs(a), abs(b)) > 0.20 else 1)
"
}

# ── Phase 2 loop helper ───────────────────────────────────────────────────────
#
# Usage: run_phase2_loop <label> <star> <folder_id> <output_dir> <star_log> \
#                        <mode> <batch_steps> <max_batches>
#
# <label>      : "Phase 2" or "NF re-run" — used in progress lines
# <output_dir> : relative path (caller has cd'd into star_dir)
# <star_log>   : path for appending ASAP stdout+stderr
# Returns 0 on success, 1 on failure.
run_phase2_loop() {
    local label="$1" star="$2" folder_id="$3" output_dir="$4" star_log="$5"
    local mode="$6" batch_steps="$7" max_batches="$8"

    mkdir -p "${output_dir}"

    if [[ "$mode" == "fixed" ]]; then
        log_status "-> ${label} | fixed ${batch_steps} steps"
        python -m asap "${star}" "${folder_id}" >> "${star_log}" 2>&1 \
            || { log_status "ERROR: ${label} ASAP failed for ${star}"; return 1; }
        log_status "✓ DONE (${label})"
        return 0
    fi

    # convergence mode
    log_status "-> ${label} | convergence (max ${max_batches} batches x ${batch_steps} steps)"
    local batch conv_exit
    for batch in $(seq 1 "${max_batches}"); do
        log_status "  Batch ${batch}/${max_batches}"
        python -m asap "${star}" "${folder_id}" >> "${star_log}" 2>&1 \
            || { log_status "ERROR: ASAP failed on batch ${batch} for ${star}"; return 1; }

        set +e
        python "${CHECK_CONVERGENCE}" "${output_dir}"
        conv_exit=$?
        set -e

        if [[ $conv_exit -eq 0 ]]; then
            log_status "✓ CONVERGED (${label}): ${star} after batch ${batch}"
            return 0
        elif [[ $conv_exit -eq 2 ]]; then
            log_status "ERROR: convergence check failed (${label}) for ${star}"
            return 1
        fi

        if [[ $batch -eq $max_batches ]]; then
            log_status "MAX STEPS REACHED (${label}): ${star} did not converge"
            return 1
        fi
    done
}

# ── Collect star directories (only dirs that contain a config.ini) ───────────
STAR_DIRS=()
for d in "${RETRIEVALS_DIR}"/*/; do
    [[ -f "$d/config.ini" ]] && STAR_DIRS+=("$d")
done

if [[ -n "$STAR_FILTER" ]]; then
    FILTERED_STAR_DIRS=()
    STAR_PATH="${RETRIEVALS_DIR}/${STAR_FILTER}"
    if [[ -d "$STAR_PATH" ]]; then
        FILTERED_STAR_DIRS+=("$STAR_PATH/")
    else
        echo "ERROR: star directory not found: ${STAR_PATH}"
        exit 1
    fi
    STAR_DIRS=("${FILTERED_STAR_DIRS[@]}")
fi

TOTAL_STARS=${#STAR_DIRS[@]}

if [[ "$TOTAL_STARS" -eq 0 ]]; then
    if [[ -n "$STAR_FILTER" ]]; then
        echo "ERROR: no star directories matched --star ${STAR_FILTER}"
    else
        echo "ERROR: no star directories (containing config.ini) found in ${RETRIEVALS_DIR}"
    fi
    exit 1
fi

printf "══════════════════════════════════════════════════\n"
printf "Region-filter campaign v2: %d stars\n" "$TOTAL_STARS"
printf "  retrievals:  %s\n"   "$RETRIEVALS_DIR"
printf "  threshold:   %s\n"   "$THRESHOLD"
printf "  diag-steps:  %s\n"   "$DIAG_STEPS"
printf "  batch-steps: %s\n"   "$BATCH_STEPS"
printf "  max-batches: %s  (convergence mode only)\n" "$MAX_BATCHES"
printf "  folder-id:   %s\n"   "$FOLDER_ID"
printf "  phase2-mode: %s\n"   "$PHASE2_MODE"
printf "  skip-phase1: %s\n"   "$SKIP_PHASE1"
printf "  skip-phase2: %s\n"   "$SKIP_PHASE2"
printf "  use-filtered-list: %s\n" "$USE_FILTERED_LIST"
printf "  main log:    %s\n"   "$LOG_FILE"
printf "══════════════════════════════════════════════════\n"

CONVERGED_COUNT=0
FILTERED_COUNT=0
FAILED_COUNT=0
STAR_IDX=0
ORIG_CONFIG=""

# Per-star result tracking for summary table
declare -A STAR_STATUS
declare -A STAR_FILTERED

# ── Main loop ─────────────────────────────────────────────────────────────────
for star_dir in "${STAR_DIRS[@]}"; do
    STAR_IDX=$(( STAR_IDX + 1 ))
    STAR="$(basename "$star_dir")"
    OUTPUT_DIR="output_${STAR}_${FOLDER_ID}"
    DIAG_DIR="${OUTPUT_DIR}_diag"
    PHASE1_LOG="${OUTPUT_DIR}/asap_phase1.log"
    STAR_LOG="${OUTPUT_DIR}/asap.log"

    star_header "$STAR_IDX" "$TOTAL_STARS" "$STAR"
    cd "$star_dir"

    # Default result; overwritten on success paths below
    STAR_STATUS["$STAR"]="FAILED"
    STAR_FILTERED["$STAR"]="no"

    # ── Snapshot config.ini for restoration ──────────────────────────────────
    ORIG_CONFIG=$(cat config.ini)

    if [[ ! -f config_original.ini ]]; then
        cp config.ini config_original.ini
        log_status "Backed up config.ini -> config_original.ini"
    fi

    FILTERED_LIST="${star_dir}/line_list_filtered.txt"
    # FILTER_EXIT controls Phase 2 setup: 0 = start fresh (filtered list or
    # explicit fresh-start), 1 = continue from Phase 1 backend. When Phase 1
    # is skipped there is no backend to continue from, so default to 0.
    FILTER_EXIT=0

    if [[ "$SKIP_PHASE1" == true ]]; then
        log_status "-> Phase 1 SKIPPED (--skip-phase1)"
    else
        # ── Phase 1: diagnostic run ───────────────────────────────────────────
        log_status "-> Phase 1 | diag ${DIAG_STEPS} steps  (log: ${OUTPUT_DIR}/asap_phase1.log)"
        mkdir -p "${OUTPUT_DIR}"
        set_config_value MCMC nbsteps "${DIAG_STEPS}"
        set_config_value MCMC savebackend True
        python -m asap "${STAR}" "${FOLDER_ID}" >> "${PHASE1_LOG}" 2>&1 \
            || { log_status "ERROR: Phase 1 failed for ${STAR}, skipping"; restore_config; FAILED_COUNT=$((FAILED_COUNT+1)); continue; }

        # ── Filter check ──────────────────────────────────────────────────────
        log_status "-> Filter check (threshold=${THRESHOLD})"
        set +e
        python "${CHECK_REGION}" "${star_dir}" "${OUTPUT_DIR}" --threshold "${THRESHOLD}"
        FILTER_EXIT=$?
        set -e

        if [[ $FILTER_EXIT -eq 0 ]]; then
            log_status "FILTERED -- archiving Phase 1 output -> ${DIAG_DIR}/"
            mv "${OUTPUT_DIR}" "${DIAG_DIR}"
            FILTERED_COUNT=$((FILTERED_COUNT+1))
            STAR_FILTERED["$STAR"]="yes"

        elif [[ $FILTER_EXIT -eq 1 ]]; then
            log_status "NO_FILTER: all regions OK, continuing from Phase 1 backend"

        else
            log_status "ERROR: check_region_quality failed for ${STAR}, skipping"
            restore_config
            FAILED_COUNT=$((FAILED_COUNT+1))
            continue
        fi
    fi

    if [[ "$SKIP_PHASE2" == true ]]; then
        log_status "-> Phase 2 SKIPPED (--skip-phase2)"
        STAR_STATUS["$STAR"]="PHASE1_ONLY"
        restore_config
        continue
    fi

    # ── Configure for Phase 2 ─────────────────────────────────────────────────
    # Reset to original config, then apply Phase 2 overrides
    printf '%s' "${ORIG_CONFIG}" > config.ini
    set_config_value MCMC nbsteps "${BATCH_STEPS}"
    if [[ "$PHASE2_MODE" == "fixed" ]]; then
        set_config_value MCMC savebackend False
    else
        set_config_value MCMC savebackend True
    fi
    if [[ $FILTER_EXIT -eq 0 ]]; then
        # Use the filtered line list when either Phase 1 filtered it this run,
        # or the user asked for the already-computed list on a Phase 1-skipped
        # run and the file exists.
        if [[ "$SKIP_PHASE1" == true ]]; then
            if [[ "$USE_FILTERED_LIST" == true ]]; then
                if [[ -f "$FILTERED_LIST" ]]; then
                    set_config_value PATHS linelistfile "${FILTERED_LIST}"
                    log_status "Using pre-computed filtered list: ${FILTERED_LIST}"
                    STAR_FILTERED["$STAR"]="pre-computed"
                else
                    # No filtered list means Phase 1 found no bad regions for this
                    # star, so all regions were kept. This is not an error: fall
                    # through to Phase 2 with the default (full) line list already
                    # present in config.ini.
                    log_status "No filtered list found (all regions kept) -- using default line list"
                    STAR_FILTERED["$STAR"]="all-kept"
                fi
            fi
        else
            set_config_value PATHS linelistfile "${FILTERED_LIST}"
        fi
    fi

    # ── Phase 2 ───────────────────────────────────────────────────────────────
    mkdir -p "${OUTPUT_DIR}"
    if ! run_phase2_loop "Phase 2" "${STAR}" "${FOLDER_ID}" "${OUTPUT_DIR}" "${STAR_LOG}" \
            "${PHASE2_MODE}" "${BATCH_STEPS}" "${MAX_BATCHES}"; then
        restore_config
        FAILED_COUNT=$((FAILED_COUNT+1))
        continue
    fi
    CONVERGED_COUNT=$((CONVERGED_COUNT+1))
    STAR_STATUS["$STAR"]="CONVERGED"

    # ── Normfactor check ──────────────────────────────────────────────────────
    if [[ -f "${OUTPUT_DIR}/results.txt" && -f "normFactors.txt" ]]; then
        USED_NF=$(grep "norm_factor" "${OUTPUT_DIR}/results.txt" | awk '{print $NF}')
        NEW_NF=$(awk '{print $2}' "normFactors.txt")
        if normfactor_changed "${OUTPUT_DIR}/results.txt" "normFactors.txt"; then
            log_status "Normfactor changed >20% (used=${USED_NF}, new=${NEW_NF}) -- re-running Phase 2"
            rm -f "${OUTPUT_DIR}/backend.h5"
            run_phase2_loop "NF re-run" "${STAR}" "${FOLDER_ID}" "${OUTPUT_DIR}" "${STAR_LOG}" \
                "${PHASE2_MODE}" "${BATCH_STEPS}" "${MAX_BATCHES}" \
                || log_status "ERROR: NF re-run failed for ${STAR}"
        else
            log_status "Normfactor OK (used=${USED_NF}, new=${NEW_NF}, diff <= 20%)"
        fi
    fi

    restore_config
done

# ── Summary ───────────────────────────────────────────────────────────────────
printf "\n"
printf "══════════════════════════════════════════════════\n"
printf "SUMMARY\n"
printf "Total stars:  %d\n"  "$TOTAL_STARS"
printf "Converged:    %d\n"  "$CONVERGED_COUNT"
printf "Filtered:     %d\n"  "$FILTERED_COUNT"
printf "Failed:       %d\n"  "$FAILED_COUNT"
printf "Total time:   %s\n"  "$(elapsed_hms)"
printf "\n"
printf "%-35s %-12s %s\n" "Star" "Status" "Filtered"
printf "%-35s %-12s %s\n" "----" "------" "--------"
for star_dir in "${STAR_DIRS[@]}"; do
    s="$(basename "$star_dir")"
    printf "%-35s %-12s %s\n" "$s" "${STAR_STATUS[$s]:-FAILED}" "${STAR_FILTERED[$s]:-no}"
done
printf "══════════════════════════════════════════════════\n"

if [[ $FAILED_COUNT -gt 0 ]]; then
    exit 1
fi
