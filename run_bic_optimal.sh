#!/bin/bash
# run_bic_optimal.sh — per star, read the BIC-optimal magnetic-component count
# from a previous run's bic_scan output, write the corresponding magFields +
# fillFactors into config.ini, and invoke run_with_region_filter_v2.sh.
# Run with --help for full documentation.

SCRIPT_START=$SECONDS

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
V2_SCRIPT="${SCRIPT_DIR}/run_with_region_filter_v2.sh"

# ── Defaults ──────────────────────────────────────────────────────────────────
SOURCE_SUFFIX="fullmag_v1"
FOLDER_ID="bic_optimal_v1"
STAR_FILTER=""
RETRIEVALS_DIR=""
SKIP_DIAG=false
SKIP_FULL=false
USE_FILTERED_LIST=false
PASSTHROUGH=()

usage() {
    cat <<EOF
run_bic_optimal.sh — BIC-optimal retrieval wrapper

SYNOPSIS
    bash run_bic_optimal.sh [--retrievals-dir DIR] [OPTIONS] [-- V2-OPTIONS]

DESCRIPTION
    Per star:
      1. Locate <star>/output_<star>_<source-suffix>/bic_scan/{summary.csv,
         filling_factors.csv} (produced by bic_scan.py). Skip if missing.
      2. Find the minimum-BIC row -> iteration, max_B_kG.
      3. Read the collapsed filling factors at that iteration (renormalised
         to sum to 1).
      4. Back up config.ini, write magFields = 0..max_B and the matching
         fillFactors.
      5. Invoke run_with_region_filter_v2.sh --star <star> --folder-id <id>
         so region filtering is redone against the new magnetic grid.
      6. Restore config.ini from backup.

OPTIONS
    -h, --help              Show this help and exit.
    --retrievals-dir DIR    Directory containing the per-star folders
                            (default: ./06_retrievals in the current working
                            directory). Forwarded to the v2 runner.
    --source-suffix SUFFIX  Read bic_scan output from
                            output_<star>_<SUFFIX>/    (default: ${SOURCE_SUFFIX})
    --folder-id ID          Output folder suffix passed to v2
                                                       (default: ${FOLDER_ID})
    --star STAR             Restrict to one star       (default: all stars)
    --skip-diag             Skip Phase 1 (diagnostic run + filter check).
    --skip-full             Skip Phase 2 (full MCMC retrieval).
    --use-filtered-list     Use each star's existing line_list_filtered.txt
                            for Phase 2 (implies --skip-diag; stars without
                            one fall back to their default line list).

    Anything after '--' (recommended), plus any unrecognised option, is
    forwarded unchanged to run_with_region_filter_v2.sh.

EXAMPLES
    bash run_bic_optimal.sh --retrievals-dir ~/work/stars --star gl_410
    bash run_bic_optimal.sh --folder-id bic_optimal_v2 -- --batch-steps 5000

EXIT STATUS
    0 = all attempted stars succeeded;  2 = one or more stars failed
EOF
}

err() { echo "ERROR: $*" >&2; }

# ── Argument parsing ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --retrievals-dir)
            [[ $# -gt 1 ]] || { err "--retrievals-dir requires a value"; exit 1; }
            RETRIEVALS_DIR="$2"; shift 2 ;;
        --source-suffix)
            [[ $# -gt 1 ]] || { err "--source-suffix requires a value"; exit 1; }
            SOURCE_SUFFIX="$2"; shift 2 ;;
        --folder-id)
            [[ $# -gt 1 ]] || { err "--folder-id requires a value"; exit 1; }
            FOLDER_ID="$2"; shift 2 ;;
        --star)
            [[ $# -gt 1 ]] || { err "--star requires a value"; exit 1; }
            STAR_FILTER="$2"; shift 2 ;;
        --skip-diag)
            SKIP_DIAG=true; shift ;;
        --skip-full)
            SKIP_FULL=true; shift ;;
        --use-filtered-list)
            USE_FILTERED_LIST=true; SKIP_DIAG=true; shift ;;
        --) shift; PASSTHROUGH+=("$@"); break ;;
        --*)
            echo "note: forwarding unrecognised option '$1' to run_with_region_filter_v2.sh"
            PASSTHROUGH+=("$1")
            if [[ $# -gt 1 && "$2" != --* ]]; then
                PASSTHROUGH+=("$2"); shift
            fi
            shift ;;
        *)
            err "unexpected argument: '$1'"
            err "star names go via --star NAME; v2 options go after '--'. See --help."
            exit 1 ;;
    esac
done

if [[ "$SKIP_DIAG" == true && "$SKIP_FULL" == true ]]; then
    err "--skip-diag and --skip-full together leave nothing to run"
    exit 1
fi

# Forward phase-skip flags to v2
V2_SKIP_FLAGS=()
[[ "$SKIP_DIAG" == true ]] && V2_SKIP_FLAGS+=(--skip-phase1)
[[ "$SKIP_FULL" == true ]] && V2_SKIP_FLAGS+=(--skip-phase2)
[[ "$USE_FILTERED_LIST" == true ]] && V2_SKIP_FLAGS+=(--use-filtered-list)

if [[ ! -f "$V2_SCRIPT" ]]; then
    err "v2 script not found at $V2_SCRIPT"
    exit 1
fi

# ── Resolve retrievals dir ────────────────────────────────────────────────────
if [[ -z "$RETRIEVALS_DIR" ]]; then
    RETRIEVALS_DIR="$(pwd)/06_retrievals"
fi
if [[ ! -d "$RETRIEVALS_DIR" ]]; then
    err "retrievals directory not found: $RETRIEVALS_DIR"
    err "pass --retrievals-dir DIR, or run from a directory containing 06_retrievals/"
    exit 1
fi
RETRIEVALS_DIR="$(cd "$RETRIEVALS_DIR" && pwd)"

# ── Log setup ─────────────────────────────────────────────────────────────────
LOG_DIR="${RETRIEVALS_DIR}/logs"
LOG_FILE="${LOG_DIR}/run_bic_optimal_${FOLDER_ID}_$(date +%Y-%m-%d_%H-%M-%S).log"
mkdir -p "${LOG_DIR}"
exec 1> >(tee -a "${LOG_FILE}")
exec 2>&1

set -euo pipefail

elapsed_hms() {
    local t=$(( SECONDS - SCRIPT_START ))
    printf "%02d:%02d:%02d" "$(( t/3600 ))" "$(( (t%3600)/60 ))" "$(( t%60 ))"
}

# ── Python helpers (embedded) ─────────────────────────────────────────────────
# Reads bic_scan outputs, prints four lines on stdout:
#   line 1: magFields (space-separated ints)
#   line 2: fillFactors (space-separated floats)
#   line 3: max_B_kG
#   line 4: BIC-min iteration index
read -r -d '' BIC_EXTRACT_PY <<'EOF' || true
import csv, sys
summary_file, ff_file = sys.argv[1], sys.argv[2]
with open(summary_file) as f:
    rows = list(csv.DictReader(f))
best = min(rows, key=lambda r: float(r['BIC']))
it = int(best['iteration'])
with open(ff_file) as f:
    ff_rows = list(csv.DictReader(f))
col = f'iter_{it}'
bs, ffs = [], []
for row in ff_rows:
    v = row[col]
    if v == '' or v.lower() == 'nan':
        continue
    bs.append(int(float(row['B_kG'])))
    ffs.append(float(v))
## Renormalise (results.txt was rounded to 4 decimals)
s = sum(ffs)
if s > 0:
    ffs = [v / s for v in ffs]
print(' '.join(str(b) for b in bs))
print(' '.join(f'{v:.6f}' for v in ffs))
print(int(float(best['max_B_kG'])))
print(it)
EOF

# Writes a single <section>.<key>=<value> into config.ini (in CWD).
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

# ── Collect star directories (only dirs that contain a config.ini) ───────────
STARS=()
if [[ -n "$STAR_FILTER" ]]; then
    if [[ -d "${RETRIEVALS_DIR}/${STAR_FILTER}" ]]; then
        STARS+=("$STAR_FILTER")
    else
        echo "ERROR: star directory not found: ${RETRIEVALS_DIR}/${STAR_FILTER}"
        exit 1
    fi
else
    for d in "${RETRIEVALS_DIR}"/*/; do
        [[ -f "$d/config.ini" ]] && STARS+=("$(basename "$d")")
    done
fi

TOTAL_STARS=${#STARS[@]}

if [[ $TOTAL_STARS -eq 0 ]]; then
    echo "ERROR: no star directories (containing config.ini) found in ${RETRIEVALS_DIR}"
    exit 1
fi

printf "══════════════════════════════════════════════════\n"
printf "BIC-optimal retrieval wrapper: %d stars\n" "$TOTAL_STARS"
printf "  retrievals:    %s\n" "$RETRIEVALS_DIR"
printf "  source-suffix: %s\n" "$SOURCE_SUFFIX"
printf "  folder-id:     %s\n" "$FOLDER_ID"
printf "  v2 script:     %s\n" "$V2_SCRIPT"
printf "  skip-diag:     %s\n" "$SKIP_DIAG"
printf "  skip-full:     %s\n" "$SKIP_FULL"
printf "  use-filtered:  %s\n" "$USE_FILTERED_LIST"
if [[ ${#PASSTHROUGH[@]} -gt 0 ]]; then
    printf "  passthrough:   %s\n" "${PASSTHROUGH[*]}"
fi
printf "  main log:      %s\n" "$LOG_FILE"
printf "══════════════════════════════════════════════════\n"

SKIPPED=()
PROCESSED=()
FAILED=()

declare -A STAR_MAX_B
declare -A STAR_STATUS

STAR_IDX=0
for STAR in "${STARS[@]}"; do
    STAR_IDX=$(( STAR_IDX + 1 ))
    STAR_DIR="${RETRIEVALS_DIR}/${STAR}"
    SOURCE_OUTPUT="${STAR_DIR}/output_${STAR}_${SOURCE_SUFFIX}"
    BIC_DIR="${SOURCE_OUTPUT}/bic_scan"
    SUMMARY_CSV="${BIC_DIR}/summary.csv"
    FF_CSV="${BIC_DIR}/filling_factors.csv"

    printf "\n[%02d/%02d | %s] ══ %s ══\n" "$STAR_IDX" "$TOTAL_STARS" "$(elapsed_hms)" "$STAR"

    if [[ ! -f "$SUMMARY_CSV" || ! -f "$FF_CSV" ]]; then
        echo "  SKIP: missing bic_scan output under ${BIC_DIR}"
        SKIPPED+=("$STAR")
        STAR_STATUS["$STAR"]="SKIPPED"
        continue
    fi

    # Extract BIC-optimal config
    mapfile -t BIC_OUT < <(python3 -c "$BIC_EXTRACT_PY" "$SUMMARY_CSV" "$FF_CSV")
    if [[ ${#BIC_OUT[@]} -lt 4 ]]; then
        echo "  ERROR: failed to parse bic_scan for ${STAR}"
        FAILED+=("${STAR} (extract failed)")
        STAR_STATUS["$STAR"]="FAILED"
        continue
    fi
    MAGFIELDS="${BIC_OUT[0]}"
    FILLFACTORS="${BIC_OUT[1]}"
    MAX_B="${BIC_OUT[2]}"
    BIC_ITER="${BIC_OUT[3]}"
    STAR_MAX_B["$STAR"]="$MAX_B"

    echo "  BIC-min iter=${BIC_ITER}  max_B=${MAX_B} kG"
    echo "  magFields   = ${MAGFIELDS}"
    echo "  fillFactors = ${FILLFACTORS}"

    # Backup and modify config.ini (v2 will snapshot this AFTER our edits, so
    # we need our own backup to restore the pristine state afterwards).
    pushd "$STAR_DIR" >/dev/null
    BACKUP="config.ini.bic_optimal_backup_$$"
    cp config.ini "$BACKUP"
    set_config_value MAIN magFields "$MAGFIELDS"
    set_config_value MAIN fillFactors "$FILLFACTORS"
    popd >/dev/null

    # Invoke v2 for this star. Turn off -e around it so a star failure doesn't
    # abort the whole campaign; restore config regardless.
    echo "  -> ${V2_SCRIPT} --retrievals-dir ${RETRIEVALS_DIR} --star ${STAR} --folder-id ${FOLDER_ID} ${V2_SKIP_FLAGS[*]-} ${PASSTHROUGH[*]-}"
    set +e
    bash "$V2_SCRIPT" \
        --retrievals-dir "$RETRIEVALS_DIR" \
        --star "$STAR" \
        --folder-id "$FOLDER_ID" \
        "${V2_SKIP_FLAGS[@]}" \
        "${PASSTHROUGH[@]}"
    RC=$?
    set -e

    mv "${STAR_DIR}/${BACKUP}" "${STAR_DIR}/config.ini"

    if [[ $RC -eq 0 ]]; then
        PROCESSED+=("$STAR")
        STAR_STATUS["$STAR"]="OK"
        echo "  ✓ DONE: ${STAR}"
    else
        FAILED+=("${STAR} (v2 exit=${RC})")
        STAR_STATUS["$STAR"]="FAILED"
        echo "  ✗ FAIL: ${STAR} (v2 exit=${RC})"
    fi
done

# ── Summary ───────────────────────────────────────────────────────────────────
printf "\n══════════════════════════════════════════════════\n"
printf "SUMMARY\n"
printf "Total stars: %d\n" "$TOTAL_STARS"
printf "Processed:   %d\n" "${#PROCESSED[@]}"
printf "Skipped:     %d\n" "${#SKIPPED[@]}"
printf "Failed:      %d\n" "${#FAILED[@]}"
printf "Elapsed:     %s\n" "$(elapsed_hms)"
printf "\n"
printf "%-30s %-10s %-8s\n" "Star" "Status" "max_B_kG"
printf "%-30s %-10s %-8s\n" "----" "------" "--------"
for STAR in "${STARS[@]}"; do
    printf "%-30s %-10s %-8s\n" \
        "$STAR" \
        "${STAR_STATUS[$STAR]:-UNKNOWN}" \
        "${STAR_MAX_B[$STAR]:-n/a}"
done
printf "══════════════════════════════════════════════════\n"

if [[ ${#FAILED[@]} -gt 0 ]]; then
    exit 2
fi
