#!/bin/bash
# run_full_campaign.sh — three-phase BIC-optimal retrieval campaign driver.
#
# Run with --help for full documentation, or --dry-run to preview what a
# given invocation would do without executing anything.
#
# Phase A: full-grid retrieval per star (magFields 0..MAX_B kG, uniform ff)
# Phase B: BIC collapse scan (bic_scan.py) on every Phase A output
# Phase C: BIC-optimal retrieval per star (delegates to run_bic_optimal.sh)

SCRIPT_START=$SECONDS

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
V2_SCRIPT="${SCRIPT_DIR}/run_with_region_filter_v2.sh"
BIC_OPTIMAL_SCRIPT="${SCRIPT_DIR}/run_bic_optimal.sh"
BIC_SCAN_PY="${SCRIPT_DIR}/bic_scan.py"

# ── Defaults ──────────────────────────────────────────────────────────────────
PHASE_A_ID="fullmag_v1"
PHASE_C_ID="bic_optimal_v1"
MAX_B=10
RETRIEVALS_DIR=""
STAR_FILTERS=()          # empty = all stars in the retrievals dir
SKIP_A=0
SKIP_B=0
SKIP_C=0
REDO_A=0
PHASE_C_USE_FILTERED=0
DRY_RUN=0
LIST_STARS=0
PASSTHROUGH=()

usage() {
    cat <<EOF
run_full_campaign.sh — three-phase BIC-optimal magnetic retrieval campaign

SYNOPSIS
    bash run_full_campaign.sh [--retrievals-dir DIR] [OPTIONS] [-- V2-OPTIONS]

DESCRIPTION
    Drives a complete BIC-optimal retrieval campaign over every star
    directory in the retrievals dir (or a subset, see --star):

      Phase A   Full-grid retrieval per star with magFields = 0..MAX_B kG
                (1 kG steps) and uniform fillFactors. Runs the two-phase
                filter+fit machinery of run_with_region_filter_v2.sh.
                Output: <star>/output_<star>_<phase-a-id>/

      Phase B   BIC collapse scan (bic_scan.py) on every Phase A output:
                iteratively drops the highest magnetic component, merges its
                filling factor down, and re-evaluates lnL/BIC. Batch mode
                shares grid-loading overhead across stars. Output:
                bic_scan/{summary.csv, filling_factors.csv, bic_curve.pdf,
                spectra.fits} inside each Phase A folder.

      Phase C   BIC-optimal retrieval: per star, reads the bic_scan result,
                sets magFields = 0..max_B(BIC-min) plus matching
                fillFactors, and re-runs the v2 runner from the pristine
                line list so region filtering is redone against the new
                magnetic grid. Delegated to run_bic_optimal.sh.
                Output: <star>/output_<star>_<phase-c-id>/

PREREQUISITES
    * A Python environment where 'python' can import the asap package
      (e.g. conda activate asap). ASAP 'dev' branch or newer.
    * A retrievals directory: one subdirectory per star, each containing a
      config.ini whose [PATHS] section points at your model grid
      (pathtogrid), observation templates (pathtodata), line list
      (linelistfile) and normFactors file. Only subdirectories containing
      a config.ini are treated as stars.

OPTIONS
    -h, --help            Show this help and exit.
    --retrievals-dir DIR  Directory containing the per-star folders
                          (default: ./06_retrievals in the current working
                          directory).
    --list-stars          List the stars that would be processed, with the
                          current Phase A/B/C completion status, then exit.
    --dry-run             Print what each phase would do (including skip
                          decisions) without running anything.
    --star STAR           Process only this star. May be repeated, or given
                          a comma-separated list (--star gl_410,ds_leo).
    --phase-a-id ID       Output-folder suffix for Phase A   (default: ${PHASE_A_ID})
    --phase-c-id ID       Output-folder suffix for Phase C   (default: ${PHASE_C_ID})
    --max-B KG            Maximum B of the Phase A grid, kG  (default: ${MAX_B})
                          (--max-b is accepted too)
    --skip-phase-a        Skip Phase A entirely.
    --skip-phase-b        Skip Phase B (BIC scan).
    --skip-phase-c        Skip Phase C.
    --redo-phase-a        Re-run Phase A even if its output folder exists.
    --phase-c-use-filtered-list
                          Phase C reuses Phase A's line_list_filtered.txt
                          instead of re-filtering (forwarded to
                          run_bic_optimal.sh only; Phase A is unaffected).

PASSING OPTIONS TO THE UNDERLYING RUNNER
    Anything after '--' (recommended), plus any option this script does not
    recognise itself, is forwarded unchanged to run_with_region_filter_v2.sh
    in BOTH Phase A and Phase C. Common v2 options:
        --batch-steps N       MCMC batch size            (v2 default: 5000)
        --max-batches N       max convergence batches    (v2 default: 10)
        --phase2-mode MODE    convergence | fixed        (v2 default: fixed)
        --threshold N         chi2/N region-filter cut   (v2 default: 50)

RESUMING / RE-RUNNING
    The campaign is safe to re-launch after an interruption:
      * Phase A is skipped for stars whose output folder already exists
        (force with --redo-phase-a).
      * Phase B is skipped for outputs that already have bic_scan/summary.csv
        (delete a star's bic_scan/ folder to redo its scan).
      * Phase C is always attempted; the v2 runner refuses to overwrite an
        existing Phase C output folder — delete it manually to redo a star.
    Each star's config.ini is backed up before editing and restored
    afterwards (also on Ctrl-C / kill).

OUTPUT & LOGS
    All console output is duplicated to
        <retrievals-dir>/logs/run_full_campaign_<a-id>_to_<c-id>_<timestamp>.log
    The v2 runner writes its own per-star logs inside each output folder.

EXAMPLES
    # Preview the campaign for your stars
    bash run_full_campaign.sh --retrievals-dir ~/work/stars --dry-run

    # Full campaign, 10 kG grid, convergence-mode MCMC
    bash run_full_campaign.sh --retrievals-dir ~/work/stars -- \\
        --batch-steps 5000 --phase2-mode convergence

    # Re-run only Phase C for two stars
    bash run_full_campaign.sh --retrievals-dir ~/work/stars \\
        --skip-phase-a --skip-phase-b --star gl_410,ds_leo

    # Check what is already done
    bash run_full_campaign.sh --retrievals-dir ~/work/stars --list-stars

EXIT STATUS
    0  everything requested completed (or was cleanly skipped)
    1  one or more stars failed in Phase A, or Phase B/C reported errors
    2  bad usage / failed preflight checks
EOF
}

err() { echo "ERROR: $*" >&2; }

# ── Argument parsing ──────────────────────────────────────────────────────────
need_value() {  # need_value <flag> <argc-remaining>
    if [[ $2 -le 1 ]]; then err "$1 requires a value (see --help)"; exit 2; fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help)      usage; exit 0 ;;
        --list-stars)   LIST_STARS=1; shift ;;
        --dry-run)      DRY_RUN=1; shift ;;
        --retrievals-dir) need_value "$1" $#; RETRIEVALS_DIR="$2"; shift 2 ;;
        --phase-a-id)   need_value "$1" $#; PHASE_A_ID="$2"; shift 2 ;;
        --phase-c-id)   need_value "$1" $#; PHASE_C_ID="$2"; shift 2 ;;
        --max-B|--max-b) need_value "$1" $#; MAX_B="$2"; shift 2 ;;
        --star)
            need_value "$1" $#
            IFS=',' read -r -a _parts <<< "$2"
            STAR_FILTERS+=("${_parts[@]}")
            shift 2 ;;
        --skip-phase-a) SKIP_A=1; shift ;;
        --skip-phase-b) SKIP_B=1; shift ;;
        --skip-phase-c) SKIP_C=1; shift ;;
        --redo-phase-a) REDO_A=1; shift ;;
        --phase-c-use-filtered-list) PHASE_C_USE_FILTERED=1; shift ;;
        --) shift; PASSTHROUGH+=("$@"); break ;;
        --*)
            # Unrecognised option: forward it (and its value, if any) to the
            # v2 runner. Prefer putting these after '--' to make it explicit.
            echo "note: forwarding unrecognised option '$1' to run_with_region_filter_v2.sh"
            PASSTHROUGH+=("$1")
            if [[ $# -gt 1 && "$2" != --* ]]; then
                PASSTHROUGH+=("$2"); shift
            fi
            shift ;;
        *)
            err "unexpected argument: '$1'"
            err "star names go via --star NAME; v2 runner options go after '--'. See --help."
            exit 2 ;;
    esac
done

# ── Preflight checks ──────────────────────────────────────────────────────────
if ! [[ "$MAX_B" =~ ^[0-9]+$ ]] || (( MAX_B < 1 )); then
    err "--max-B must be a positive integer (got: '$MAX_B')"; exit 2
fi
for id in "$PHASE_A_ID" "$PHASE_C_ID"; do
    if ! [[ "$id" =~ ^[A-Za-z0-9._-]+$ ]]; then
        err "folder id '$id' contains characters unsafe for folder names"; exit 2
    fi
done
if [[ -z "$RETRIEVALS_DIR" ]]; then
    RETRIEVALS_DIR="$(pwd)/06_retrievals"
fi
if [[ ! -d "$RETRIEVALS_DIR" ]]; then
    err "retrievals directory not found: $RETRIEVALS_DIR"
    err "pass --retrievals-dir DIR, or run from a directory containing 06_retrievals/"
    exit 2
fi
RETRIEVALS_DIR="$(cd "$RETRIEVALS_DIR" && pwd)"
for f in "$V2_SCRIPT" "$BIC_OPTIMAL_SCRIPT" "$BIC_SCAN_PY"; do
    if [[ ! -f "$f" ]]; then
        err "required script not found: $f"; exit 2
    fi
done

# ── Collect star directories (only dirs that contain a config.ini) ───────────
STARS=()
if [[ ${#STAR_FILTERS[@]} -gt 0 ]]; then
    for STAR in "${STAR_FILTERS[@]}"; do
        if [[ -d "${RETRIEVALS_DIR}/${STAR}" ]]; then
            STARS+=("$STAR")
        else
            err "star directory not found: ${RETRIEVALS_DIR}/${STAR}"
            err "use --list-stars to see available stars"
            exit 2
        fi
    done
else
    for d in "${RETRIEVALS_DIR}"/*/; do
        [[ -f "$d/config.ini" ]] && STARS+=("$(basename "$d")")
    done
fi

TOTAL_STARS=${#STARS[@]}
if [[ $TOTAL_STARS -eq 0 ]]; then
    err "no star directories (containing config.ini) found in ${RETRIEVALS_DIR}"; exit 2
fi

# ── --list-stars: show per-star completion status and exit ───────────────────
if [[ $LIST_STARS -eq 1 ]]; then
    printf "%d star(s) in %s\n" "$TOTAL_STARS" "$RETRIEVALS_DIR"
    printf "(A = output_*_%s, B = its bic_scan/summary.csv, C = output_*_%s)\n\n" \
        "$PHASE_A_ID" "$PHASE_C_ID"
    printf "  %-20s %-8s %-8s %-8s\n" "star" "phase A" "phase B" "phase C"
    for STAR in "${STARS[@]}"; do
        A_DIR="${RETRIEVALS_DIR}/${STAR}/output_${STAR}_${PHASE_A_ID}"
        C_DIR="${RETRIEVALS_DIR}/${STAR}/output_${STAR}_${PHASE_C_ID}"
        A_ST="-"; B_ST="-"; C_ST="-"
        [[ -d "$A_DIR" ]] && A_ST="done"
        [[ -f "$A_DIR/bic_scan/summary.csv" ]] && B_ST="done"
        [[ -d "$C_DIR" ]] && C_ST="done"
        printf "  %-20s %-8s %-8s %-8s\n" "$STAR" "$A_ST" "$B_ST" "$C_ST"
    done
    exit 0
fi

# ── Environment check (needs an asap-capable python) ─────────────────────────
if [[ $DRY_RUN -eq 0 ]]; then
    if ! python -c "import asap" >/dev/null 2>&1; then
        err "'python' cannot import the 'asap' package."
        err "activate your ASAP environment first, e.g.:  conda activate asap"
        exit 2
    fi
fi

# ── Log setup (skipped for --dry-run) ─────────────────────────────────────────
if [[ $DRY_RUN -eq 0 ]]; then
    LOG_DIR="${RETRIEVALS_DIR}/logs"
    LOG_FILE="${LOG_DIR}/run_full_campaign_${PHASE_A_ID}_to_${PHASE_C_ID}_$(date +%Y-%m-%d_%H-%M-%S).log"
    mkdir -p "${LOG_DIR}"
    exec 1> >(tee -a "${LOG_FILE}")
    exec 2>&1
else
    LOG_FILE="(none — dry run)"
fi

set -euo pipefail

elapsed_hms() {
    local t=$(( SECONDS - SCRIPT_START ))
    printf "%02d:%02d:%02d" "$(( t/3600 ))" "$(( (t%3600)/60 ))" "$(( t%60 ))"
}

# ── Phase A inputs: magFields and uniform fillFactors ─────────────────────────
N_COMP=$(( MAX_B + 1 ))
MAGFIELDS_A=$(python3 -c "print(' '.join(str(i) for i in range($N_COMP)))")
FILLFACTORS_A=$(python3 -c "n=$N_COMP; print(' '.join(f'{1.0/n:.10f}' for _ in range(n)))")

set_config_value() {
    # Usage: set_config_value <section> <key> <value>  (CWD must have config.ini)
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

# Restore the in-flight config.ini backup if we are interrupted mid-star.
CURRENT_BACKUP_PATH=""
CURRENT_CONFIG_PATH=""
restore_inflight_backup() {
    if [[ -n "$CURRENT_BACKUP_PATH" && -f "$CURRENT_BACKUP_PATH" ]]; then
        mv "$CURRENT_BACKUP_PATH" "$CURRENT_CONFIG_PATH"
        echo "restored $CURRENT_CONFIG_PATH from backup after interruption"
    fi
}
trap restore_inflight_backup EXIT

printf "══════════════════════════════════════════════════\n"
printf "Full BIC campaign: %d star(s)%s\n" "$TOTAL_STARS" \
    "$([[ $DRY_RUN -eq 1 ]] && echo '   [DRY RUN — nothing will be executed]')"
printf "  retrievals:     %s\n" "$RETRIEVALS_DIR"
printf "  Phase A id:     %s  (magFields 0..%d at 1 kG, uniform ff=1/%d)\n" \
    "$PHASE_A_ID" "$MAX_B" "$N_COMP"
printf "  Phase C id:     %s  (BIC-optimal magFields + fillFactors)\n" "$PHASE_C_ID"
printf "  skip A/B/C:     %d/%d/%d   redo-A: %d   phase-C-reuse-filtered: %d\n" \
    "$SKIP_A" "$SKIP_B" "$SKIP_C" "$REDO_A" "$PHASE_C_USE_FILTERED"
if [[ ${#PASSTHROUGH[@]} -gt 0 ]]; then
    printf "  v2 passthrough: %s\n" "${PASSTHROUGH[*]}"
fi
printf "  main log:       %s\n" "$LOG_FILE"
printf "══════════════════════════════════════════════════\n"

# ============================================================================
# PHASE A — full MAX_B kG grid retrieval per star
# ============================================================================
PHASEA_OK=()
PHASEA_SKIP=()
PHASEA_FAIL=()

if [[ $SKIP_A -eq 1 ]]; then
    printf "\n[%s] Phase A skipped by --skip-phase-a\n" "$(elapsed_hms)"
else
    printf "\n══════════════════════════════════════════════════\n"
    printf "[%s] Phase A  —  full %d kG grid retrieval per star\n" "$(elapsed_hms)" "$MAX_B"
    printf "══════════════════════════════════════════════════\n"

    STAR_IDX=0
    for STAR in "${STARS[@]}"; do
        STAR_IDX=$(( STAR_IDX + 1 ))
        STAR_DIR="${RETRIEVALS_DIR}/${STAR}"
        OUT_DIR="${STAR_DIR}/output_${STAR}_${PHASE_A_ID}"
        printf "\n[A %02d/%02d | %s] ══ %s ══\n" "$STAR_IDX" "$TOTAL_STARS" "$(elapsed_hms)" "$STAR"

        if [[ -d "$OUT_DIR" && $REDO_A -eq 0 ]]; then
            echo "  SKIP Phase A: ${OUT_DIR} already exists (use --redo-phase-a to force)"
            PHASEA_SKIP+=("$STAR")
            continue
        fi

        if [[ $DRY_RUN -eq 1 ]]; then
            echo "  DRY RUN: would set magFields/fillFactors in ${STAR_DIR}/config.ini and run:"
            echo "    bash ${V2_SCRIPT} --retrievals-dir ${RETRIEVALS_DIR} --star ${STAR} --folder-id ${PHASE_A_ID} ${PASSTHROUGH[*]-}"
            continue
        fi

        pushd "$STAR_DIR" >/dev/null
        BACKUP="config.ini.campaign_backup_$$"
        cp config.ini "$BACKUP"
        CURRENT_BACKUP_PATH="${STAR_DIR}/${BACKUP}"
        CURRENT_CONFIG_PATH="${STAR_DIR}/config.ini"
        set_config_value MAIN magFields "$MAGFIELDS_A"
        set_config_value MAIN fillFactors "$FILLFACTORS_A"
        popd >/dev/null

        echo "  -> ${V2_SCRIPT} --retrievals-dir ${RETRIEVALS_DIR} --star ${STAR} --folder-id ${PHASE_A_ID} ${PASSTHROUGH[*]-}"
        set +e
        bash "$V2_SCRIPT" --retrievals-dir "$RETRIEVALS_DIR" --star "$STAR" \
            --folder-id "$PHASE_A_ID" "${PASSTHROUGH[@]}"
        RC=$?
        set -e

        mv "${STAR_DIR}/${BACKUP}" "${STAR_DIR}/config.ini"
        CURRENT_BACKUP_PATH=""
        CURRENT_CONFIG_PATH=""

        if [[ $RC -eq 0 ]]; then
            echo "  ✓ Phase A done: ${STAR}"
            PHASEA_OK+=("$STAR")
        else
            echo "  ✗ Phase A failed: ${STAR} (v2 exit=${RC})"
            PHASEA_FAIL+=("$STAR")
        fi
    done

    printf "\nPhase A summary: %d ok, %d skipped, %d failed\n" \
        "${#PHASEA_OK[@]}" "${#PHASEA_SKIP[@]}" "${#PHASEA_FAIL[@]}"
fi

# ============================================================================
# PHASE B — BIC scan (batch mode) over all Phase A outputs
# ============================================================================
PHASE_B_WARN=0
if [[ $SKIP_B -eq 1 ]]; then
    printf "\n[%s] Phase B skipped by --skip-phase-b\n" "$(elapsed_hms)"
else
    printf "\n══════════════════════════════════════════════════\n"
    printf "[%s] Phase B  —  BIC scan (batch) on output_*_%s/\n" "$(elapsed_hms)" "$PHASE_A_ID"
    printf "══════════════════════════════════════════════════\n"

    if [[ ${#STAR_FILTERS[@]} -gt 0 ]]; then
        # Per-folder mode for an explicit star selection
        for STAR in "${STARS[@]}"; do
            OUT_DIR="${RETRIEVALS_DIR}/${STAR}/output_${STAR}_${PHASE_A_ID}"
            if [[ ! -d "$OUT_DIR" ]]; then
                echo "  SKIP Phase B: ${OUT_DIR} not found"
                continue
            fi
            if [[ -f "$OUT_DIR/bic_scan/summary.csv" ]]; then
                echo "  SKIP Phase B: ${STAR} already has bic_scan/summary.csv"
                continue
            fi
            echo "  -> python ${BIC_SCAN_PY} ${OUT_DIR}"
            if [[ $DRY_RUN -eq 0 ]]; then
                python "$BIC_SCAN_PY" "$OUT_DIR" \
                    || { echo "  WARN: bic_scan failed for ${STAR}"; PHASE_B_WARN=1; }
            fi
        done
    else
        echo "  -> python ${BIC_SCAN_PY} ${RETRIEVALS_DIR} --suffix ${PHASE_A_ID} --skip-existing"
        if [[ $DRY_RUN -eq 0 ]]; then
            python "$BIC_SCAN_PY" "$RETRIEVALS_DIR" \
                --suffix "$PHASE_A_ID" --skip-existing \
                || { echo "  WARN: one or more bic_scan runs failed (see log)"; PHASE_B_WARN=1; }
        fi
    fi
fi

# ============================================================================
# PHASE C — BIC-optimal retrieval (delegates to run_bic_optimal.sh)
# ============================================================================
PHASE_C_RC=0
if [[ $SKIP_C -eq 1 ]]; then
    printf "\n[%s] Phase C skipped by --skip-phase-c\n" "$(elapsed_hms)"
else
    printf "\n══════════════════════════════════════════════════\n"
    printf "[%s] Phase C  —  BIC-optimal retrieval (folder-id: %s)\n" "$(elapsed_hms)" "$PHASE_C_ID"
    printf "══════════════════════════════════════════════════\n"

    BIC_ARGS_COMMON=(--retrievals-dir "$RETRIEVALS_DIR"
                     --source-suffix "$PHASE_A_ID" --folder-id "$PHASE_C_ID")
    [[ $PHASE_C_USE_FILTERED -eq 1 ]] && BIC_ARGS_COMMON+=(--use-filtered-list)

    run_phase_c() {  # run_phase_c [extra args...]
        local args=("${BIC_ARGS_COMMON[@]}" "$@" "${PASSTHROUGH[@]}")
        echo "  -> ${BIC_OPTIMAL_SCRIPT} ${args[*]}"
        [[ $DRY_RUN -eq 1 ]] && return 0
        set +e
        bash "$BIC_OPTIMAL_SCRIPT" "${args[@]}"
        local rc=$?
        set -e
        if [[ $rc -ne 0 ]]; then
            echo "  WARN: run_bic_optimal.sh exited with code ${rc}"
            PHASE_C_RC=$rc
        fi
    }

    if [[ ${#STAR_FILTERS[@]} -gt 0 ]]; then
        for STAR in "${STARS[@]}"; do
            run_phase_c --star "$STAR"
        done
    else
        run_phase_c
    fi
fi

# ── Final summary ─────────────────────────────────────────────────────────────
printf "\n══════════════════════════════════════════════════\n"
printf "FULL CAMPAIGN %s — total elapsed %s\n" \
    "$([[ $DRY_RUN -eq 1 ]] && echo 'DRY RUN COMPLETE' || echo 'COMPLETE')" "$(elapsed_hms)"
printf "══════════════════════════════════════════════════\n"
if [[ $SKIP_A -eq 0 ]]; then
    printf "  Phase A:  %d ok, %d skipped, %d failed\n" \
        "${#PHASEA_OK[@]}" "${#PHASEA_SKIP[@]}" "${#PHASEA_FAIL[@]}"
    if [[ ${#PHASEA_FAIL[@]} -gt 0 ]]; then
        printf "    failed: %s\n" "${PHASEA_FAIL[*]}"
    fi
fi
printf "  Main log: %s\n" "$LOG_FILE"

if [[ ${#PHASEA_FAIL[@]} -gt 0 || $PHASE_B_WARN -ne 0 || $PHASE_C_RC -ne 0 ]]; then
    exit 1
fi
