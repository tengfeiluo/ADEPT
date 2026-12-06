#!/bin/bash
# Write the ADEPT2 result files of finished runs from their saved NPT records. No job, no
# simulation, and no analysis is redone.
#
#     bash Files/backfill_results.sh [--force] POLYMER_DATA_DIR [PID ...]
#
# for example, on the access point, for every finished task:
#     for d in POLYMER_DATA_full/*/POLYMER_DATA; do bash Files/backfill_results.sh "$d"; done
#
# For every PID (default: every PID with POLYMER_DATA_DIR/EMD/<PID>/<PID>_npt_properties.dat) it
# writes POLYMER_DATA_DIR/STRUCTURE/<PID>/<PID>_KFLUCT.result.json and <PID>_DENSITY.result.json.
# Nothing else is written: the structure analysis, the older KFLUCT files (<PID>_KFLUCT_result.dat,
# <PID>_kfluct.json, ...) and the RESULTS tables stay as they are.
#
#   - Result files that are already usable are kept. --force rewrites them (for example after a
#     change of the statistics code).
#   - Run labels come from POLYMER_DATA_DIR/RESULTS/run_meta.<PID>.json, which is used as it is.
#     A run without that record (finished before the record existed) gets one from the current
#     settings (environment, adept2.conf, replica map), marked "record_written": "after_build",
#     with a WARNING: those labels cannot be checked against the build.
#
# Needs Python with numpy and scipy (the pipeline's environment; set ADEPT_PYTHON to choose one).
# The same thing inside a job: DO_STRUCT=1 with the other toggles at 0 (adds missing result
# files), plus DO_RESULT_BACKFILL=1 to rewrite existing ones.
# Exit status: 0 when every PID ends with usable result files, 1 otherwise.

force=0
if [[ "${1:-}" == "--force" ]]; then force=1; shift; fi
if [[ $# -lt 1 || ! -d "${1:-}" ]]; then
    echo "Usage: bash Files/backfill_results.sh [--force] POLYMER_DATA_DIR [PID ...]"; exit 1
fi
export ADEPT_CODE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export ADEPT_DATA_DIR="$(cd "$1" && pwd)"; shift
export initial_dir="$ADEPT_CODE_DIR"
agent_checkpoint_log() { :; }
# shellcheck source=Files/checkpoint.sh
source "$ADEPT_CODE_DIR/Files/checkpoint.sh"
# shellcheck source=Files/config.sh
source "$ADEPT_CODE_DIR/Files/config.sh"

if [[ $# -gt 0 ]]; then
    pids="$*"
else
    pids=""
    for f in "$ADEPT_DATA_DIR"/EMD/*/*_npt_properties.dat; do
        [[ -f "$f" ]] || continue
        pids="$pids $(basename "$(dirname "$f")")"
    done
fi
if [[ -z "${pids// /}" ]]; then
    echo "[ERROR] no NPT record under $ADEPT_DATA_DIR/EMD"; exit 1
fi

config_loaded=0; failed=0; n=0
for pid in $pids; do
    n=$((n + 1))
    if ! adept_results_expected "$pid"; then
        echo "[WARN] $pid: no NPT record ($ADEPT_DATA_DIR/EMD/$pid/${pid}_npt_properties.dat); skipped"
        failed=$((failed + 1)); continue
    fi
    if (( ! force )) && adept_results_ok "$pid"; then
        echo "[SKIP] $pid: result files already usable"; continue
    fi
    rec="$ADEPT_DATA_DIR/RESULTS/run_meta.${pid}.json"
    if [[ -f "$rec" && "$(_adept_json_get "$rec" pid)" == "$pid" ]]; then
        export ADEPT_RUN_META="$rec" ADEPT_RUN_META_PID="$pid"
    else
        if (( ! config_loaded )); then
            adept_load_config || exit 1
            config_loaded=1
        fi
        if ! DO_APG=0 adept_write_run_meta "$pid"; then
            echo "[WARN] $pid: no run record could be written; skipped"
            failed=$((failed + 1)); continue
        fi
    fi
    mkdir -p "$ADEPT_DATA_DIR/STRUCTURE/$pid"
    (
        cd "$ADEPT_DATA_DIR/STRUCTURE/$pid" || exit 1
        for prop in $ADEPT_RESULT_PROPS; do
            if (( force )) || ! adept_result_usable "$pid" "$prop" > /dev/null 2>&1; then
                adept_write_result "$pid" "$prop" || true
            fi
        done
    )
    if adept_report_results "$pid"; then
        echo "[OK] $pid: result files written"
    else
        failed=$((failed + 1))
    fi
done
echo "[INFO] $n runs, $failed without usable result files"
if (( failed > 0 )); then exit 1; fi
exit 0
