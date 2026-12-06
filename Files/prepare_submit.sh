#!/bin/bash
# Run on the access point before every condor_submit:
#
#     bash Files/prepare_submit.sh [submit_full.sub]
#
# What it does:
#   1. writes VERSION, the git commit of this checkout ("+modified" is added when tracked code
#      differs from that commit). The job sandbox has no .git, so this file is how a result file
#      learns which code wrote it. Set ADEPT_CODE_COMMIT to name the commit yourself.
#   2. checks adept2.conf with the same rules as the job start (Files/config.sh);
#   3. makes sure the replica map exists; a map with only the header line (no replicas) is written
#      when there is none, because every file on transfer_input_files has to exist;
#   4. checks that transfer_input_files names adept2.conf, the replica map and VERSION, and that
#      every listed file exists. A missing per-task resume folder POLYMER_DATA_full/<task> is
#      created empty;
#   5. checks every queued task: its row exists in SMILES.csv, and, when the map lists replicas,
#      that the queued PIDs are in it.
# Prints what will be transferred. Exit status 0: ready to submit. 1: fix the [ERROR] lines first.
#
# The job reads its polymer list from SMILES.csv in this folder and from no other file. To run
# replicas, write the replica list under that name and keep the original list under another:
#     python 3.Analysis/make_replicas.py SMILES_base.csv 5 --out SMILES.csv --map replicas.csv

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root" || exit 1
sub="${1:-submit_full.sub}"
errors=0
err()  { echo "[ERROR] $*"; errors=$((errors + 1)); }
warn() { echo "[WARNING] $*"; }

if [[ ! -f "$sub" ]]; then
    echo "[ERROR] submit file $sub not found in $root"; exit 1
fi

# shellcheck source=Files/config.sh
source "$root/Files/config.sh"
export initial_dir="$root"

# ---- 1. VERSION (never taken from an older VERSION file)
commit="$(_adept_safe "${ADEPT_CODE_COMMIT:-}")"
if [[ -z "$commit" ]]; then commit="$(adept_git_commit "$root")"; fi
printf '%s\n' "$commit" > VERSION
if [[ -z "$commit" ]]; then
    warn "the commit of this checkout could not be found (not a git checkout?); VERSION is empty and result files will not say which code wrote them. Set ADEPT_CODE_COMMIT=<hash> and run this helper again."
elif [[ "$commit" == *+modified ]]; then
    warn "tracked code differs from the last commit; VERSION says $commit"
fi

# ---- 2. adept2.conf
if ! adept_load_config; then errors=$((errors + 1)); fi

# ---- 3. replica map
map="$(_adept_map_path)"
if [[ ! -f "$map" && "${ADEPT_REPLICAS_MAP:-}" == "$ADEPT_DEFAULT_REPLICAS_MAP" ]]; then
    printf 'PID,BASE_PID,REPLICA,SEED\n' > "$map"
    echo "[INFO] wrote an empty replica map (header only): $map"
fi

# ---- 4. transfer list
list="$(sed -n 's/^[[:space:]]*transfer_input_files[[:space:]]*=[[:space:]]*//p' "$sub" | head -n1 | tr -d '\r')"
tasks_file="$(sed -n 's/^[[:space:]]*queue[[:space:]][[:space:]]*task[[:space:]][[:space:]]*from[[:space:]][[:space:]]*//p' "$sub" | head -n1 | tr -d '\r' | sed 's/[[:space:]]*$//')"
if [[ -z "$list" ]]; then err "$sub has no transfer_input_files line"; fi
tasks=""
if [[ -z "$tasks_file" ]]; then
    warn "$sub has no 'queue task from FILE' line; the tasks are not checked"
elif [[ ! -f "$tasks_file" ]]; then
    err "task list $tasks_file (named on the queue line of $sub) not found"
else
    tasks="$(tr -d '\r' < "$tasks_file" | awk 'NF { print $1 }')"
fi
ntasks="$(echo "$tasks" | awk 'NF' | wc -l | tr -d ' ')"

items=()
IFS=',' read -r -a raw_items <<< "$list"
for item in "${raw_items[@]}"; do
    item="$(echo "$item" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')"
    if [[ -n "$item" ]]; then items+=("$item"); fi
done

need="adept2.conf VERSION"
if [[ "${ADEPT_REPLICAS_MAP:-}" != /* ]]; then need="$need ${ADEPT_REPLICAS_MAP:-$ADEPT_DEFAULT_REPLICAS_MAP}"; fi
for f in $need; do
    listed=0
    for item in "${items[@]}"; do
        if [[ "$item" == "$f" ]]; then listed=1; fi
    done
    if (( ! listed )); then
        err "$sub: transfer_input_files does not list $f, so the job would run without it (compare with the submit_full.sub shipped in the repository)"
    fi
done

echo "[INFO] input files of $sub:"
for item in "${items[@]}"; do
    if [[ "$item" == *'$(task)'* ]]; then
        made=0; missing=0
        for t in $tasks; do
            p="${item//\$(task)/$t}"
            if [[ ! -e "$p" ]]; then
                if [[ "$p" == POLYMER_DATA_full/* ]]; then mkdir -p "$p"; made=$((made + 1)); else missing=$((missing + 1)); fi
            fi
        done
        echo "         $item   (one per task, $ntasks tasks; $made empty resume folders created)"
        if (( missing > 0 )); then err "$item: missing for $missing tasks"; fi
    elif [[ -e "$item" ]]; then
        echo "         $item"
    else
        echo "         $item   MISSING"
        err "$item is listed in transfer_input_files but does not exist"
    fi
done

# ---- 5. tasks, PIDs and replica labels
if [[ ! -f SMILES.csv ]]; then
    err "SMILES.csv not found (the job reads its polymer list from this file only)"
elif [[ -n "$tasks" ]]; then
    # PID of every task: task t is line t + 1 of SMILES.csv (line 1 is the header)
    pids="$(echo "$tasks" | awk -F',' 'NR == FNR { want[$1 + 1] = $1; next }
                                        (FNR in want) { gsub(/\r/, "", $1); print $1; seen[FNR] = 1 }
                                        END { for (l in want) if (!(l in seen)) print "" }' - SMILES.csv | sed 's/^$/<no row>/')"
    beyond="$(printf '%s\n' "$pids" | awk '$0 == "<no row>" { n++ } END { print n + 0 }')"
    pids="$(printf '%s\n' "$pids" | awk '$0 != "<no row>"')"
    if (( beyond > 0 )); then err "$beyond of the $ntasks tasks in $tasks_file point beyond the end of SMILES.csv or at an empty PID"; fi
    echo "[INFO] $ntasks tasks from $tasks_file; first PIDs: $(printf '%s\n' "$pids" | awk 'NF' | head -3 | tr '\n' ' ')"
    if [[ -f "$map" ]]; then
        rc=0; rows="$(_adept_map_rows "$map")" || rc=$?
        if (( rc != 0 )); then
            err "replica map $map: the first line must name the columns PID, BASE_PID, REPLICA (and SEED)"
        else
            # one pass: map rows first (text keys), then the queued PIDs
            counts="$( { printf '%s\n' "$rows"; echo "----"; printf '%s\n' "$pids"; } | awk -F'\t' '
                $0 == "----" { second = 1; next }
                !second { if ($1 == "") next; if (($1 in row) && row[$1] != $2) dup[$1] = 1; row[$1] = $2; n++; next }
                $1 == "" { next }
                { if ($1 in row) inmap++; else { notin++; if ($1 ~ /R[0-9]+$/) replike++ }
                  if ($1 in dup) ndup++ }
                END { print n + 0, inmap + 0, notin + 0, replike + 0, ndup + 0 }')"
            read -r maprows inmap notin replike ndup <<< "$counts"
            echo "[INFO] replica map $map: $maprows rows; $inmap of the queued PIDs are in it, $notin are not"
            if (( ndup > 0 )); then
                err "replica map $map: $ndup queued PIDs are listed more than once with different values"
            fi
            if (( replike > 0 )); then
                warn "$replike queued PIDs look like replicas (<PID>R<k>) but are not in the replica map: they would get no replica label and an unseeded build"
            fi
            if (( maprows > 0 && inmap == 0 )); then
                warn "the replica map lists replicas but none of the queued PIDs. Is SMILES.csv the replica list? (make_replicas.py ... --out SMILES.csv)"
            fi
        fi
    fi
fi

echo "[INFO] VERSION: ${commit:-<empty>}"
if (( errors > 0 )); then
    echo "[ERROR] $errors problem(s); do not submit yet"
    exit 1
fi
echo "[OK] ready: condor_submit $sub"
