#!/bin/bash
# ADEPT2 run configuration: engine, force field, charge scheme and replica bookkeeping.
#
#   adept_load_config            read adept2.conf (or $ADEPT_CONFIG), apply defaults, validate
#   adept_write_run_meta PID     write the run record POLYMER_DATA/RESULTS/run_meta.<PID>.json and
#                                export ADEPT_RUN_META; the analysis scripts copy it into every
#                                result file. Returns 3 when this start does not match the structure
#                                that is already built (see "Frozen identity" below).
#   adept_run_meta_set KEY VALUE add or replace one string key of the current run record
#   adept_code_commit ROOT       the commit of the code in ROOT ("" when it cannot be found)
#
# Rules for adept2.conf and the environment, one way each:
#   - A variable that is set and not empty in the environment wins over the file.
#     A variable that is set but empty counts as not set.
#   - A key given twice in the file: the last line wins, and a WARNING is printed.
#   - One pair of quotes around a value is removed ("replicas.csv" is the same as replicas.csv).
#   - '#' starts a comment anywhere on a line, so a value cannot contain '#'.
#   - KEY= with nothing after it means "use the default".
#
# Replica map (replicas.csv, written by 3.Analysis/make_replicas.py): the columns are found by the
# names in the first line (PID, BASE_PID, REPLICA, SEED), cells are stripped of spaces and quotes,
# and PIDs are compared as exact text ("0012" and "12" are different PIDs). A PID listed twice with
# different values stops the run. The seed of a PID in the map is exported as ADEPT_SEED for the
# structure builder. An ADEPT_SEED given in the environment is used when the map has no seed for
# the PID; when both exist the map wins (one environment seed for a whole queue would give every
# replica the same build).
#
# Frozen identity: once the structure of a PID is built, its base polymer, replica number, seed,
# engine, force field and charge method are fixed. A later start (requeue, resubmission on top of
# an old task store) whose environment, adept2.conf or replica map give other values stops with
# exit status 3 and a table of the differences, because the structure is not rebuilt and its
# results would carry labels it was not built with. ADEPT_META_MISMATCH=keep continues with the
# as-built values instead. The commit the structure was built with stays in "code_commit"; commits
# of later starts are added to the list "code_commit_resumed".

ADEPT_SUPPORTED_ENGINES="lammps"
ADEPT_PLANNED_ENGINES="openmm"
ADEPT_SUPPORTED_FORCE_FIELDS="gaff2"
ADEPT_PLANNED_FORCE_FIELDS="opls-aa openff"
ADEPT_SUPPORTED_CHARGES="GASTEIGER RESP ESP"
ADEPT_CONFIG_KEYS="ADEPT_ENGINE ADEPT_FORCE_FIELD CHARGE_METHOD ADEPT_REPLICAS_MAP"
ADEPT_DEFAULT_REPLICAS_MAP="replicas.csv"
ADEPT_RC_META_MISMATCH=3      # not 85: HTCondor must not take a mismatch for a checkpoint

_adept_in_list() {
    local x="$1" w
    for w in $2; do [[ "$x" == "$w" ]] && return 0; done
    return 1
}

_adept_true() {
    case "$(echo "${1:-0}" | tr '[:upper:]' '[:lower:]')" in
        1|y|yes|true|on) return 0 ;; *) return 1 ;;
    esac
}

# Folder that holds MODEL/, EMD/, RESULTS/ ... of this run (ADEPT_DATA_DIR lets a helper point at a
# finished data set, for example POLYMER_DATA_full/3/POLYMER_DATA).
_adept_data_dir() {
    echo "${ADEPT_DATA_DIR:-${initial_dir:-$PWD}/POLYMER_DATA}"
}

adept_load_config() {
    local conf="${ADEPT_CONFIG:-${initial_dir:-$PWD}/adept2.conf}" line key val n=0 k
    local envkeys=" " seen=" " map
    if [[ -n "${ADEPT_CONFIG:-}" && ! -f "$conf" ]]; then
        echo "[ERROR] ADEPT_CONFIG=$conf not found"; return 1
    fi
    # set and not empty in the environment: wins over the file. Set but empty: treated as not set.
    for k in $ADEPT_CONFIG_KEYS; do
        if [[ -n "${!k:-}" ]]; then
            envkeys="$envkeys$k "
        elif [[ -n "${!k+x}" ]]; then
            unset "$k"
        fi
    done
    if [[ -f "$conf" ]]; then
        while IFS= read -r line || [[ -n "$line" ]]; do
            n=$((n + 1))
            line="${line%%#*}"
            line="${line//$'\r'/}"
            [[ -z "${line//[[:space:]]/}" ]] && continue
            if [[ "$line" != *=* ]]; then
                echo "[ERROR] $conf line $n: expected KEY=VALUE"; return 1
            fi
            key="$(echo "${line%%=*}" | tr -d '[:space:]')"
            val="$(echo "${line#*=}" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')"
            if ! _adept_in_list "$key" "$ADEPT_CONFIG_KEYS"; then
                echo "[ERROR] $conf line $n: unknown key '$key' (allowed: $ADEPT_CONFIG_KEYS)"; return 1
            fi
            case "$val" in
                \"*\") val="${val#\"}"; val="${val%\"}" ;;
                \'*\') val="${val#\'}"; val="${val%\'}" ;;
            esac
            case "$val" in
                *\"*|*\'*)
                    echo "[ERROR] $conf line $n: unbalanced quote in the value of $key (a value cannot contain '#' or a quote)"; return 1 ;;
            esac
            if _adept_in_list "$key" "$seen"; then
                echo "[WARNING] $conf line $n: $key is given more than once; the last line wins ($key=$val)"
            fi
            seen="$seen$key "
            if _adept_in_list "$key" "$envkeys"; then
                continue
            fi
            if [[ -n "$val" ]]; then export "$key=$val"; else unset "$key"; fi
        done < "$conf"
    fi
    export ADEPT_ENGINE="$(echo "${ADEPT_ENGINE:-lammps}" | tr '[:upper:]' '[:lower:]')"
    export ADEPT_FORCE_FIELD="$(echo "${ADEPT_FORCE_FIELD:-gaff2}" | tr '[:upper:]' '[:lower:]')"
    export CHARGE_METHOD="$(echo "${CHARGE_METHOD:-GASTEIGER}" | tr '[:lower:]' '[:upper:]')"
    export ADEPT_REPLICAS_MAP="${ADEPT_REPLICAS_MAP:-$ADEPT_DEFAULT_REPLICAS_MAP}"

    if _adept_in_list "$ADEPT_ENGINE" "$ADEPT_PLANNED_ENGINES"; then
        echo "[ERROR] ADEPT_ENGINE=$ADEPT_ENGINE is planned but not connected to the pipeline yet (supported: $ADEPT_SUPPORTED_ENGINES)"; return 1
    elif ! _adept_in_list "$ADEPT_ENGINE" "$ADEPT_SUPPORTED_ENGINES"; then
        echo "[ERROR] ADEPT_ENGINE=$ADEPT_ENGINE is not a known engine (supported: $ADEPT_SUPPORTED_ENGINES)"; return 1
    fi
    if _adept_in_list "$ADEPT_FORCE_FIELD" "$ADEPT_PLANNED_FORCE_FIELDS"; then
        echo "[ERROR] ADEPT_FORCE_FIELD=$ADEPT_FORCE_FIELD is planned but not available yet (supported: $ADEPT_SUPPORTED_FORCE_FIELDS)"; return 1
    elif ! _adept_in_list "$ADEPT_FORCE_FIELD" "$ADEPT_SUPPORTED_FORCE_FIELDS"; then
        echo "[ERROR] ADEPT_FORCE_FIELD=$ADEPT_FORCE_FIELD is not a known force field (supported: $ADEPT_SUPPORTED_FORCE_FIELDS)"; return 1
    fi
    if ! _adept_in_list "$CHARGE_METHOD" "$ADEPT_SUPPORTED_CHARGES"; then
        echo "[ERROR] CHARGE_METHOD=$CHARGE_METHOD is not supported (supported: $ADEPT_SUPPORTED_CHARGES)"; return 1
    fi
    # The default map name is optional (a run without replicas needs none). A map under any other
    # name was asked for by the user, so its absence stops the run, like a missing ADEPT_CONFIG.
    map="$(_adept_map_path)"
    if [[ ! -f "$map" && "$ADEPT_REPLICAS_MAP" != "$ADEPT_DEFAULT_REPLICAS_MAP" ]]; then
        echo "[ERROR] ADEPT_REPLICAS_MAP=$ADEPT_REPLICAS_MAP not found (looked for $map)"; return 1
    fi
    echo "[INFO] ADEPT2 config: engine=$ADEPT_ENGINE force_field=$ADEPT_FORCE_FIELD charges=$CHARGE_METHOD"
}

_adept_map_path() {
    local map="${ADEPT_REPLICAS_MAP:-$ADEPT_DEFAULT_REPLICAS_MAP}"
    if [[ "$map" != /* ]]; then map="${initial_dir:-$PWD}/$map"; fi
    echo "$map"
}

# _adept_map_rows MAP: one line "PID<TAB>BASE_PID,REPLICA,SEED" per row of the map, cells cleaned.
# The columns are found by the names in the first line. Exit status 2 when that line does not name
# PID, BASE_PID and REPLICA.
_adept_map_rows() {
    awk -v bom="$(printf '\357\273\277')" '
        function clean(s) {
            gsub(/\r/, "", s)
            if (index(s, bom) == 1) s = substr(s, length(bom) + 1)
            gsub(/^[ \t]+|[ \t]+$/, "", s)
            if (s ~ /^".*"$/) s = substr(s, 2, length(s) - 2)
            gsub(/^[ \t]+|[ \t]+$/, "", s)
            return s
        }
        BEGIN { FS = ","; bad = 0 }
        NR == 1 {
            for (i = 1; i <= NF; i++) col[toupper(clean($i))] = i
            if (!("PID" in col) || !("BASE_PID" in col) || !("REPLICA" in col)) { bad = 1; exit }
            next
        }
        {
            pid = clean($(col["PID"]))
            if (pid == "") next
            print pid "\t" clean($(col["BASE_PID"])) "," clean($(col["REPLICA"])) "," (("SEED" in col) ? clean($(col["SEED"])) : "")
        }
        END { if (bad) exit 2 }' "$1"
}

# _adept_map_lookup MAP PID: prints "BASE_PID,REPLICA,SEED" of the row whose PID cell is exactly PID.
# Exit status 0 found, 1 not listed, 2 the first line does not name the columns, 3 listed more than
# once with different values. The two sides of the comparison are joined with "" so that awk
# compares text, never numbers ("0012" and "12" are different PIDs).
_adept_map_lookup() {
    local rows
    rows="$(_adept_map_rows "$1")" || return 2
    printf '%s\n' "$rows" | awk -F'\t' -v p="$2" '
        ($1 "") == (p "") {
            if (found && $2 != first) { dup = 1; exit }
            if (!found) { first = $2; found = 1 }
        }
        END {
            if (dup) exit 3
            if (!found) exit 1
            print first
        }'
}

# _adept_json_get FILE KEY: the text value of "KEY": "value" in a one-object JSON file ("" when the
# file or the key is missing). Enough for the run record and the builder record, whose values are
# plain words and numbers.
_adept_json_get() {
    [[ -f "$1" ]] || return 0
    sed -n 's/.*"'"$2"'": *"\([^"]*\)".*/\1/p' "$1" | head -n1
}

# Characters that are safe inside the JSON text and the sed commands below; anything else is dropped.
_adept_safe() {
    printf '%s' "$1" | tr -cd 'A-Za-z0-9._+:/@=,-'
}

# Short hash of HEAD when ROOT is the top folder of a git work tree, with "+modified" added when
# tracked code differs from that commit. Prints nothing otherwise (a job sandbox has no .git, and a
# copy placed inside some other repository must not report that repository's commit).
adept_git_commit() {
    local root="$1" top c
    command -v git > /dev/null 2>&1 || return 0
    top="$(git -C "$root" rev-parse --show-toplevel 2> /dev/null)" || return 0
    [[ -n "$top" && "$(cd "$top" 2> /dev/null && pwd -P)" == "$(cd "$root" 2> /dev/null && pwd -P)" ]] || return 0
    c="$(git -C "$root" rev-parse --short HEAD 2> /dev/null)" || return 0
    if [[ -n "$(git -C "$root" status --porcelain --untracked-files=no -- Files 1.AmorphousGeneration 2.Simulations 3.Analysis run_adept.sh setup_env.sh 2> /dev/null)" ]]; then
        c="${c}+modified"
    fi
    echo "$c"
}

# $ADEPT_CODE_COMMIT, else the first line of ROOT/VERSION (written by Files/prepare_submit.sh for
# the job sandbox), else git.
adept_code_commit() {
    local root="$1" c="${ADEPT_CODE_COMMIT:-}"
    if [[ -z "$c" && -f "$root/VERSION" ]]; then
        c="$(head -n1 "$root/VERSION" | tr -d '[:space:]')"
    fi
    if [[ -z "$c" ]]; then
        c="$(adept_git_commit "$root")"
    fi
    _adept_safe "$c"
}

# Which CHARGE_METHOD a builder-applied scheme belongs to ("" when it cannot be told).
_adept_charge_family() {
    case "$1" in
        rdkit_gasteiger|gasteiger|zero) echo GASTEIGER ;;
        resp) echo RESP ;;
        esp) echo ESP ;;
        *) echo "" ;;
    esac
}

adept_run_meta_set() {
    local key="$1" val f="${ADEPT_RUN_META:-}" tmp
    val="$(_adept_safe "${2:-}")"
    if [[ -z "$f" || ! -f "$f" ]]; then return 0; fi
    tmp="$f.tmp.$$"
    if grep -q "\"$key\": *\"" "$f"; then
        sed "s|\"$key\": *\"[^\"]*\"|\"$key\": \"$val\"|" "$f" > "$tmp" || { rm -f "$tmp"; return 1; }
    else
        sed "s|}[[:space:]]*\$|, \"$key\": \"$val\"}|" "$f" > "$tmp" || { rm -f "$tmp"; return 1; }
    fi
    mv -f "$tmp" "$f"
}

# Add COMMIT to the list "code_commit_resumed" of the run record FILE (once).
_adept_run_meta_add_resumed() {
    local f="$1" commit="$2" cur tmp
    if [[ -z "$commit" || ! -f "$f" ]]; then return 0; fi
    cur="$(sed -n 's/.*"code_commit_resumed": *\[\([^]]*\)\].*/\1/p' "$f" | head -n1)"
    case "$cur" in *"\"$commit\""*) return 0 ;; esac
    tmp="$f.tmp.$$"
    if grep -q '"code_commit_resumed"' "$f"; then
        sed "s|\"code_commit_resumed\": *\[[^]]*\]|\"code_commit_resumed\": [${cur:+$cur, }\"$commit\"]|" "$f" > "$tmp" || { rm -f "$tmp"; return 1; }
    else
        sed "s|}[[:space:]]*\$|, \"code_commit_resumed\": [\"$commit\"]}|" "$f" > "$tmp" || { rm -f "$tmp"; return 1; }
    fi
    mv -f "$tmp" "$f"
}

adept_write_run_meta() {
    local pid="${1:-}" root="${initial_dir:-$PWD}" data policy
    local map base rep seed seed_src env_seed row rc map_note="" commit out model bm
    local built=0 have_old=0 a_commit="" written="start"
    local a_base="" a_rep="" a_seed="" a_engine="" a_ff="" a_charge=""          # as built
    local k_base=0 k_rep=0 k_seed=0 k_engine=0 k_ff=0 k_charge=0               # 1 = as-built value known
    local s_seed="run record" s_charge="run record" applied fam mism=""

    if [[ -z "$pid" ]]; then
        echo "[ERROR] adept_write_run_meta: no PID (is the task index inside the SMILES list?)"; return 1
    fi
    if [[ ! "$pid" =~ ^[A-Za-z0-9._+-]+$ ]]; then
        echo "[ERROR] PID '$pid' contains characters that cannot be used in file names and records"; return 1
    fi
    policy="$(echo "${ADEPT_META_MISMATCH:-stop}" | tr '[:upper:]' '[:lower:]')"
    case "$policy" in
        stop|keep) ;;
        *) echo "[ERROR] ADEPT_META_MISMATCH=${ADEPT_META_MISMATCH} is not supported (stop or keep)"; return 1 ;;
    esac
    data="$(_adept_data_dir)"

    # ---- 1. what this start asks for: replica labels and seed
    map="$(_adept_map_path)"
    base="$pid"; rep=""; seed=""; seed_src=""
    env_seed="${ADEPT_SEED:-}"
    # a seed exported by an earlier call of this function (another PID in the same shell) is not a user setting
    if [[ "${ADEPT_SEED_SOURCE:-}" == "map" ]]; then env_seed=""; fi
    if [[ -f "$map" ]]; then
        rc=0
        row="$(_adept_map_lookup "$map" "$pid")" || rc=$?
        case $rc in
            0) IFS=',' read -r base rep seed <<< "$row"
               if [[ -z "$base" ]]; then base="$pid"; fi
               if [[ "$base" != "$(_adept_safe "$base")" || "$rep" != "$(_adept_safe "$rep")" ]]; then
                   echo "[ERROR] replica map $map: BASE_PID '$base' or REPLICA '$rep' of $pid contains characters that cannot be used in records"; return 1
               fi
               if [[ -n "$seed" ]]; then seed_src="map"; fi ;;
            1) map_note="PID $pid is not listed in the replica map $map" ;;
            2) echo "[ERROR] replica map $map: the first line must name the columns PID, BASE_PID, REPLICA (and SEED)"; return 1 ;;
            *) echo "[ERROR] replica map $map: PID $pid is listed more than once with different values"; return 1 ;;
        esac
    else
        map_note="replica map $map not found"
    fi
    if [[ -n "$env_seed" ]]; then
        if [[ -z "$seed" ]]; then
            seed="$env_seed"; seed_src="env"
        elif [[ "$seed" != "$env_seed" ]]; then
            echo "[WARNING] ADEPT_SEED=$env_seed from the environment is ignored for $pid: the replica map gives seed $seed"
        fi
    fi
    if [[ -n "$seed" ]] && { [[ ! "$seed" =~ ^[0-9]+$ ]] || [[ "$seed" =~ ^0+$ ]]; }; then
        echo "[ERROR] seed '$seed' for $pid (from the ${seed_src/env/environment}) is not a positive integer; the builder could not apply it"; return 1
    fi

    # ---- 2. commit of the code that runs now
    commit="$(adept_code_commit "$root")"

    # ---- 3. is the structure already built, and with what?
    out="$data/RESULTS/run_meta.${pid}.json"
    model="$data/MODEL/${pid}"; bm="$model/${pid}_builder_meta.json"
    if [[ -f "$model/${pid}_SUCCESS" && -f "$model/amorphous_polymer_${pid}.lmps" ]]; then
        built=1                                             # same test as step_done_apg
    elif [[ -f "$data/OPTIMIZATION/${pid}/${pid}_eq1.data" || -f "$data/OPTIMIZATION/${pid}/${pid}_eq2.data" ]]; then
        built=1                                             # simulations already started from a structure
    elif [[ -d "$data/EMD/${pid}" ]]; then
        built=1                                             # the same, for a data set whose earlier folders were removed
    elif [[ -f "$bm" ]] && ! _adept_true "${DO_APG:-1}"; then
        built=1                                             # builder record present and no rebuild in this start
    fi
    if (( built )); then
        if [[ -f "$out" && "$(_adept_json_get "$out" pid)" == "$pid" ]]; then
            have_old=1
            a_base="$(_adept_json_get "$out" base_pid)";       k_base=1
            a_rep="$(_adept_json_get "$out" replica)";         k_rep=1
            a_seed="$(_adept_json_get "$out" seed)";           k_seed=1
            a_engine="$(_adept_json_get "$out" engine)";       k_engine=1
            a_ff="$(_adept_json_get "$out" force_field)";      k_ff=1
            a_charge="$(_adept_json_get "$out" charge_method)"; k_charge=1
            a_commit="$(_adept_json_get "$out" code_commit)"
        fi
        # The builder's own record is the stronger evidence for the seed and the charges: it was
        # written by the build itself, the run record by the start that launched it.
        if [[ -f "$bm" ]] && grep -q '"seed_applied"' "$bm"; then
            a_seed="$(_adept_json_get "$bm" seed_applied)"; k_seed=1; s_seed="builder record"
        fi
        if [[ -f "$bm" ]]; then
            applied="$(_adept_json_get "$bm" charge_method_applied)"
            fam="$(_adept_charge_family "$applied")"
            if [[ -n "$fam" ]]; then a_charge="$fam"; k_charge=1; s_charge="builder record: $applied"; fi
        fi
        if (( k_base ))   && [[ "$a_base" != "$base" ]];            then mism="$mism base_pid"; fi
        if (( k_rep ))    && [[ "$a_rep" != "$rep" ]];              then mism="$mism replica"; fi
        if (( k_seed ))   && [[ "$a_seed" != "$seed" ]];            then mism="$mism seed"; fi
        if (( k_engine )) && [[ "$a_engine" != "$ADEPT_ENGINE" ]];  then mism="$mism engine"; fi
        if (( k_ff ))     && [[ "$a_ff" != "$ADEPT_FORCE_FIELD" ]]; then mism="$mism force_field"; fi
        if (( k_charge )) && [[ "$a_charge" != "$CHARGE_METHOD" ]]; then mism="$mism charge_method"; fi
    fi

    if [[ -n "$mism" ]]; then
        local tag="[ERROR]" f
        if [[ "$policy" == "keep" ]]; then tag="[WARNING]"; fi
        echo "$tag $pid: the settings of this start do not match the structure that is already built."
        printf '%s   %-14s %-46s %s\n' "$tag" "field" "as built" "this start"
        for f in $mism; do
            case "$f" in
                base_pid)      printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_base'" "'$base'" ;;
                replica)       printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_rep'" "'$rep'" ;;
                seed)          printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_seed' ($s_seed)" "'$seed'" ;;
                engine)        printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_engine'" "'$ADEPT_ENGINE'" ;;
                force_field)   printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_ff'" "'$ADEPT_FORCE_FIELD'" ;;
                charge_method) printf '%s   %-14s %-46s %s\n' "$tag" "$f" "'$a_charge' ($s_charge)" "'$CHARGE_METHOD'" ;;
            esac
        done
        if [[ -n "$map_note" ]]; then echo "$tag   note: $map_note"; fi
        if [[ "$policy" != "keep" ]]; then
            echo "$tag The structure in $model is not rebuilt on a restart, so its results would be"
            echo "$tag labeled with settings it was not built with. Nothing was changed. Choose one:"
            echo "$tag   1. restore the as-built settings (environment line of the submit file, adept2.conf, replica map);"
            echo "$tag   2. start from an empty POLYMER_DATA (and task store) to build again with the new settings;"
            echo "$tag   3. set ADEPT_META_MISMATCH=keep to continue with the as-built settings."
            return "$ADEPT_RC_META_MISMATCH"
        fi
        echo "$tag ADEPT_META_MISMATCH=keep: continuing with the as-built values; the new values are ignored."
        for f in $mism; do
            case "$f" in
                base_pid)      base="$a_base" ;;
                replica)       rep="$a_rep" ;;
                seed)          seed="$a_seed"; seed_src="as_built" ;;
                engine)        export ADEPT_ENGINE="$a_engine" ;;
                force_field)   export ADEPT_FORCE_FIELD="$a_ff" ;;
                charge_method) export CHARGE_METHOD="$a_charge" ;;
            esac
        done
    fi

    # ---- 4. write or keep the record
    mkdir -p "$data/RESULTS"
    if (( built && have_old )); then
        # frozen: the record stays as it is; only a new commit is added to the list of later starts
        if [[ -n "$commit" && "$commit" != "$a_commit" ]]; then
            _adept_run_meta_add_resumed "$out" "$commit" || echo "[WARNING] could not update code_commit_resumed in $out"
        fi
        echo "[INFO] run record kept (structure already built): $out"
    else
        local build_commit="$commit" extra=""
        if (( built )); then
            # A structure without a run record: built before the record existed, or the record was lost.
            written="after_build"; build_commit=""
            if [[ -n "$commit" ]]; then extra=", \"code_commit_resumed\": [\"$commit\"]"; fi
            echo "[WARNING] $pid: the structure is already built but has no run record; the labels of this start are recorded and cannot be checked against the build"
        fi
        printf '{"pid": "%s", "base_pid": "%s", "replica": "%s", "seed": "%s", "engine": "%s", "force_field": "%s", "charge_method": "%s", "code_commit": "%s", "seed_source": "%s", "record_written": "%s"%s}\n' \
            "$pid" "$base" "$rep" "$seed" "$ADEPT_ENGINE" "$ADEPT_FORCE_FIELD" "$CHARGE_METHOD" \
            "$build_commit" "$seed_src" "$written" "$extra" > "$out.tmp.$$" && mv -f "$out.tmp.$$" "$out"
        echo "[INFO] run settings written to $out"
    fi

    export ADEPT_BASE_PID="$base" ADEPT_REPLICA="$rep" ADEPT_SEED="$seed" ADEPT_SEED_SOURCE="$seed_src"
    export ADEPT_CODE_COMMIT="$commit" ADEPT_RUN_META="$out" ADEPT_RUN_META_PID="$pid"

    # ---- 5. things the log should say out loud
    if [[ -n "$map_note" && -z "$rep" && "$pid" =~ R[0-9]+$ ]]; then
        if [[ -n "$seed" ]]; then
            echo "[WARNING] $map_note, but $pid looks like a replica made by make_replicas.py: it gets no replica label (base polymer = $pid)"
        else
            echo "[WARNING] $map_note, but $pid looks like a replica made by make_replicas.py: it gets no replica label (base polymer = $pid) and the builder runs unseeded"
        fi
    fi
    if [[ -z "$commit" ]]; then
        echo "[WARNING] code commit unknown (no ADEPT_CODE_COMMIT, no VERSION file, no git): result files will not say which code wrote them. Run Files/prepare_submit.sh before condor_submit."
    fi
    echo "[INFO] run identity: pid=$pid base_pid=$base replica=${rep:-none} seed=${seed:-none}${seed_src:+ ($seed_src)} commit=${commit:-unknown}"
}
