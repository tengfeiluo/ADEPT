#!/bin/bash
# ADEPT2 run configuration: engine, force field, charge scheme and replica bookkeeping.
#
#   adept_load_config            read adept2.conf (or $ADEPT_CONFIG), apply defaults, validate
#   adept_write_run_meta PID     write POLYMER_DATA/RESULTS/run_meta.<PID>.json and export
#                                ADEPT_RUN_META; the analysis scripts copy it into every result file
#
# Environment variables win over the file. Supported choices are listed once, here.

ADEPT_SUPPORTED_ENGINES="lammps"
ADEPT_PLANNED_ENGINES="openmm"
ADEPT_SUPPORTED_FORCE_FIELDS="gaff2"
ADEPT_PLANNED_FORCE_FIELDS="opls-aa openff"
ADEPT_SUPPORTED_CHARGES="GASTEIGER RESP ESP"
ADEPT_CONFIG_KEYS="ADEPT_ENGINE ADEPT_FORCE_FIELD CHARGE_METHOD ADEPT_REPLICAS_MAP"

_adept_in_list() {
    local x="$1" w
    for w in $2; do [[ "$x" == "$w" ]] && return 0; done
    return 1
}

adept_load_config() {
    local conf="${ADEPT_CONFIG:-${initial_dir:-$PWD}/adept2.conf}" line key val n=0
    if [[ -n "${ADEPT_CONFIG:-}" && ! -f "$conf" ]]; then
        echo "[ERROR] ADEPT_CONFIG=$conf not found"; return 1
    fi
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
            if [[ -z "${!key+x}" ]]; then
                export "$key=$val"
            fi
        done < "$conf"
    fi
    export ADEPT_ENGINE="$(echo "${ADEPT_ENGINE:-lammps}" | tr '[:upper:]' '[:lower:]')"
    export ADEPT_FORCE_FIELD="$(echo "${ADEPT_FORCE_FIELD:-gaff2}" | tr '[:upper:]' '[:lower:]')"
    export CHARGE_METHOD="$(echo "${CHARGE_METHOD:-GASTEIGER}" | tr '[:lower:]' '[:upper:]')"
    export ADEPT_REPLICAS_MAP="${ADEPT_REPLICAS_MAP:-replicas.csv}"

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
    echo "[INFO] ADEPT2 config: engine=$ADEPT_ENGINE force_field=$ADEPT_FORCE_FIELD charges=$CHARGE_METHOD"
}

adept_write_run_meta() {
    local pid="$1" root="${initial_dir:-$PWD}" map base rep seed row commit out
    map="$ADEPT_REPLICAS_MAP"
    [[ "$map" != /* ]] && map="$root/$map"
    base="$pid"; rep=""; seed=""
    if [[ -f "$map" ]]; then
        row="$(awk -F',' -v p="$pid" 'NR > 1 { gsub(/\r/, ""); if ($1 == p) { print $2 "," $3 "," $4; exit } }' "$map")"
        if [[ -n "$row" ]]; then
            IFS=',' read -r base rep seed <<< "$row"
        fi
    fi
    commit="${ADEPT_CODE_COMMIT:-}"
    if [[ -z "$commit" && -f "$root/VERSION" ]]; then
        commit="$(head -n1 "$root/VERSION" | tr -d '[:space:]')"
    fi
    if [[ -z "$commit" ]] && command -v git > /dev/null 2>&1; then
        commit="$(git -C "$root" rev-parse --short HEAD 2> /dev/null || true)"
    fi
    export ADEPT_BASE_PID="$base" ADEPT_REPLICA="$rep" ADEPT_SEED="$seed" ADEPT_CODE_COMMIT="$commit"
    mkdir -p "$root/POLYMER_DATA/RESULTS"
    out="$root/POLYMER_DATA/RESULTS/run_meta.${pid}.json"
    printf '{"pid": "%s", "base_pid": "%s", "replica": "%s", "seed": "%s", "engine": "%s", "force_field": "%s", "charge_method": "%s", "code_commit": "%s"}\n' \
        "$pid" "$base" "$rep" "$seed" "$ADEPT_ENGINE" "$ADEPT_FORCE_FIELD" "$CHARGE_METHOD" "$commit" > "$out"
    export ADEPT_RUN_META="$out"
    echo "[INFO] run settings written to $out"
}
