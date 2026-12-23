#!/bin/bash
# Tests of the pipeline glue: run_adept.sh, Files/*.sh and the structure builders, run for real.
#
#     bash tests/test_pipeline_glue.sh [section ...]
#
# Sections (default: all): builder handoff restart fit results backfill entry submit emd pid
#
# What is real and what is not. Every start runs the repository's run_adept.sh in a scratch copy
# ("sandbox") with /bin/bash. The builder scripts APG_gas.py / APG_qm.py / APG_resp.py are the real
# ones, executed by tests/builder_fakes/run_real_apg.py with stand-ins for pysimm and RDKit (see
# the README there). No MD stage runs: the EMD output is a synthetic NPT record, and the two
# analysis scripts that need real snapshots (calc_structure.py, calc_FFV.py) are one-line stubs in
# the sandbox. calc_Kfluct.py, calc_series.py, update_structure.py and adept_stats.py are real.
# Needs python3 with numpy and scipy; nothing else.
#
# Prints PASS/FAIL per check and "ALL PASS" as the last line; the exit status is the number of
# failed checks.

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY3="$(command -v python3)"
FAKES="$root/tests/builder_fakes"
work="$(mktemp -d)"; work="$(cd "$work" && pwd -P)"
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/home" "$work/tmp" "$work/shims"
fails=0
sections="${*:-builder handoff restart fit results backfill entry submit emd pid}"
want() { case " $sections " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }

# ---------------------------------------------------------------- helpers
ok()    { echo "PASS  $1"; }
bad()   { echo "FAIL  $1${2:+ :: $2}"; fails=$((fails + 1)); }
eq()    { if [[ "$2" == "$3" ]]; then ok "$1"; else bad "$1" "got '$2', expected '$3'"; fi; }
ne()    { if [[ "$2" != "$3" ]]; then ok "$1"; else bad "$1" "got '$2' (must differ)"; fi; }
has()   { if grep -qF -- "$3" "$2" 2> /dev/null; then ok "$1"; else bad "$1" "'$3' not in $(basename "$2")"; fi; }
hasnt() { if [[ -f "$2" ]] && ! grep -qF -- "$3" "$2"; then ok "$1"; else bad "$1" "'$3' found in $(basename "$2") (or file missing)"; fi; }
isfile() { if [[ -f "$2" ]]; then ok "$1"; else bad "$1" "missing $2"; fi; }
nofile() { if [[ ! -e "$2" ]]; then ok "$1"; else bad "$1" "still there: $2"; fi; }
# jget FILE KEY[.KEY...]: a value from a JSON file ("<none>" when the file or key is missing)
jget() {
    "$PY3" -B -c '
import json, sys
try:
    d = json.load(open(sys.argv[1]))
    for k in sys.argv[2].split("."):
        d = d[k]
    print(json.dumps(d) if isinstance(d, (dict, list)) else ("null" if d is None else d))
except Exception:
    print("<none>")' "$1" "$2"
}
sum_of() { cat "$@" 2> /dev/null | cksum; }
usable() { "$PY3" -B "$root/Files/check_result.py" "$1" > /dev/null 2>&1; }

# macOS stand-ins for the three GNU commands run_adept.sh uses for its log lines
cat > "$work/shims/date" <<'EOF'
#!/bin/bash
args=(); for a in "$@"; do [[ "$a" == "-Is" ]] && a="-Iseconds"; args+=("$a"); done
exec /bin/date "${args[@]}"
EOF
cat > "$work/shims/find" <<'EOF'
#!/bin/bash
args=(); skip=0
for a in "$@"; do
  if [[ $skip -eq 1 ]]; then skip=0; continue; fi
  if [[ "$a" == "-printf" ]]; then skip=1; continue; fi
  args+=("$a")
done
exec /usr/bin/find "${args[@]}"
EOF
printf '#!/bin/bash\necho 4\n' > "$work/shims/nproc"
chmod +x "$work/shims/"*

# synthetic NPT record in the layout of 2.Simulations/lammps_emd.in: T E P V rho, 0.1 ps per row
mk_npt() {  # OUT MEAN_DENSITY SEED [ROWS]
    "$PY3" -B - "$1" "$2" "$3" "${4:-20000}" <<'EOF'
import sys
import numpy as np
from scipy.signal import lfilter
out, mean, seed, n = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
phi, sd = 0.98, 0.004
dens = mean + lfilter([1.0], [1.0, -phi], rng.normal(0, sd * np.sqrt(1 - phi * phi), n))
vol = 60000.0 * mean / dens
T = 300 + rng.normal(0, 3, n); E = -5000 + rng.normal(0, 40, n); P = rng.normal(0, 300, n)
np.savetxt(out, np.c_[T, E, P, vol, dens], fmt="%.6f")
EOF
}
mk_npt "$work/npt_a.dat" 1.01 1
mk_npt "$work/npt_b.dat" 1.04 2

# setup_env.sh takes the runtime of the ADEPT container (/opt/conda/envs/polymer-workflow) before
# the one unpacked in the sandbox. Inside the container that would put the real python, pysimm and
# RDKit in front of the stand-ins below, so the sandbox copy of setup_env.sh looks for the
# container runtime at a path that does not exist. Everything else in the script is unchanged.
sbx_setup_env() {  # SANDBOX
    sed 's#/opt/conda/envs/polymer-workflow/bin/python#/nonexistent/adept-test/bin/python#' "$root/setup_env.sh" > "$1/setup_env.sh"
}

# a sandbox: the parts of the repository a job uses, plus the test stand-ins
mk_sbx() {
    local d="$1"
    rm -rf "$d"; mkdir -p "$d/.adept_env/bin" "$d/container"
    cp -R "$root/Files" "$root/1.AmorphousGeneration" "$root/3.Analysis" "$d/"
    cp "$root/run_adept.sh" "$root/adept2.conf" "$d/"
    sbx_setup_env "$d"
    cp "$root/container/fix_libint.sh" "$d/container/"
    cat > "$d/.adept_env/bin/python" <<EOF
#!/bin/bash
case "\$(basename "\${1:-}")" in
    APG_gas.py|APG_qm.py|APG_resp.py) exec "$PY3" -B "$FAKES/run_real_apg.py" "\$@" ;;
esac
exec "$PY3" -B -W ignore "\$@"
EOF
    chmod +x "$d/.adept_env/bin/python"
    # the two analysis scripts that need real snapshots
    printf 'import sys\nopen(f"{sys.argv[1]}_QPEAK_result.dat", "w").write("1.23\\n")\n' > "$d/3.Analysis/calc_structure.py"
    printf 'pass\n' > "$d/3.Analysis/calc_FFV.py"
    printf 'PID,SMILES\nP1R1,*CC*\nP1R2,*CC*\n0012,*CC*\n12,*CC*\n' > "$d/SMILES.csv"
    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$d/replicas.csv"
}
# put a finished EMD stage in place (the MD stages are not run here)
put_emd() {  # SANDBOX PID RECORD
    mkdir -p "$1/POLYMER_DATA/EMD/$2"
    echo stub > "$1/POLYMER_DATA/EMD/$2/eq2_1.data"
    cp "$3" "$1/POLYMER_DATA/EMD/$2/$2_npt_properties.dat"
}
# start SANDBOX LOG [VAR=VALUE ...]: one execution of run_adept.sh (task $TASK, default 1); sets RC
OFF="DO_OPT=0 DO_MONO_ELECTRONIC=0 DO_DC=0 DO_TC=0 DO_TG=0 DO_VISC=0 DO_EMD=0"
TASK=1
start() {
    local d="$1" log="$2"; shift 2
    ( cd "$d" && env -i PATH="$work/shims:/usr/bin:/bin" HOME="$work/home" TMPDIR="$work/tmp" $OFF "$@" \
        /bin/bash ./run_adept.sh "$TASK" ) > "$log" 2>&1
    RC=$?
}
first_draw() { "$PY3" -B -c "import random; random.seed($1); print(f'{random.random():.12f}')"; }

# ================================================================ builder
# Contract C1: the builder record says which charge scheme was really applied; the real scripts.
if want builder; then
    echo "--- builder: applied charge scheme and seed in the builder record (real APG scripts)"
    b="$work/builder"; mkdir -p "$b"; cp -R "$root/1.AmorphousGeneration" "$b/"
    printf 'PID,SMILES\nB1,*CC*\nB2,*CC*\nB3,*CC*\nB4,*CC*\nB5,*CC*\nB6,*CC*\nB7,*CC*\n' > "$b/SMILES.csv"
    apg() {  # SCRIPT PID [VAR=VALUE ...]
        local s="$1" p="$2"; shift 2
        ( cd "$b/1.AmorphousGeneration" && env -i PATH="/usr/bin:/bin" "$@" "$PY3" -B "$FAKES/run_real_apg.py" "$s" "$p" 1 ) > "$b/$p.log" 2>&1
    }
    bm() { echo "$b/POLYMER_DATA/MODEL/$1/$1_builder_meta.json"; }
    apg APG_gas.py B1 ADEPT_SEED=111
    eq "APG_gas.py default: charge_method_applied = rdkit_gasteiger" "$(jget "$(bm B1)" charge_method_applied)" "rdkit_gasteiger"
    eq "APG_gas.py: every charge stage is recorded" "$(jget "$(bm B1)" charge_by_stage)" '{"monomer": "rdkit_gasteiger", "terminator": "rdkit_gasteiger", "terminated_polymer": "rdkit_gasteiger"}'
    eq "APG_gas.py: existing keys unchanged (force_field_used, seed_applied)" "$(jget "$(bm B1)" force_field_used) $(jget "$(bm B1)" seed_applied)" "gaff2 111"
    apg APG_gas.py B2 APG_CHARGE_METHOD=gasteiger
    eq "APG_gas.py with pysimm Gasteiger: charge_method_applied = gasteiger" "$(jget "$(bm B2)" charge_method_applied)" "gasteiger"
    apg APG_gas.py B3 APG_CHARGE_METHOD=gasteiger APG_CHARGE_FALLBACK=zero FAKE_CHARGE_FAIL=1
    eq "APG_gas.py: a fallback to zero charges is visible (charge_method_applied = zero)" "$(jget "$(bm B3)" charge_method_applied)" "zero"
    isfile "APG_gas.py: the fallback build still succeeds" "$b/POLYMER_DATA/MODEL/B3/B3_SUCCESS"
    apg APG_gas.py B4 APG_CHARGE_METHOD=zero
    eq "APG_gas.py with APG_CHARGE_METHOD=zero: charge_method_applied = zero" "$(jget "$(bm B4)" charge_method_applied)" "zero"
    apg APG_gas.py B5 FAKE_CHARGE_FAIL=1
    nofile "APG_gas.py: failed charges without fallback give no SUCCESS marker" "$b/POLYMER_DATA/MODEL/B5/B5_SUCCESS"
    nofile "APG_gas.py: and no builder record" "$(bm B5)"
    apg APG_qm.py B6 ADEPT_CHARGE_SCHEME=ESP ADEPT_SEED=222
    eq "APG_qm.py ESP: charge_method_applied = esp, seed applied" "$(jget "$(bm B6)" charge_method_applied) $(jget "$(bm B6)" seed_applied)" "esp 222"
    apg APG_resp.py B7 ADEPT_SEED=333
    eq "APG_resp.py: charge_method_applied = resp, seed applied" "$(jget "$(bm B7)" charge_method_applied) $(jget "$(bm B7)" seed_applied)" "resp 333"
    # Fix of the comments that promised a repeatable build (pipeline-seeding/F8)
    hasnt "apg_meta.py no longer says the seed 'fixes the build'" "$root/1.AmorphousGeneration/apg_meta.py" "this fixes the build"
    has "apg_meta.py says a same-seed build is not promised to repeat" "$root/1.AmorphousGeneration/apg_meta.py" "not a promise of the same structure"
fi

# ================================================================ handoff
# replicas.csv -> ADEPT_SEED -> builder -> seed_applied, through run_adept.sh (pipeline-seeding/F4).
if want handoff; then
    echo "--- handoff: the seed of the replica map reaches the real builder"
    s="$work/handoff"; mk_sbx "$s"
    # a map in which P1R10 comes before P1R1: a lookup by prefix would take the wrong row
    printf 'PID,BASE_PID,REPLICA,SEED\nP1R10,P1,10,1010\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$s/replicas.csv"
    start "$s" "$work/h1.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    eq "build of P1R1: exit 0" "$RC" "0"
    m="$s/POLYMER_DATA/MODEL/P1R1"
    eq "builder record: seed_applied is the map's seed of P1R1 (not of P1R10)" "$(jget "$m/P1R1_builder_meta.json" seed_applied)" "111"
    has "the structure was packed with Python's random seeded with 111" "$m/amorphous_polymer_P1R1.lmps" "packing draws: $(first_draw 111)"
    has "log: builder seeded with ADEPT_SEED=111" "$work/h1.log" "builder seeded with ADEPT_SEED=111"
    eq "run record: seed 111, replica 1, base P1" "$(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" seed) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" replica) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" base_pid)" "111 1 P1"
    TASK=2 start "$s" "$work/h2.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=RESP ADEPT_CODE_COMMIT=c1
    TASK=1
    m2="$s/POLYMER_DATA/MODEL/P1R2"
    eq "RESP build of P1R2 (APG_qm.py): seed 222 applied, charges resp" "$(jget "$m2/P1R2_builder_meta.json" seed_applied) $(jget "$m2/P1R2_builder_meta.json" charge_method_applied)" "222 resp"
    has "P1R2 was packed with seed 222" "$m2/amorphous_polymer_P1R2.lmps" "packing draws: $(first_draw 222)"
    # an ADEPT_SEED from the environment survives when the PID is not in the map (pipeline-seeding/F7)
    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\n' > "$s/replicas.csv"
    TASK=3 start "$s" "$work/h3.log" DO_APG=1 DO_STRUCT=0 ADEPT_SEED=4242 ADEPT_CODE_COMMIT=c1
    TASK=1
    eq "PID not in the map: the environment's ADEPT_SEED=4242 reaches the builder" "$(jget "$s/POLYMER_DATA/MODEL/0012/0012_builder_meta.json" seed_applied)" "4242"
    eq "and is recorded with its source" "$(jget "$s/POLYMER_DATA/RESULTS/run_meta.0012.json" seed) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.0012.json" seed_source)" "4242 env"
fi

# ================================================================ restart
# A later start must not relabel a built structure (pipeline-seeding/F1).
if want restart; then
    echo "--- restart: the identity of a built structure is frozen"
    s="$work/restart"; mk_sbx "$s"
    rm_="$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json"
    start "$s" "$work/r1.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    eq "start 1 (build, Gasteiger, seed 111): exit 0" "$RC" "0"
    built_sum="$(sum_of "$s/POLYMER_DATA/MODEL/P1R1/amorphous_polymer_P1R1.lmps" "$s/POLYMER_DATA/MODEL/P1R1/P1R1_builder_meta.json")"
    rec1="$(cat "$rm_" 2> /dev/null)"
    put_emd "$s" P1R1 "$work/npt_a.dat"
    cp -R "$s/POLYMER_DATA" "$work/store_after_build"      # for the resubmission route below

    start "$s" "$work/r2.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=RESP ADEPT_CODE_COMMIT=c1
    eq "restart with CHARGE_METHOD=RESP: stops with exit 3 (not 0, not the checkpoint code 85)" "$RC" "3"
    has "the error names the field with both values" "$work/r2.log" "charge_method  'GASTEIGER'"
    has "... and the new value" "$work/r2.log" "'RESP'"
    eq "the run record is untouched" "$(cat "$rm_" 2> /dev/null)" "$rec1"
    nofile "no result file was written under the wrong label" "$s/POLYMER_DATA/STRUCTURE/P1R1/P1R1_DENSITY.result.json"

    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,999\nP1R2,P1,2,222\n' > "$s/replicas.csv"
    start "$s" "$work/r3.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    eq "restart with another seed in the map: exit 3" "$RC" "3"
    has "the error shows as-built seed 111 against 999" "$work/r3.log" "seed           '111'"
    has "... this start's seed" "$work/r3.log" "'999'"

    rm -f "$s/replicas.csv"
    start "$s" "$work/r4.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    eq "restart with the replica map removed: exit 3 (not empty labels)" "$RC" "3"
    has "the error names replica" "$work/r4.log" "replica        '1'"
    has "the error names base_pid" "$work/r4.log" "base_pid       'P1'"
    has "the error says the map was not found" "$work/r4.log" "replicas.csv not found"
    eq "the run record is still the as-built one" "$(cat "$rm_" 2> /dev/null)" "$rec1"

    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,999\nP1R2,P1,2,222\n' > "$s/replicas.csv"
    start "$s" "$work/r5.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=RESP ADEPT_META_MISMATCH=keep ADEPT_CODE_COMMIT=c1
    eq "ADEPT_META_MISMATCH=keep: exit 0" "$RC" "0"
    has "keep prints a WARNING" "$work/r5.log" "[WARNING] ADEPT_META_MISMATCH=keep: continuing with the as-built values"
    d="$s/POLYMER_DATA/STRUCTURE/P1R1/P1R1_DENSITY.result.json"
    eq "keep: the result file carries the as-built labels" "$(jget "$d" meta.charge_method) $(jget "$d" meta.seed) $(jget "$d" meta.replica) $(jget "$d" meta.base_pid)" "GASTEIGER 111 1 P1"
    eq "keep: the built structure and its record are untouched" "$(sum_of "$s/POLYMER_DATA/MODEL/P1R1/amorphous_polymer_P1R1.lmps" "$s/POLYMER_DATA/MODEL/P1R1/P1R1_builder_meta.json")" "$built_sum"

    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$s/replicas.csv"
    rm -rf "$s/POLYMER_DATA/STRUCTURE"; rm -f "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv"
    start "$s" "$work/r6.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    eq "unchanged restart: exit 0" "$RC" "0"
    hasnt "unchanged restart: no WARNING" "$work/r6.log" "[WARNING]"
    hasnt "unchanged restart: no ERROR" "$work/r6.log" "[ERROR]"
    eq "unchanged restart: run record byte-identical" "$(cat "$rm_" 2> /dev/null)" "$rec1"
    eq "unchanged restart: result labels as built" "$(jget "$d" meta.charge_method) $(jget "$d" meta.seed) $(jget "$d" meta.seed_applied)" "GASTEIGER 111 111"
    # Contract C1, other side: adept_stats.py copies charge_method_applied from the builder record
    # into every result file. Checked only when the adept_stats.py next to this test does that.
    if grep -q 'charge_method_applied' "$root/3.Analysis/adept_stats.py"; then
        eq "result file carries the charge scheme the builder applied (contract C1)" "$(jget "$d" meta.charge_method_applied)" "rdkit_gasteiger"
    else
        echo "SKIP  contract C1: 3.Analysis/adept_stats.py here does not copy charge_method_applied into result files yet"
    fi

    start "$s" "$work/r7.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c2
    eq "restart with newer code: exit 0" "$RC" "0"
    eq "code_commit stays the commit of the build" "$(jget "$rm_" code_commit)" "c1"
    eq "the later commit is listed in code_commit_resumed" "$(jget "$rm_" code_commit_resumed)" '["c2"]'
    start "$s" "$work/r8.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c2
    eq "the same later commit is listed once" "$(jget "$rm_" code_commit_resumed)" '["c2"]'

    # resubmission on top of an old task store: the store's record must win over the new settings
    s2="$work/resubmit"; mk_sbx "$s2"
    mkdir -p "$s2/POLYMER_DATA_full/1"; cp -R "$work/store_after_build" "$s2/POLYMER_DATA_full/1/POLYMER_DATA"
    start "$s2" "$work/r9.log" DO_APG=1 DO_STRUCT=1 CHARGE_METHOD=ESP ADEPT_CODE_COMMIT=c1
    eq "resubmission over a Gasteiger task store with CHARGE_METHOD=ESP: exit 3" "$RC" "3"
    has "the error names the as-built charges" "$work/r9.log" "charge_method  'GASTEIGER'"
    eq "the record restored from the store is the as-built one" "$(cat "$s2/POLYMER_DATA/RESULTS/run_meta.P1R1.json" 2> /dev/null)" "$rec1"

    # not built yet: new values are simply taken
    s3="$work/notbuilt"; mk_sbx "$s3"
    start "$s3" "$work/r10.log" DO_APG=0 DO_STRUCT=0 CHARGE_METHOD=GASTEIGER ADEPT_CODE_COMMIT=c1
    start "$s3" "$work/r11.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=RESP ADEPT_CODE_COMMIT=c1
    eq "settings changed before any build: exit 0, new values taken" "$RC $(jget "$s3/POLYMER_DATA/RESULTS/run_meta.P1R1.json" charge_method)" "0 RESP"
    eq "... and the build used them" "$(jget "$s3/POLYMER_DATA/MODEL/P1R1/P1R1_builder_meta.json" charge_method_applied)" "resp"
fi

# ================================================================ results
# A failed producer must not leave an old result file in place, and the step is retried
# (result-io-cli/F3). The DENSITY producer fails on a record whose last row is cut short;
# the KFLUCT producer fails on a record that is too short.
if want results; then
    echo "--- results: stale result files, retry, invalid results"
    s="$work/results"; mk_sbx "$s"
    st="$s/POLYMER_DATA/STRUCTURE/P1R1"; rec="$s/POLYMER_DATA/EMD/P1R1/P1R1_npt_properties.dat"
    status="$s/checkpoint_status.1.txt"
    start "$s" "$work/s0.log" DO_APG=1 DO_STRUCT=0 ADEPT_CODE_COMMIT=c1
    put_emd "$s" P1R1 "$work/npt_a.dat"
    start "$s" "$work/s1.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    d1="$(jget "$st/P1R1_DENSITY.result.json" value)"; k1="$(jget "$st/P1R1_KFLUCT.result.json" value)"
    eq "first structure step: exit 0, both result files usable, step marked done" \
       "$RC $(usable "$st/P1R1_DENSITY.result.json" && echo ok) $(usable "$st/P1R1_KFLUCT.result.json" && echo ok) $(grep '^struct=' "$status")" "0 ok ok struct=yes"
    legacy_sum="$(sum_of "$st/P1R1_KFLUCT_result.dat" "$st/P1R1_KFLUCT_SHORT_result.dat" "$st/P1R1_kfluct.json" "$st/P1R1_kfluct_window.dat" "$s/POLYMER_DATA/RESULTS/KFLUCT_MD.csv" "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv")"

    start "$s" "$work/s2.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    has "a finished structure step is skipped at the next start" "$work/s2.log" "[SKIP] Structure analysis already complete for P1R1"

    # the record changes (density 3% higher) and its last row is cut to 4 fields: calc_series.py fails
    sed '$ s/ [^ ]*$//' "$work/npt_b.dat" > "$rec"
    start "$s" "$work/s3.log" DO_APG=1 DO_STRUCT=1 DO_RESULT_BACKFILL=1 ADEPT_CODE_COMMIT=c1
    eq "DENSITY producer fails: the job itself still ends normally" "$RC" "0"
    nofile "DENSITY producer failed: the earlier DENSITY result file is gone" "$st/P1R1_DENSITY.result.json"
    ne "KFLUCT was rewritten from the new record" "$(jget "$st/P1R1_KFLUCT.result.json" value)" "$k1"
    has "the log says the result file is not usable" "$work/s3.log" "P1R1_DENSITY.result.json is not usable"
    eq "the structure step is not marked done" "$(grep '^struct=' "$status")" "struct=no"
    eq "the older KFLUCT files and the tables were not rewritten" "$(sum_of "$st/P1R1_KFLUCT_result.dat" "$st/P1R1_KFLUCT_SHORT_result.dat" "$st/P1R1_kfluct.json" "$st/P1R1_kfluct_window.dat" "$s/POLYMER_DATA/RESULTS/KFLUCT_MD.csv" "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv")" "$legacy_sum"

    # record repaired: the next plain start retries, and only the missing file
    cp "$work/npt_b.dat" "$rec"
    k3_sum="$(sum_of "$st/P1R1_KFLUCT.result.json")"
    start "$s" "$work/s4.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    has "next start retries the result files without redoing the structure analysis" "$work/s4.log" "structure analysis already complete, not redone"
    d4="$(jget "$st/P1R1_DENSITY.result.json" value)"
    eq "DENSITY is now the value of the record on disk (1.04, was 1.01)" "$(printf '%.2f %.2f' "$d1" "$d4" 2> /dev/null)" "1.01 1.04"
    eq "the usable KFLUCT file was left alone" "$(sum_of "$st/P1R1_KFLUCT.result.json")" "$k3_sum"
    eq "the structure step is marked done again" "$(grep '^struct=' "$status")" "struct=yes"

    # a record that is too short for calc_Kfluct.py (it needs 2000 rows) but long enough for calc_series.py
    head -1500 "$work/npt_a.dat" > "$rec"
    start "$s" "$work/s5.log" DO_APG=1 DO_STRUCT=1 DO_RESULT_BACKFILL=1 ADEPT_CODE_COMMIT=c1
    nofile "KFLUCT producer failed: the earlier KFLUCT result file is gone" "$st/P1R1_KFLUCT.result.json"
    eq "the structure step is not marked done" "$(grep '^struct=' "$status")" "struct=no"

    # the same in the full path (structure analysis not complete): old result files must not survive
    cp "$work/npt_a.dat" "$rec"
    start "$s" "$work/s6.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    eq "repaired: both usable again" "$(usable "$st/P1R1_DENSITY.result.json" && echo ok) $(usable "$st/P1R1_KFLUCT.result.json" && echo ok)" "ok ok"
    rm -f "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv"                       # forces the whole structure step
    sed '$ s/ [^ ]*$//' "$work/npt_b.dat" | head -1500 > "$rec"; tail -1 "$work/npt_b.dat" | cut -d' ' -f1-4 >> "$rec"
    start "$s" "$work/s7.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    nofile "full structure step, both producers fail: no old KFLUCT result file left" "$st/P1R1_KFLUCT.result.json"
    nofile "full structure step, both producers fail: no old DENSITY result file left" "$st/P1R1_DENSITY.result.json"
    eq "the structure step is not marked done although the QPEAK row is back" "$(grep -c '^P1R1,' "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv") $(grep '^struct=' "$status")" "1 struct=no"

    # an invalid result: NaN in the density column. Written to contract C3: the result file is
    # either absent or not usable ("valid": false, or a null value with the code before C3).
    awk 'NR == 5000 { $5 = "nan" } { print }' "$work/npt_a.dat" > "$rec"
    start "$s" "$work/s8.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    if usable "$st/P1R1_DENSITY.result.json"; then bad "NaN in the density record: the DENSITY result is not usable"; else ok "NaN in the density record: the DENSITY result is not usable"; fi
    eq "... and the step stays open" "$(grep '^struct=' "$status")" "struct=no"
    cp "$work/npt_a.dat" "$rec"
    start "$s" "$work/s9.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    eq "after the record is repaired the next start finishes the step" "$(usable "$st/P1R1_DENSITY.result.json" && echo ok) $(grep '^struct=' "$status")" "ok struct=yes"

    # the checker itself
    c="$work/chk"; mkdir -p "$c"
    echo '{"schema": "adept2-result-1", "pid": "A", "property": "DENSITY", "value": 1.0}' > "$c/old.json"
    echo '{"schema": "adept2-result-1", "pid": "A", "property": "DENSITY", "value": 1.0, "valid": true}' > "$c/new.json"
    echo '{"schema": "adept2-result-1", "pid": "A", "property": "DENSITY", "value": null, "valid": false}' > "$c/invalid.json"
    echo '{"schema": "adept2-result-1", "pid": "A", "property": "DENSITY", "value": 1.0, "valid": false}' > "$c/flagged.json"
    echo '{"schema": "adept2-result-1", "pid": "A", "property": "DENSITY", "value": null}' > "$c/null.json"
    echo '{"schema": "other", "pid": "A", "property": "DENSITY", "value": 1.0}' > "$c/schema.json"
    echo 'not json' > "$c/text.json"
    chk() { "$PY3" -B "$root/Files/check_result.py" "$@" > /dev/null 2>&1 && echo usable || echo not; }
    eq "check_result.py: a file written before the key 'valid' existed is usable" "$(chk "$c/old.json" A DENSITY)" "usable"
    eq "check_result.py: valid true" "$(chk "$c/new.json" A DENSITY)" "usable"
    eq "check_result.py: valid false, null value, wrong schema, not JSON, missing file" \
       "$(chk "$c/invalid.json") $(chk "$c/flagged.json") $(chk "$c/null.json") $(chk "$c/schema.json") $(chk "$c/text.json") $(chk "$c/none.json")" "not not not not not not"
    eq "check_result.py: a file of another PID or property is not usable" "$(chk "$c/new.json" B DENSITY) $(chk "$c/new.json" A KFLUCT)" "not not"
fi

# ================================================================ backfill
# A data set finished before the result files existed gets them without redoing the analysis.
if want backfill; then
    echo "--- backfill: result files for a finished data set"
    s="$work/backfill"; mk_sbx "$s"
    old_set() {  # DATA_DIR PID: what a run finished before ADEPT2 phase 1 left behind
        local d="$1" p="$2"
        mkdir -p "$d/MODEL/$p" "$d/EMD/$p" "$d/STRUCTURE/$p" "$d/RESULTS"
        echo ok > "$d/MODEL/$p/${p}_SUCCESS"; echo structure > "$d/MODEL/$p/amorphous_polymer_$p.lmps"
        cp "$work/npt_a.dat" "$d/EMD/$p/${p}_npt_properties.dat"
        echo "3.21" > "$d/STRUCTURE/$p/${p}_KFLUCT_result.dat"; echo '{"old": true}' > "$d/STRUCTURE/$p/${p}_kfluct.json"
        printf 'PID,SMILES,QPEAK\n%s,*CC*,1.23\n' "$p" > "$d/RESULTS/QPEAK_MD.csv"
        printf 'PID,SMILES,KFLUCT\n%s,*CC*,3.21\n' "$p" > "$d/RESULTS/KFLUCT_MD.csv"
    }
    old_set "$s/POLYMER_DATA" P1R1
    st="$s/POLYMER_DATA/STRUCTURE/P1R1"
    keep_sum="$(sum_of "$st/P1R1_KFLUCT_result.dat" "$st/P1R1_kfluct.json" "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv" "$s/POLYMER_DATA/RESULTS/KFLUCT_MD.csv")"
    start "$s" "$work/b1.log" DO_APG=0 DO_STRUCT=1 ADEPT_CODE_COMMIT=c9
    eq "finished data set, DO_STRUCT=1 only: exit 0 and both result files usable" \
       "$RC $(usable "$st/P1R1_DENSITY.result.json" && echo ok) $(usable "$st/P1R1_KFLUCT.result.json" && echo ok)" "0 ok ok"
    eq "the structure analysis, the older KFLUCT files and the tables were not touched" "$(sum_of "$st/P1R1_KFLUCT_result.dat" "$st/P1R1_kfluct.json" "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv" "$s/POLYMER_DATA/RESULTS/KFLUCT_MD.csv")" "$keep_sum"
    eq "no other file appeared in the STRUCTURE folder" "$(ls -A "$st" | sort | tr '\n' ' ')" "P1R1_DENSITY.result.json P1R1_KFLUCT.result.json P1R1_KFLUCT_result.dat P1R1_kfluct.json "
    has "a structure without a run record gets a WARNING" "$work/b1.log" "already built but has no run record"
    eq "its run record says it was written after the build, with the commit under code_commit_resumed" \
       "$(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" record_written) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" code_commit)/$(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" code_commit_resumed)" 'after_build /["c9"]'

    # the helper for the access point, on a task-store folder
    t="$s/POLYMER_DATA_full/7/POLYMER_DATA"; old_set "$t" P1R2
    echo '{"pid": "P1R2", "base_pid": "P1", "replica": "2", "seed": "222", "engine": "lammps", "force_field": "gaff2", "charge_method": "ESP", "code_commit": "c0"}' > "$t/RESULTS/run_meta.P1R2.json"
    rec_sum="$(sum_of "$t/RESULTS/run_meta.P1R2.json")"
    tt="$t/STRUCTURE/P1R2"
    keep2="$(sum_of "$tt/P1R2_KFLUCT_result.dat" "$tt/P1R2_kfluct.json" "$t/RESULTS/QPEAK_MD.csv" "$t/RESULTS/KFLUCT_MD.csv")"
    ( cd "$s" && env -i PATH="/usr/bin:/bin" ADEPT_PYTHON="$s/.adept_env/bin/python" /bin/bash Files/backfill_results.sh "$t" ) > "$work/b2.log" 2>&1
    eq "Files/backfill_results.sh on a task store: exit 0, both result files usable" \
       "$? $(usable "$tt/P1R2_DENSITY.result.json" && echo ok) $(usable "$tt/P1R2_KFLUCT.result.json" && echo ok)" "0 ok ok"
    eq "the labels come from the store's run record, which is not rewritten" \
       "$(jget "$tt/P1R2_KFLUCT.result.json" meta.charge_method) $(jget "$tt/P1R2_DENSITY.result.json" meta.replica) $(sum_of "$t/RESULTS/run_meta.P1R2.json")" "ESP 2 $rec_sum"
    eq "nothing else in the task store changed" "$(sum_of "$tt/P1R2_KFLUCT_result.dat" "$tt/P1R2_kfluct.json" "$t/RESULTS/QPEAK_MD.csv" "$t/RESULTS/KFLUCT_MD.csv") $(ls -A "$tt" | wc -l | tr -d ' ')" "$keep2 4"
    before="$(sum_of "$tt/P1R2_DENSITY.result.json")"
    ( cd "$s" && env -i PATH="/usr/bin:/bin" ADEPT_PYTHON="$s/.adept_env/bin/python" /bin/bash Files/backfill_results.sh "$t" ) > "$work/b3.log" 2>&1
    has "a second run keeps usable result files" "$work/b3.log" "[SKIP] P1R2: result files already usable"
    echo '{"schema": "adept2-result-1", "pid": "P1R2", "property": "DENSITY", "value": 9.99, "units": "g/cm3"}' > "$tt/P1R2_DENSITY.result.json"
    ( cd "$s" && env -i PATH="/usr/bin:/bin" ADEPT_PYTHON="$s/.adept_env/bin/python" /bin/bash Files/backfill_results.sh --force "$t" P1R2 ) > "$work/b4.log" 2>&1
    eq "--force rewrites an existing result file from the record" "$(sum_of "$tt/P1R2_DENSITY.result.json")" "$before"
fi

# ================================================================ entry
# Entry scripts that source Files/files.sh directly (legacy/submit_sge.sh,
# container/run_adept_container.sh) must also get the run record (pipeline-seeding/F2, run side).
if want entry; then
    echo "--- entry: Files/files.sh sourced without run_adept.sh"
    s="$work/entry"; mk_sbx "$s"
    put_emd "$s" P1R2 "$work/npt_a.dat"
    ( cd "$s" && env -i PATH="$s/.adept_env/bin:$work/shims:/usr/bin:/bin" HOME="$work/home" $OFF DO_APG=1 DO_STRUCT=1 \
        CHARGE_METHOD=GASTEIGER SMILES_FILE=SMILES.csv CSV_START_LINE=2 SGE_TASK_ID=2 NSLOTS=1 ADEPT_CODE_COMMIT=c1 \
        /bin/bash -c 'export initial_dir="$PWD"; mkdir -p Log_Files POLYMER_DATA/RESULTS; source Files/files.sh' ) > "$work/e1.log" 2>&1
    eq "legacy-style entry: exit 0" "$?" "0"
    isfile "the run record is written" "$s/POLYMER_DATA/RESULTS/run_meta.P1R2.json"
    eq "the builder got the map's seed" "$(jget "$s/POLYMER_DATA/MODEL/P1R2/P1R2_builder_meta.json" seed_applied)" "222"
    d="$s/POLYMER_DATA/STRUCTURE/P1R2/P1R2_DENSITY.result.json"
    eq "the result file carries the run labels" "$(jget "$d" meta.engine) $(jget "$d" meta.force_field) $(jget "$d" meta.base_pid) $(jget "$d" meta.replica) $(jget "$d" meta.seed_applied)" "lammps gaff2 P1 2 222"
    has "legacy/submit_sge.sh says where the settings are read" "$root/legacy/submit_sge.sh" "Files/config.sh"
    has "container/run_adept_container.sh says where the settings are read" "$root/container/run_adept_container.sh" "Files/config.sh"
fi

# ================================================================ submit
# The shipped submit files must bring adept2.conf, the replica map and VERSION into the sandbox
# (pipeline-seeding/F3, result-io-cli/F5). The sandbox here holds exactly what the submit file lists.
if want submit; then
    echo "--- submit: sandbox built from transfer_input_files of the shipped submit files"
    ap="$work/ap"; mkdir -p "$ap"
    ( cd "$root" && tar cf - --exclude .git --exclude docs --exclude POLYMER_DATA --exclude 'POLYMER_DATA_*' --exclude Log_Files --exclude VERSION --exclude SMILES.csv --exclude __pycache__ . ) | ( cd "$ap" && tar xf - )
    printf 'PID,SMILES\nP1R1,*CC*\nP1R2,*CC*\n' > "$ap/SMILES.csv"
    printf '1\n2\n' > "$ap/tasks_full.txt"; printf '1\n' > "$ap/tasks.txt"
    shipped_map="$(cat "$ap/replicas.csv" 2> /dev/null)"
    printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$ap/replicas.csv"   # the user's replica map
    for sub in submit_full.sub submit_TC.sub; do
        has "$sub transfers adept2.conf" "$root/$sub" ", adept2.conf,"
        has "$sub transfers replicas.csv" "$root/$sub" ", replicas.csv,"
        has "$sub transfers VERSION" "$root/$sub" ", VERSION,"
        has "$sub names the helper to run before condor_submit" "$root/$sub" "bash Files/prepare_submit.sh $sub"
    done
    eq "the repository ships a replica map with only the header line" "$shipped_map" "PID,BASE_PID,REPLICA,SEED"

    prep() { ( cd "$ap" && env -i PATH="/usr/bin:/bin" "$@" /bin/bash Files/prepare_submit.sh submit_full.sub ) > "$work/prep.log" 2>&1; }
    prep ADEPT_CODE_COMMIT=abc1234
    eq "prepare_submit.sh on a complete checkout: exit 0" "$?" "0"
    eq "it writes VERSION" "$(cat "$ap/VERSION" 2> /dev/null)" "abc1234"
    has "it lists what will be transferred" "$work/prep.log" "         adept2.conf"
    has "it creates the per-task resume folders" "$work/prep.log" "2 empty resume folders created"
    has "it ends with the submit command" "$work/prep.log" "[OK] ready: condor_submit submit_full.sub"

    # the sandbox: exactly the files on the transfer list (the per-task folder comes from the task store)
    s="$work/condor"; mkdir -p "$s/.adept_env/bin"
    list="$(sed -n 's/^transfer_input_files *= *//p' "$ap/submit_full.sub")"
    IFS=',' read -r -a items <<< "$list"
    for it in "${items[@]}"; do
        it="$(echo "$it" | sed -e 's/^ *//' -e 's/ *$//')"
        case "$it" in *'$(task)'*) continue ;; esac
        mkdir -p "$s/$(dirname "$it")"; cp -R "$ap/$it" "$s/$it" 2> /dev/null
    done
    sbx_setup_env "$s"
    printf '#!/bin/bash\ncase "$(basename "${1:-}")" in APG_gas.py|APG_qm.py|APG_resp.py) exec "%s" -B "%s/run_real_apg.py" "$@" ;; esac\nexec "%s" -B -W ignore "$@"\n' "$PY3" "$FAKES" "$PY3" > "$s/.adept_env/bin/python"
    chmod +x "$s/.adept_env/bin/python"
    # environment line of the submit file, as HTCondor would set it (the MD stages switched off)
    envline="$(sed -n 's/^environment *= *"\(.*\)"/\1/p' "$ap/submit_full.sub" | sed 's/\$(request_cpus)/1/')"
    ( cd "$s" && env -i PATH="$work/shims:/usr/bin:/bin" HOME="$work/home" TMPDIR="$work/tmp" $envline $OFF DO_APG=1 DO_STRUCT=0 \
        ADEPT_CHECKPOINT_MODE=off /bin/bash ./run_adept.sh 1 ) > "$work/c1.log" 2>&1
    eq "job in the sandbox of the shipped submit file: exit 0" "$?" "0"
    eq "the run record has the commit from VERSION" "$(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" code_commit)" "abc1234"
    eq "the builder was seeded from the transferred map" "$(jget "$s/POLYMER_DATA/MODEL/P1R1/P1R1_builder_meta.json" seed_applied)" "111"
    eq "the result labels come from the transferred map" "$(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" base_pid) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" replica)" "P1 1"
    hasnt "no WARNING in that job" "$work/c1.log" "[WARNING]"

    # run-time warnings when the sandbox lacks the map or the commit
    s2="$work/condor2"; mk_sbx "$s2"; rm -f "$s2/replicas.csv"
    start "$s2" "$work/c2.log" DO_APG=0 DO_STRUCT=0
    has "replica-like PID without a map: WARNING" "$work/c2.log" "[WARNING] replica map $s2/replicas.csv not found, but P1R1 looks like a replica"
    has "unknown commit: WARNING" "$work/c2.log" "[WARNING] code commit unknown"

    # the helper refuses an incomplete submission
    rm -f "$ap/adept2.conf"; prep ADEPT_CODE_COMMIT=abc1234
    eq "prepare_submit.sh: a listed input file that is missing gives exit 1" "$?" "1"
    has "... and names it" "$work/prep.log" "[ERROR] adept2.conf is listed in transfer_input_files but does not exist"
    cp "$root/adept2.conf" "$ap/adept2.conf"
    sed 's/, adept2.conf, replicas.csv, VERSION,/,/' "$root/submit_full.sub" > "$ap/submit_full.sub"; prep ADEPT_CODE_COMMIT=abc1234
    eq "prepare_submit.sh: a submit file that does not transfer the three files gives exit 1" "$?" "1"
    has "... and says which" "$work/prep.log" "transfer_input_files does not list VERSION"
    cp "$root/submit_full.sub" "$ap/submit_full.sub"
    printf '1\n2\n5\n' > "$ap/tasks_full.txt"; prep ADEPT_CODE_COMMIT=abc1234
    eq "prepare_submit.sh: a task beyond the end of SMILES.csv gives exit 1" "$?" "1"
    printf '1\n2\n' > "$ap/tasks_full.txt"
    printf 'PID,BASE_PID,REPLICA,SEED\nQ1R1,Q1,1,5\n' > "$ap/replicas.csv"; prep ADEPT_CODE_COMMIT=abc1234
    has "prepare_submit.sh: queued replica-like PIDs missing from the map give a WARNING" "$work/prep.log" "[WARNING] 2 queued PIDs look like replicas"
    rm -f "$ap/replicas.csv"; prep ADEPT_CODE_COMMIT=abc1234
    eq "prepare_submit.sh: a missing default map is written with only the header" "$? $(cat "$ap/replicas.csv" 2> /dev/null)" "0 PID,BASE_PID,REPLICA,SEED"

    # VERSION from git (skipped when git is not installed)
    if command -v git > /dev/null 2>&1; then
        ( cd "$ap" && rm -f VERSION && git init -q . && git add -A . > /dev/null 2>&1 && git -c user.name=t -c user.email=t@example.com commit -q -m test ) > /dev/null 2>&1
        head_="$(git -C "$ap" rev-parse --short HEAD 2> /dev/null)"
        ( cd "$ap" && env -i PATH="$PATH" /bin/bash Files/prepare_submit.sh submit_full.sub ) > "$work/prep.log" 2>&1
        eq "prepare_submit.sh in a git checkout: VERSION is the short hash of HEAD" "$(cat "$ap/VERSION" 2> /dev/null)" "$head_"
        echo "# edited" >> "$ap/Files/files.sh"
        ( cd "$ap" && env -i PATH="$PATH" /bin/bash Files/prepare_submit.sh submit_full.sub ) > "$work/prep.log" 2>&1
        eq "... and says so when tracked code was edited after the commit" "$(cat "$ap/VERSION" 2> /dev/null)" "${head_}+modified"
    else
        echo "SKIP  git not installed: VERSION-from-git checks not run"
    fi
    has "container/adept.def keeps the commit that was installed" "$root/container/adept.def" "rev-parse HEAD > /opt/pysimm/ADEPT_PYSIMM_COMMIT"
    has "container/adept.def marks the unpinned pysimm version" "$root/container/adept.def" "pysimm version: NOT PINNED"
fi

# ================================================================ emd
# The EMD record length goes into the run record when the NPT part is complete (contract C2).
if want emd; then
    echo "--- emd: emd_total_steps in the run record"
    s="$work/emd"; mk_sbx "$s"; mkdir -p "$s/2.Simulations/modulus_files"
    : > "$s/2.Simulations/modulus_files/displace.mod"; : > "$s/2.Simulations/modulus_files/post_vrh.mod"
    ( cd "$s" && env -i PATH="/usr/bin:/bin" ADEPT_CODE_COMMIT=c1 ADEPT_EMD_TOTAL_STEPS=160000 ADEPT_EMD_CHUNK_STEPS=80000 ADEPT_EMD_NSNAP=2 /bin/bash -c '
        set -euo pipefail
        export initial_dir="$PWD"
        is_true() { case "${1:-0}" in 1|y|yes|true|on) return 0 ;; *) return 1 ;; esac; }
        agent_checkpoint_log() { :; }
        source Files/checkpoint.sh; source Files/stage_resume.sh; source Files/config.sh
        adept_load_config; adept_write_run_meta P1R1
        # stand-ins for LAMMPS: one NPT chunk writes its restart and its part of the record;
        # one modulus batch writes finished logs
        stage_run_chunk() { echo x > "$1_$2.rst"; printf "%s 300 -5000 0 60000 1.01\n" "$2" > "P1R1_npt_properties.dat.part_$2"; }
        stage_barrier() { :; }
        run_lmp_mpi() { local i; for i in 1 2; do echo "Youngs Modulus" > "log.elastic_$i"; done; }
        mkdir -p POLYMER_DATA/EMD/P1R1; cd POLYMER_DATA/EMD/P1R1
        run_emd_resumable P1R1' ) > "$work/emd.log" 2>&1
    eq "run_emd_resumable (LAMMPS replaced by stand-ins): exit 0" "$?" "0"
    r="$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json"
    eq "the run record has emd_total_steps = the length that was run" "$(jget "$r" emd_total_steps)" "160000"
    eq "the other keys of the run record are unchanged and the file is valid JSON" "$(jget "$r" pid) $(jget "$r" seed) $(jget "$r" charge_method) $(jget "$r" code_commit)" "P1R1 111 GASTEIGER c1"
fi

# ================================================================ pid
# PIDs are compared as exact text everywhere on the run side (contract C7, pipeline-seeding/F6).
if want pid; then
    echo "--- pid: numeric-looking PIDs through the pipeline"
    s="$work/pid"; mk_sbx "$s"
    printf 'PID,BASE_PID,REPLICA,SEED\n0012,A,1,111\n12,B,1,222\n' > "$s/replicas.csv"
    # PID 0012 (task 3) has finished its structure step; PID 12 (task 4) has not
    mkdir -p "$s/POLYMER_DATA/RESULTS"; printf 'PID,SMILES,QPEAK\n0012,*CC*,1.23\n' > "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv"
    TASK=4 start "$s" "$work/p1.log" DO_APG=1 DO_STRUCT=0 ADEPT_CODE_COMMIT=c1
    TASK=1
    eq "PID 12 is seeded from its own row, not from the row of PID 0012" "$(jget "$s/POLYMER_DATA/MODEL/12/12_builder_meta.json" seed_applied) $(jget "$s/POLYMER_DATA/RESULTS/run_meta.12.json" base_pid)" "222 B"
    put_emd "$s" 12 "$work/npt_a.dat"
    TASK=4 start "$s" "$work/p2.log" DO_APG=1 DO_STRUCT=1 ADEPT_CODE_COMMIT=c1
    TASK=1
    hasnt "the finished row of PID 0012 does not make PID 12 look finished" "$work/p2.log" "[SKIP] Structure analysis already complete for 12"
    isfile "PID 12 got its own result file" "$s/POLYMER_DATA/STRUCTURE/12/12_DENSITY.result.json"
    eq "QPEAK table: one row for 0012 and one for 12" "$(grep -c '^0012,' "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv") $(grep -c '^12,' "$s/POLYMER_DATA/RESULTS/QPEAK_MD.csv")" "1 1"
fi

# ================================================================ fit
# A charge fit that leaves with code 85 (self-checkpoint, apg_fit.py) must reach HTCondor as 85,
# leave no FAIL marker, and the next execution of the same job must finish the build.
if want fit; then
    echo "--- fit: checkpoint exit of the charge fit and the next execution"
    s="$work/fit"; mk_sbx "$s"
    m="$s/POLYMER_DATA/MODEL/P1R1"
    start "$s" "$work/f1.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=RESP ADEPT_CHECKPOINT_MODE=exit85 ADEPT_CODE_COMMIT=c1 FAKE_QM_EXIT85_ONCE="$work/fit85.marker"
    eq "execution 1: the job ends with the checkpoint code 85" "$RC" "85"
    has "execution 1: the fit was given the checkpoint file of the PID and the SMILES" "$work/fit85.marker" "checkpoint=P1R1_fit_checkpoint.json smiles=*CC*"
    nofile "execution 1: no FAIL marker" "$m/P1R1_FAIL"
    nofile "execution 1: no SUCCESS marker" "$m/P1R1_SUCCESS"
    nofile "execution 1: no structure yet" "$m/amorphous_polymer_P1R1.lmps"
    isfile "execution 1: the checkpoint status file HTCondor transfers was written" "$s/checkpoint_status.1.txt"
    has "execution 1: status says the build is not done" "$s/checkpoint_status.1.txt" "apg=no"
    rec1="$(cat "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" 2> /dev/null)"
    start "$s" "$work/f2.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=RESP ADEPT_CHECKPOINT_MODE=exit85 ADEPT_CODE_COMMIT=c1 FAKE_QM_EXIT85_ONCE="$work/fit85.marker"
    eq "execution 2: exit 0" "$RC" "0"
    isfile "execution 2: structure built" "$m/amorphous_polymer_P1R1.lmps"
    isfile "execution 2: SUCCESS marker" "$m/P1R1_SUCCESS"
    isfile "execution 2: charge file of the fit written" "$m/P1R1_monomer_charges.json"
    eq "execution 2: run record unchanged by the restart" "$(cat "$s/POLYMER_DATA/RESULTS/run_meta.P1R1.json" 2> /dev/null)" "$rec1"
    hasnt "execution 2: no ERROR" "$work/f2.log" "[ERROR]"
    # without exit85 (CRC, Anvil, a workstation) the same switch is never reached by the real fit;
    # here it only shows that a code 85 from the builder is not swallowed in any mode
    s="$work/fit_off"; mk_sbx "$s"
    start "$s" "$work/f3.log" DO_APG=1 DO_STRUCT=0 CHARGE_METHOD=RESP ADEPT_CHECKPOINT_MODE=off ADEPT_CODE_COMMIT=c1 FAKE_QM_EXIT85_ONCE="$work/fit85_off.marker"
    eq "a builder that leaves with 85 ends the job with 85 whatever the checkpoint mode" "$RC" "85"
fi

echo
if [[ $fails -eq 0 ]]; then echo "ALL PASS"; else echo "FAILED: $fails"; fi
exit $fails
