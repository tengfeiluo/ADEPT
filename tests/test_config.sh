#!/bin/bash
# Tests of Files/config.sh (settings file, replica map, run record). Run: bash tests/test_config.sh
# The full pipeline (run_adept.sh, the builders, the result files) is tested in
# tests/test_pipeline_glue.sh.
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fails=0
t() {  # name, expected exit (0 or 1), expected text, env/conf setup as a script
    local name="$1" want="$2" text="$3" body="$4" out rc
    out="$(env -i PATH="$PATH" bash -c "set -u; initial_dir='$tmp'; source '$root/Files/config.sh'; $body" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && rc=1
    if [[ $rc -eq $want && "$out" == *"$text"* ]]; then echo "PASS  $name"; else echo "FAIL  $name (exit $rc): $out"; fails=$((fails + 1)); fi
}
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT

t "no file: defaults" 0 "engine=lammps force_field=gaff2 charges=GASTEIGER" 'adept_load_config'
cp "$root/adept2.conf" "$tmp/adept2.conf"
t "shipped adept2.conf loads" 0 "engine=lammps force_field=gaff2 charges=GASTEIGER" 'adept_load_config'
printf 'ADEPT_ENGINE = LAMMPS  # comment\r\nCHARGE_METHOD=resp\n\n# x\n' > "$tmp/adept2.conf"
t "spaces, case, comments, CRLF" 0 "engine=lammps force_field=gaff2 charges=RESP" 'adept_load_config'
t "environment wins over the file" 0 "charges=ESP" 'export CHARGE_METHOD=ESP; adept_load_config'
t "openmm stops the run" 1 "planned but not connected" 'export ADEPT_ENGINE=openmm; adept_load_config'
t "unknown engine" 1 "not a known engine" 'export ADEPT_ENGINE=gromacs; adept_load_config'
t "planned force field" 1 "planned but not available" 'export ADEPT_FORCE_FIELD=OPLS-AA; adept_load_config'
t "unknown force field" 1 "not a known force field" 'export ADEPT_FORCE_FIELD=uff; adept_load_config'
t "bad charge method" 1 "is not supported" 'export CHARGE_METHOD=AM1BCC; adept_load_config'
printf 'ENGINE=lammps\n' > "$tmp/adept2.conf"
t "unknown key" 1 "unknown key 'ENGINE'" 'adept_load_config'
printf 'just text\n' > "$tmp/adept2.conf"
t "malformed line" 1 "expected KEY=VALUE" 'adept_load_config'
t "missing ADEPT_CONFIG file" 1 "not found" 'export ADEPT_CONFIG=/nonexistent/x.conf; adept_load_config'
rm -f "$tmp/adept2.conf"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\r\n' > "$tmp/replicas.csv"
t "run meta: replica from the map" 0 '"pid": "P1R2", "base_pid": "P1", "replica": "2", "seed": "222", "engine": "lammps", "force_field": "gaff2", "charge_method": "RESP", "code_commit": "abc1234"' \
  'export CHARGE_METHOD=RESP ADEPT_CODE_COMMIT=abc1234; adept_load_config >/dev/null; adept_write_run_meta P1R2 >/dev/null; cat "$ADEPT_RUN_META"'
t "run meta: PID not in the map" 0 '"pid": "P9", "base_pid": "P9", "replica": "", "seed": ""' \
  'export ADEPT_CODE_COMMIT=abc1234; adept_load_config >/dev/null; adept_write_run_meta P9 >/dev/null; cat "$ADEPT_RUN_META"'
t "run meta: valid JSON read by adept_stats" 0 "P1 1 111 lammps" \
  "adept_load_config >/dev/null; adept_write_run_meta P1R1 >/dev/null; python3 -B -c \"import sys, inspect; sys.path.insert(0, '$root/3.Analysis'); import adept_stats as A; m = A.run_meta('P1R1') if inspect.signature(A.run_meta).parameters else A.run_meta(); print(m['base_pid'], m['replica'], m['seed'], m['engine'])\""

# ---------------------------------------------------------------------------------------------
# Checks added with the fixes of the Phase 1 audit. tx is t with the exact exit status and an
# optional text that must NOT appear in the output.
tx() {  # name, exact exit status, expected text, text that must be absent ("" = none), script
    local name="$1" want="$2" text="$3" absent="$4" body="$5" out rc
    out="$(env -i PATH="$PATH" bash -c "set -u; initial_dir='$tmp'; source '$root/Files/config.sh'; $body" 2>&1)"; rc=$?
    if [[ $rc -eq $want && "$out" == *"$text"* ]] && { [[ -z "$absent" ]] || [[ "$out" != *"$absent"* ]]; }; then
        echo "PASS  $name"
    else
        echo "FAIL  $name (exit $rc, expected $want): $out"; fails=$((fails + 1))
    fi
}
reset() { rm -rf "$tmp"/* "$tmp"/.[!.]* 2> /dev/null; }
LOAD='adept_load_config > /dev/null'
META='cat "$ADEPT_RUN_META"'
JSON="python3 -B -c 'import json, sys; json.load(open(sys.argv[1])); print(\"json ok\")' \"\$ADEPT_RUN_META\""

# ---- settings file: one rule each (pipeline-seeding/F5)
reset
printf 'CHARGE_METHOD=RESP\nCHARGE_METHOD=ESP\n' > "$tmp/adept2.conf"
tx "repeated key: the last line wins" 0 "charges=ESP" "" 'adept_load_config'
tx "repeated key: a WARNING names the key and the line" 0 "adept2.conf line 2: CHARGE_METHOD is given more than once; the last line wins" "" 'adept_load_config'
printf 'CHARGE_METHOD=RESP\n' > "$tmp/adept2.conf"
tx "a key given once: no WARNING" 0 "charges=RESP" "[WARNING]" 'adept_load_config'
tx "an empty value in the environment counts as not set (the file is used)" 0 "charges=RESP" "" 'export CHARGE_METHOD=; adept_load_config'
printf 'CHARGE_METHOD=\nADEPT_ENGINE =   \n' > "$tmp/adept2.conf"
tx "an empty value in the file means the default" 0 "engine=lammps force_field=gaff2 charges=GASTEIGER" "" 'adept_load_config'
printf "CHARGE_METHOD=\"resp\"\nADEPT_ENGINE='lammps'\n" > "$tmp/adept2.conf"
tx "one pair of quotes around a value is removed" 0 "engine=lammps force_field=gaff2 charges=RESP" "" 'adept_load_config'
printf 'CHARGE_METHOD="resp\n' > "$tmp/adept2.conf"
tx "an unbalanced quote stops the run" 1 "unbalanced quote in the value of CHARGE_METHOD" "" 'adept_load_config'
mkdir -p "$tmp/maps"; printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\n' > "$tmp/maps/rep.csv"
printf 'ADEPT_REPLICAS_MAP = "maps/rep.csv"   # quoted path\n' > "$tmp/adept2.conf"
tx "a quoted map path in the file is found" 0 '"base_pid": "P1", "replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
printf 'ADEPT_REPLICAS_MAP=maps/none.csv\n' > "$tmp/adept2.conf"
tx "a map named by the user that does not exist stops the run" 1 "ADEPT_REPLICAS_MAP=maps/none.csv not found" "" 'adept_load_config'
tx "an empty ADEPT_REPLICAS_MAP in the environment does not hide the file's value" 1 "ADEPT_REPLICAS_MAP=maps/none.csv not found" "" 'export ADEPT_REPLICAS_MAP=; adept_load_config'
rm -f "$tmp/adept2.conf"
tx "the default map may be absent (a run without replicas)" 0 '"pid": "P9", "base_pid": "P9", "replica": "", "seed": ""' "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P9 > /dev/null; $META"

# ---- replica map: columns by name, cleaned cells, exact-text PIDs (pipeline-seeding/F6, contract C7)
reset
printf 'PID,BASE_PID,REPLICA,SEED\n0012,A,1,111\n12,B,2,222\n1e1,C,3,333\n10,D,4,444\n1.0,E,5,555\n1,F,6,666\n' > "$tmp/replicas.csv"
for case_ in "12 B 2 222" "0012 A 1 111" "10 D 4 444" "1e1 C 3 333" "1 F 6 666" "1.0 E 5 555"; do
    set -- $case_
    tx "numeric-looking PID $1 gets its own row" 0 "\"pid\": \"$1\", \"base_pid\": \"$2\", \"replica\": \"$3\", \"seed\": \"$4\"" "" "$LOAD; adept_write_run_meta $1 > /dev/null; $META"
done
tx "PID 012 is not PID 12 or 0012 (not in the map)" 0 '"pid": "012", "base_pid": "012", "replica": "", "seed": ""' "" "$LOAD; adept_write_run_meta 012 > /dev/null; $META"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R10,P1,10,1010\nP1R1,P1,1,111\n' > "$tmp/replicas.csv"
tx "P1R1 is not matched by the earlier row P1R10" 0 '"replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
tx "P1R is not matched by a row that starts with it" 0 '"pid": "P1R", "base_pid": "P1R", "replica": "", "seed": ""' "" "$LOAD; adept_write_run_meta P1R > /dev/null; $META"
printf 'SEED,REPLICA,NOTE,PID,BASE_PID\n111,1,x,P1R1,P1\n' > "$tmp/replicas.csv"
tx "map columns are found by name, in any order" 0 '"base_pid": "P1", "replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
printf 'PID,BASE_PID,REPLICA\nP1R1,P1,1\n' > "$tmp/replicas.csv"
tx "a map without a SEED column gives the labels and no seed" 0 '"base_pid": "P1", "replica": "1", "seed": ""' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
printf '"PID","BASE_PID","REPLICA","SEED"\n"P1R1", "P1", 1 , 111\n' > "$tmp/replicas.csv"
tx "quoted cells and spaces after the commas" 0 '"base_pid": "P1", "replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
printf '\357\273\277PID,BASE_PID,REPLICA,SEED\r\nP1R1,P1,1,111\r\n' > "$tmp/replicas.csv"
tx "a map saved by a spreadsheet (byte-order mark, CRLF)" 0 '"base_pid": "P1", "replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
printf 'P1R1,P1,1,111\nP1R2,P1,2,222\n' > "$tmp/replicas.csv"
tx "a map without the header line stops the run" 1 "the first line must name the columns PID, BASE_PID, REPLICA" "" "$LOAD; adept_write_run_meta P1R2"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R1,P1,1,999\n' > "$tmp/replicas.csv"
tx "a PID listed twice with different values stops the run" 1 "PID P1R1 is listed more than once with different values" "" "$LOAD; adept_write_run_meta P1R1"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R1,P1,1,111\n' > "$tmp/replicas.csv"
tx "the same row twice is accepted" 0 '"replica": "1", "seed": "111"' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
tx "a PID with characters that cannot be used in file names stops the run" 1 "contains characters that cannot be used" "" "$LOAD; adept_write_run_meta 'P1 R1'"

# ---- seed hand-off (pipeline-seeding/F4, F7)
reset
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\nP2R1,P2,1,abc\nP2R2,P2,2,0\nP2R3,P2,3,\n' > "$tmp/replicas.csv"
tx "the map's seed is exported as ADEPT_SEED" 0 "seed=222 source=map" "" "$LOAD; adept_write_run_meta P1R2 > /dev/null; echo seed=\$ADEPT_SEED source=\$ADEPT_SEED_SOURCE"
tx "ADEPT_SEED from the environment is kept for a PID without a map entry" 0 '"seed": "4242", "engine": "lammps", "force_field": "gaff2", "charge_method": "GASTEIGER", "code_commit": "c1", "seed_source": "env"' "" "export ADEPT_SEED=4242 ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P9 > /dev/null; $META; echo exported=\$ADEPT_SEED"
tx "... and stays exported for the builder" 0 "exported=4242" "" "export ADEPT_SEED=4242; $LOAD; adept_write_run_meta P9 > /dev/null; echo exported=\$ADEPT_SEED"
tx "ADEPT_SEED from the environment is kept when the map row has an empty seed" 0 "exported=4242 rep=3" "" "export ADEPT_SEED=4242; $LOAD; adept_write_run_meta P2R3 > /dev/null; echo exported=\$ADEPT_SEED rep=\$ADEPT_REPLICA"
tx "map seed and environment seed differ: the map wins" 0 "exported=111" "" "export ADEPT_SEED=4242; $LOAD; adept_write_run_meta P1R1 > /dev/null; echo exported=\$ADEPT_SEED"
tx "... with a WARNING" 0 "[WARNING] ADEPT_SEED=4242 from the environment is ignored for P1R1: the replica map gives seed 111" "" "export ADEPT_SEED=4242; $LOAD; adept_write_run_meta P1R1"
tx "map seed and environment seed equal: no WARNING" 0 "seed=111 (map)" "[WARNING]" "export ADEPT_SEED=111 ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
tx "a seed that is not a number stops the run" 1 "seed 'abc' for P2R1 (from the map) is not a positive integer" "" "$LOAD; adept_write_run_meta P2R1"
tx "seed 0 stops the run (the builder would not apply it)" 1 "seed '0' for P2R2 (from the map) is not a positive integer" "" "$LOAD; adept_write_run_meta P2R2"
tx "a bad seed in the environment stops the run" 1 "seed '1.5' for P9 (from the environment) is not a positive integer" "" "export ADEPT_SEED=1.5; $LOAD; adept_write_run_meta P9"
tx "two PIDs in one shell: the first PID's seed does not leak into the second" 0 '"pid": "P9", "base_pid": "P9", "replica": "", "seed": ""' "" "$LOAD; adept_write_run_meta P1R1 > /dev/null; adept_write_run_meta P9 > /dev/null; $META"
tx "two PIDs in one shell: an environment seed still reaches the second" 0 '"pid": "P9", "base_pid": "P9", "replica": "", "seed": "4242"' "" "export ADEPT_SEED=4242; $LOAD; adept_write_run_meta P9 > /dev/null; adept_write_run_meta P9 > /dev/null; $META"

# ---- warnings a log must show (pipeline-seeding/F3, result-io-cli/F5)
reset
tx "replica-like PID and no map: WARNING" 0 "[WARNING] replica map $tmp/replicas.csv not found, but P1R1 looks like a replica made by make_replicas.py" "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
tx "plain PID and no map: no WARNING" 0 "run identity: pid=PEEK base_pid=PEEK replica=none seed=none commit=c1" "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta PEEK"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\n' > "$tmp/replicas.csv"
tx "replica-like PID missing from an existing map: WARNING" 0 "[WARNING] PID P1R2 is not listed in the replica map" "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R2"
mkdir -p "$tmp/nogit"   # a folder that is not a git checkout and has no VERSION
tx "unknown commit: WARNING that names the helper" 0 "[WARNING] code commit unknown" "" "initial_dir='$tmp/nogit'; cp '$tmp/replicas.csv' '$tmp/nogit/'; $LOAD; adept_write_run_meta P1R1"
tx "known commit: no WARNING" 0 "commit=c1" "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
echo "v9.9-test" > "$tmp/VERSION"
tx "the commit is read from the VERSION file of the sandbox" 0 '"code_commit": "v9.9-test"' "[WARNING]" "$LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
tx "ADEPT_CODE_COMMIT wins over VERSION" 0 '"code_commit": "c1"' "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
if command -v git > /dev/null 2>&1; then
    reset; mkdir -p "$tmp/outer/copy/Files"
    ( cd "$tmp/outer" && git init -q . && echo x > a && git add a && git -c user.name=t -c user.email=t@example.com commit -q -m one ) > /dev/null 2>&1
    tx "a copy inside some other git repository does not report that repository's commit" 0 "commit=[]" "" "echo commit=[\$(adept_git_commit '$tmp/outer/copy')]"
    head_="$(git -C "$tmp/outer" rev-parse --short HEAD 2> /dev/null)"
    tx "the top folder of a git checkout reports its commit" 0 "commit=[$head_]" "" "echo commit=[\$(adept_git_commit '$tmp/outer')]"
    mkdir -p "$tmp/outer/Files"; echo y > "$tmp/outer/Files/f.sh"
    ( cd "$tmp/outer" && git add Files/f.sh && git -c user.name=t -c user.email=t@example.com commit -q -m two && echo z >> Files/f.sh ) > /dev/null 2>&1
    head_="$(git -C "$tmp/outer" rev-parse --short HEAD 2> /dev/null)"
    tx "tracked code edited after the commit is marked +modified" 0 "commit=[${head_}+modified]" "" "echo commit=[\$(adept_git_commit '$tmp/outer')]"
else
    echo "SKIP  git not installed: commit detection not checked"
fi

# ---- frozen identity of a built structure (pipeline-seeding/F1), at the level of the function;
#      the same through run_adept.sh is in tests/test_pipeline_glue.sh
reset
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$tmp/replicas.csv"
BUILD='mkdir -p "$initial_dir/POLYMER_DATA/MODEL/P1R1"; touch "$initial_dir/POLYMER_DATA/MODEL/P1R1/P1R1_SUCCESS" "$initial_dir/POLYMER_DATA/MODEL/P1R1/amorphous_polymer_P1R1.lmps"'
FIRST="export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1 > /dev/null; $BUILD"
tx "not built yet: changed settings are taken, exit 0" 0 '"charge_method": "RESP"' "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1 > /dev/null; export CHARGE_METHOD=RESP; $LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
reset; printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$tmp/replicas.csv"
tx "built, then another charge method: exit status 3" 3 "charge_method  'GASTEIGER' (run record)" "" "$FIRST; export CHARGE_METHOD=RESP; $LOAD; adept_write_run_meta P1R1"
tx "... the record keeps the as-built value" 0 '"charge_method": "GASTEIGER"' "RESP" "cat '$tmp/POLYMER_DATA/RESULTS/run_meta.P1R1.json'"
tx "built, then another engine or force field cannot be labeled either (stopped earlier, by the settings check)" 1 "planned but not connected" "" "export ADEPT_ENGINE=openmm; adept_load_config"
tx "built, then the map gives another seed: exit status 3" 3 "seed           '111' (run record)" "" "printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,999\n' > '$tmp/replicas.csv'; export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
tx "built, then the map gives another replica number or base polymer: exit status 3" 3 "base_pid       'P1'" "" "printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,Q7,4,111\n' > '$tmp/replicas.csv'; export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
tx "built, then the map is gone: exit status 3 with the reason" 3 "note: replica map $tmp/replicas.csv not found" "" "rm -f '$tmp/replicas.csv'; export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
tx "the error fits on one screen (at most 12 lines)" 0 "lines ok" "" "rm -f '$tmp/replicas.csv'; export ADEPT_CODE_COMMIT=c1 CHARGE_METHOD=ESP; $LOAD; n=\$(adept_write_run_meta P1R1 | wc -l); [[ \$n -le 12 && \$n -ge 4 ]] && echo lines ok"
tx "ADEPT_META_MISMATCH=keep: exit 0, WARNING, as-built values exported" 0 "charge=GASTEIGER base=P1 rep=1 seed=111" "" "rm -f '$tmp/replicas.csv'; export ADEPT_CODE_COMMIT=c1 CHARGE_METHOD=ESP ADEPT_META_MISMATCH=keep; $LOAD; adept_write_run_meta P1R1 > /dev/null; echo charge=\$CHARGE_METHOD base=\$ADEPT_BASE_PID rep=\$ADEPT_REPLICA seed=\$ADEPT_SEED"
tx "keep prints the differences as a WARNING" 0 "[WARNING]   charge_method  'GASTEIGER' (run record)" "[ERROR]" "export ADEPT_CODE_COMMIT=c1 CHARGE_METHOD=ESP ADEPT_META_MISMATCH=keep; $LOAD; adept_write_run_meta P1R1"
tx "an unknown ADEPT_META_MISMATCH value stops the run" 1 "ADEPT_META_MISMATCH=ignore is not supported" "" "export ADEPT_META_MISMATCH=ignore; $LOAD; adept_write_run_meta P1R1"
printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\nP1R2,P1,2,222\n' > "$tmp/replicas.csv"
before="$(cat "$tmp/POLYMER_DATA/RESULTS/run_meta.P1R1.json")"
tx "unchanged restart: exit 0, nothing to report" 0 "run record kept (structure already built)" "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
[[ "$(cat "$tmp/POLYMER_DATA/RESULTS/run_meta.P1R1.json")" == "$before" ]] && echo "PASS  unchanged restart: the record is byte-identical" || { echo "FAIL  unchanged restart: the record is byte-identical"; fails=$((fails + 1)); }
tx "restart with newer code: build commit kept, later commit listed" 0 '"code_commit": "c1", "seed_source": "map", "record_written": "start", "code_commit_resumed": ["c2"]}' "" "export ADEPT_CODE_COMMIT=c2; $LOAD; adept_write_run_meta P1R1 > /dev/null; $META"
tx "a second later commit is added, the first is not repeated" 0 '"code_commit_resumed": ["c2", "c3"]}' "" "export ADEPT_CODE_COMMIT=c2; $LOAD; adept_write_run_meta P1R1 > /dev/null; export ADEPT_CODE_COMMIT=c3; adept_write_run_meta P1R1 > /dev/null; adept_write_run_meta P1R1 > /dev/null; $META"
tx "the record with the list is still valid JSON" 0 "json ok" "" "export ADEPT_CODE_COMMIT=c3; $LOAD; adept_write_run_meta P1R1 > /dev/null; $JSON"
# the builder's own record is the stronger evidence (contract C1)
bm="$tmp/POLYMER_DATA/MODEL/P1R1/P1R1_builder_meta.json"
echo '{"pid": "P1R1", "force_field_used": "gaff2", "charge_method_applied": "resp", "seed_applied": "111"}' > "$bm"
tx "the builder record says resp, the start says GASTEIGER (as the run record does): exit status 3" 3 "charge_method  'RESP' (builder record: resp)" "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
echo '{"pid": "P1R1", "force_field_used": "gaff2", "charge_method_applied": "zero", "seed_applied": "111"}' > "$bm"
tx "zero charges applied by the Gasteiger builder belong to CHARGE_METHOD=GASTEIGER: exit 0" 0 "run record kept" "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
echo '{"pid": "P1R1", "force_field_used": "gaff2", "charge_method_applied": "rdkit_gasteiger", "seed_applied": ""}' > "$bm"
tx "the builder record says no seed was applied, the map gives one: exit status 3" 3 "seed           '' (builder record)" "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
echo '{"pid": "P1R1", "force_field_used": "gaff2"}' > "$bm"
tx "a builder record written before these keys existed is not held against the run" 0 "run record kept" "[WARNING]" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1"
# a structure without a run record
rm -f "$tmp/POLYMER_DATA/RESULTS/run_meta.P1R1.json" "$bm"
tx "built but no run record: WARNING, record marked after_build, commit only under code_commit_resumed" 0 '"code_commit": "", "seed_source": "map", "record_written": "after_build", "code_commit_resumed": ["c5"]}' "" "export ADEPT_CODE_COMMIT=c5; $LOAD; adept_write_run_meta P1R1 > '$tmp/out.txt'; grep -q 'WARNING.*already built but has no run record' '$tmp/out.txt' && $META"
tx "the after_build record is valid JSON" 0 "json ok" "" "export ADEPT_CODE_COMMIT=c5; $LOAD; adept_write_run_meta P1R1 > /dev/null; $JSON"
# a run record of another PID under this PID's file name is not used
reset; printf 'PID,BASE_PID,REPLICA,SEED\nP1R1,P1,1,111\n' > "$tmp/replicas.csv"
mkdir -p "$tmp/POLYMER_DATA/RESULTS" "$tmp/POLYMER_DATA/EMD/P1R1"
echo '{"pid": "OTHER", "base_pid": "X", "replica": "9", "seed": "5", "engine": "lammps", "force_field": "gaff2", "charge_method": "ESP", "code_commit": "c0"}' > "$tmp/POLYMER_DATA/RESULTS/run_meta.P1R1.json"
tx "a record that names another PID is not taken as this PID's as-built record" 0 '"pid": "P1R1", "base_pid": "P1", "replica": "1", "seed": "111"' "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P1R1 > /dev/null; $META"

# ---- adept_run_meta_set (contract C2: new keys may be added, existing keys stay)
reset
tx "adept_run_meta_set adds a key and keeps the others" 0 '"code_commit": "c1", "seed_source": "", "record_written": "start", "emd_total_steps": "400000"}' "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P9 > /dev/null; adept_run_meta_set emd_total_steps 400000; $META"
tx "adept_run_meta_set replaces a key it wrote before" 0 '"emd_total_steps": "800000"}' "400000" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P9 > /dev/null; adept_run_meta_set emd_total_steps 400000; adept_run_meta_set emd_total_steps 800000; $META"
tx "the record stays valid JSON" 0 "json ok" "" "export ADEPT_CODE_COMMIT=c1; $LOAD; adept_write_run_meta P9 > /dev/null; adept_run_meta_set emd_total_steps 400000; $JSON"

# ---- finished-step lookup in the result tables (Files/checkpoint.sh, contract C7)
reset
printf 'PID,SMILES,QPEAK\n0012,*CC*,1.2\nP1R10,*CC*,1.3\n 7 ,*CC*,1.4\r\n' > "$tmp/Q.csv"
tc() {  # name, PID, expected: found | not
    local got
    got="$(env -i PATH="$PATH" bash -c "initial_dir='$tmp'; source '$root/Files/checkpoint.sh'; csv_has_pid '$tmp/Q.csv' '$2' && echo found || echo not" 2>&1)"
    if [[ "$got" == "$3" ]]; then echo "PASS  $1"; else echo "FAIL  $1: $got"; fails=$((fails + 1)); fi
}
tc "result table: PID 0012 is found" 0012 found
tc "result table: PID 12 is not the row of PID 0012" 12 not
tc "result table: PID 012 is not the row of PID 0012" 012 not
tc "result table: PID P1R1 is not the row of PID P1R10" P1R1 not
tc "result table: PID 7.0 is not the row of PID 7" 7.0 not
tc "result table: a PID cell with spaces and CR is still found" 7 found

echo; [[ $fails -eq 0 ]] && echo "ALL PASS" || echo "FAILED: $fails"
exit $fails
