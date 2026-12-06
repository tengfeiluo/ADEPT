#!/bin/bash
# Do the tests notice when the seed hand-off is broken?
#
#     bash tests/test_seed_handoff_mutations.sh
#
# The hand-off is: replicas.csv -> Files/config.sh (ADEPT_SEED) -> run_adept.sh / Files/files.sh
# -> the builder scripts (apg_meta.apply_seed) -> seed_applied in the builder record. This script
# copies the repository to a scratch folder, breaks one link at a time, and runs the "builder" and
# "handoff" sections of tests/test_pipeline_glue.sh plus tests/test_config.sh on the broken copy.
# A broken link that the tests do not report is a FAIL here.
#
#   M1  Files/config.sh no longer exports ADEPT_SEED
#   M2  the replica map is searched by the start of the PID instead of the whole PID
#   M3  nothing calls adept_write_run_meta (neither run_adept.sh nor Files/files.sh)
#   M3a only run_adept.sh stops calling it: Files/files.sh has its own call, so the run must
#       still be right (the tests must still pass)
#   M4  the builder scripts no longer call apg_meta.apply_seed()
#
# Prints PASS/FAIL per check and "ALL PASS" as the last line; the exit status is the number of
# failed checks. Needs python3 with numpy and scipy.

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY3="$(command -v python3)"
work="$(mktemp -d)"; work="$(cd "$work" && pwd -P)"
trap 'rm -rf "$work"' EXIT
fails=0
ok()  { echo "PASS  $1"; }
bad() { echo "FAIL  $1${2:+ :: $2}"; fails=$((fails + 1)); }

fresh() {  # a clean copy of the repository in $work/$1
    rm -rf "$work/$1"; mkdir -p "$work/$1"
    ( cd "$root" && tar cf - --exclude .git --exclude docs --exclude POLYMER_DATA --exclude 'POLYMER_DATA_*' --exclude __pycache__ . ) | ( cd "$work/$1" && tar xf - )
}
# edit FILE OLD NEW [COUNT]: replace text in a file of the copy; fails when OLD is not there
# (COUNT = how many times it must occur, default 1), so a mutation can never be skipped silently
edit() {
    "$PY3" -B - "$1" "$2" "$3" "${4:-1}" <<'EOF'
import sys
path, old, new, count = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
text = open(path).read()
if text.count(old) != count:
    sys.exit(f"mutation not applied: {old!r} occurs {text.count(old)} times in {path}, expected {count}")
open(path, "w").write(text.replace(old, new))
EOF
}
run_tests() {  # COPY: runs the tests of the copy; writes how many checks failed to COPY/failed
    local c="$work/$1" n=0
    bash "$c/tests/test_pipeline_glue.sh" builder handoff > "$c/glue.log" 2>&1
    n=$(( n + $(grep -c '^FAIL  ' "$c/glue.log") ))
    bash "$c/tests/test_config.sh" > "$c/config.log" 2>&1
    n=$(( n + $(grep -c '^FAIL  ' "$c/config.log") ))
    # a test script that died before its last line also counts
    tail -n1 "$c/glue.log" | grep -Eq '^(ALL PASS$|FAILED: )' || n=$((n + 1))
    tail -n1 "$c/config.log" | grep -Eq '^(ALL PASS$|FAILED: )' || n=$((n + 1))
    echo "$n" > "$c/failed"
}
first_fail() { cat "$work/$1/glue.log" "$work/$1/config.log" | grep '^FAIL  ' | head -n1 | cut -c7-90; }
caught() {  # NAME COPY: the tests must report the broken link
    local n; n="$(cat "$work/$2/failed" 2> /dev/null || echo 0)"
    if (( n > 0 )); then ok "$1: reported by the tests ($n failed checks; first: $(first_fail "$2"))"
    else bad "$1: NOT reported by the tests"; fi
}
passes() {  # NAME COPY: the tests must still pass
    local n; n="$(cat "$work/$2/failed" 2> /dev/null || echo 99)"
    if (( n == 0 )); then ok "$1"; else bad "$1" "$n failed checks; first: $(first_fail "$2")"; fi
}

applied=""
for m in base m1 m2 m3 m3a m4; do
    fresh "$m"; good=1
    case "$m" in
        m1)  edit "$work/m1/Files/config.sh" 'ADEPT_REPLICA="$rep" ADEPT_SEED="$seed" ADEPT_SEED_SOURCE' 'ADEPT_REPLICA="$rep" ADEPT_SEED_SOURCE' || good=0 ;;
        m2)  edit "$work/m2/Files/config.sh" '        ($1 "") == (p "") {
            if (found' '        index($1, p) == 1 {
            if (found' || good=0 ;;
        m3)  edit "$work/m3/run_adept.sh" 'adept_write_run_meta "$TASK_PID" || exit $?' ':' || good=0
             edit "$work/m3/Files/files.sh" '  adept_write_run_meta "$PID" || exit $?' '  :' || good=0 ;;
        m3a) edit "$work/m3a/run_adept.sh" 'adept_write_run_meta "$TASK_PID" || exit $?' ':' || good=0 ;;
        m4)  for b in APG_gas APG_qm APG_resp; do
                 edit "$work/m4/1.AmorphousGeneration/$b.py" $'\napg_meta.apply_seed()\n' $'\n' || good=0
             done ;;
    esac
    if (( good )); then applied="$applied $m"; run_tests "$m" & else bad "$m could not be applied"; fi
done
wait

case " $applied " in *" base "*) passes "unchanged copy: the tests pass (otherwise the results below mean nothing)" base ;; esac
case " $applied " in *" m1 "*)  caught "M1 config.sh does not export ADEPT_SEED" m1 ;; esac
case " $applied " in *" m2 "*)  caught "M2 replica map searched by the start of the PID" m2 ;; esac
case " $applied " in *" m3 "*)  caught "M3 nothing calls adept_write_run_meta" m3 ;; esac
case " $applied " in *" m3a "*) passes "M3a only run_adept.sh stops calling it: Files/files.sh takes over and the run is still right" m3a ;; esac
case " $applied " in *" m4 "*)
    caught "M4 the builders do not call apg_meta.apply_seed()" m4
    # each of the three builder scripts is covered by a check of its own
    for b in APG_gas APG_qm APG_resp; do
        if grep '^FAIL  ' "$work/m4/glue.log" | grep -q "$b.py"; then ok "M4: a check that names $b.py failed"
        else bad "M4: no failed check names $b.py"; fi
    done ;;
esac

echo
if [[ $fails -eq 0 ]]; then echo "ALL PASS"; else echo "FAILED: $fails"; fi
exit $fails
