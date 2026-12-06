#!/bin/bash
# Tests of Files/config.sh. Run: bash tests/test_config.sh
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
  "adept_load_config >/dev/null; adept_write_run_meta P1R1 >/dev/null; python3 -c \"import sys; sys.path.insert(0, '$root/3.Analysis'); import adept_stats as A; m = A.run_meta(); print(m['base_pid'], m['replica'], m['seed'], m['engine'])\""
echo; [[ $fails -eq 0 ]] && echo "ALL PASS" || echo "FAILED: $fails"
exit $fails
