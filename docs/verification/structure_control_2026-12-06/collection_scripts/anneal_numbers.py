#!/usr/bin/env python3
"""Numbers for sections 6 and 7 of the structure-control record, from structure_control_summary.csv.
usage: anneal_numbers.py structure_control_summary.csv build_test_key.csv
Runs made with fix restrain (labelled 'superseded' by collect_structure.py) are left out."""
import csv, re, sys
from collections import defaultdict
rows = [r for r in csv.DictReader(open(sys.argv[1])) if "superseded" not in r["run"]]
name = {r["PID"]: r["polymer"] for r in csv.DictReader(open(sys.argv[2]))}
name.update({"BG27": "PP, isotactic asked", "BG28": "PS, syndiotactic asked", "BG29": "trans-PBD", "BG30": "PMMA, meso 0.2 asked"})
by = defaultdict(dict)
for r in rows:
    by[(r["run"], r["pid"])][r["stage"]] = r
def restrained(c):
    b = c.get("build")
    return bool(b) and b["restraint_dihedrals"] not in ("", "0", "none")
def acyl(r, kind):
    m = re.search(kind + r" (\d+)/(\d+) not", r["acyl"]) if r else None
    return (int(m.group(1)), int(m.group(2))) if m else None
print("## cells by group and stage (status counts)")
for grp, test in (("unrestrained", lambda c: not restrained(c)), ("restrained", restrained)):
    for st in ("build", "eq1", "eq2"):
        cs = [c[st] for c in by.values() if test(c) and st in c]
        print(f"{grp:13s} {st:5s} cells {len(cs):3d} pass {sum(r['status']=='PASS' for r in cs):3d} fail {sum(r['status']=='FAIL' for r in cs)}")
print("\n## double bonds with a target: changed since the build / total")
for grp, test in (("unrestrained", lambda c: not restrained(c)), ("restrained", restrained)):
    for st in ("eq1", "eq2"):
        cs = [c[st] for c in by.values() if test(c) and st in c and c[st]["db_n"] not in ("", "0")]
        print(f"{grp:13s} {st}: cells {len(cs)}, changed {sum(int(r['db_changed_vs_built'] or 0) for r in cs)} of {sum(int(r['db_n']) for r in cs)}")
print("\n## stereocenters inverted since the build / total (all cells that have stereocenters)")
for st in ("eq1", "eq2"):
    cs = [c[st] for c in by.values() if st in c and c[st]["centers"] not in ("", "0")]
    print(f"{st}: cells {len(cs)}, inverted {sum(int(r['centers_inverted_vs_built'] or 0) for r in cs)} of {sum(int(r['centers']) for r in cs)}")
print("\n## rings: cells with rings, bonds through a ring; largest bond deviation")
for st in ("build", "eq1", "eq2"):
    cs = [c[st] for c in by.values() if st in c]
    wr = [r for r in cs if r["rings"] not in ("", "0")]
    print(f"{st}: cells {len(cs)}, with rings {len(wr)}, speared {sum(int(r['rings_speared'] or 0) for r in cs)}, largest bond deviation {max(float(r['bond_max_dev_A']) for r in cs):.3f} A, cells with contacts {sum(int(r['contacts_below_limit'] or 0) > 0 for r in cs)}")
for kind, label in (("ester", "esters not Z"), ("secondary amide", "amides not trans"), ("carbonate", "carbonate torsions not Z")):
    print(f"\n## {label}")
    for grp, test in (("unrestrained", lambda c: not restrained(c)), ("restrained", restrained)):
        for st in ("eq1", "eq2"):
            v = [(k, acyl(c.get(st), "^" + kind if kind == "ester" else kind)) for k, c in sorted(by.items()) if test(c)]
            v = [(k, a) for k, a in v if a]
            if v:
                print(f"{grp:13s} {st}: cells {len(v)}, {sum(a[0] for _, a in v)} of {sum(a[1] for _, a in v)}; " +
                      ", ".join(f"{name.get(k[1], k[1])} [{k[0]}] {a[0]}/{a[1]}" for k, a in v))
print("\n## every polymer of the test bed in the default-setting runs (def, def2, def4; RESP: defq, defq4)")
for run in ("def", "def2", "def4", "defq", "defq4", "all4", "off"):
    for (rn, pid), c in sorted(by.items(), key=lambda kv: kv[0][1]):
        if rn != run: continue
        print(f"{run:6s} {pid} {name.get(pid, pid):24s} " + " ".join(f"{st}={c[st]['status'] if st in c else '-':4s}" for st in ("build", "eq1", "eq2")) + ("  restrained" if restrained(c) else ""))
