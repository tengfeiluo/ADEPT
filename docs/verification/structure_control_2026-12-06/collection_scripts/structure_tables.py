#!/usr/bin/env python3
"""Markdown tables for the structure control report, from the CSV written by collect_structure.py.

    python structure_tables.py structure_control_summary.csv [build_test_key.csv] > tables.md
"""
import collections
import csv
import sys

R = list(csv.DictReader(open(sys.argv[1])))
NAME = {}
if len(sys.argv) > 2:
    for k in csv.DictReader(open(sys.argv[2])):
        NAME[k["PID"]] = k.get("polymer", "")
EXTRA = {"BG27": "PP, isotactic asked", "BG28": "PS, syndiotactic asked", "BG29": "trans-PBD", "BG30": "PMMA, meso 0.2 asked"}
NAME.update({k: v for k, v in EXTRA.items() if k not in NAME})


def n(r, k):
    try:
        return int(float(r[k]))
    except (ValueError, TypeError, KeyError):
        return 0


def name(r):
    return NAME.get(r.get("pid", ""), "")


runs = []
for r in R:
    if r["run"] not in runs:
        runs.append(r["run"])
by = collections.defaultdict(dict)                      # (run, pid) -> stage -> row
for r in R:
    if r.get("stage"):
        by[(r["run"], r["pid"])][r["stage"]] = r

print("## Status by run and stage\n")
print("| Run | Stage | Structures | Pass | Fail | Other |")
print("|---|---|---|---|---|---|")
for run in runs:
    for stage in ("build", "eq1", "eq2"):
        st = [r["status"] for r in R if r["run"] == run and r.get("stage") == stage]
        if st:
            print(f"| {run} | {stage} | {len(st)} | {st.count('PASS')} | {st.count('FAIL')} | {len(st) - st.count('PASS') - st.count('FAIL')} |")
    miss = [f"{r['task']} {r.get('pid', '')} ({r['status']}{': ' + r['failures'] if r.get('failures') else ''})"
            for r in R if r["run"] == run and not r.get("stage")]
    if miss:
        print(f"| {run} | no structure | {len(miss)} | | | {'; '.join(miss)} |")

print("\n## Builds\n")
print("| Run | PID | Polymer | Chains x units | Growth | Attempts | Closest contact at placement (A) | Linking atoms turned back | "
      "Packing placements | Check |")
print("|---|---|---|---|---|---|---|---|---|---|")
for r in R:
    if r.get("stage") == "build":
        print(f"| {r['run']} | {r['pid']} | {name(r)} | {r['n_chains']} x {r['n_units']} | {r['growth_relaxation']} | "
              f"{r['growth_attempts']} | {r['closest_contact_at_placement']} | {r['linking_atoms_turned_back']} | "
              f"{r['pack_attempts']} | {r['status']}{': ' + r['failures'] if r['failures'] else ''} |")

print("\n## Double bonds: built, after eq1, after eq2\n")
print("| Run | PID | Polymer | Target | Restraints (dihedrals) | Built cis/trans | eq1 cis/trans (changed) | eq2 cis/trans (changed) |")
print("|---|---|---|---|---|---|---|---|")
for (run, pid), st in by.items():
    b = st.get("build")
    if not b or not n(b, "db_n"):
        continue
    cells = []
    for s in ("eq1", "eq2"):
        e = st.get(s)
        cells.append(f"{e['db_cis']}/{e['db_trans']} ({e['db_changed_vs_built']})" if e else "not yet")
    rs = f"{b['restraint_setting']} ({b['restraint_dihedrals']})" if b["restraints_used"] == "True" else f"{b['restraint_setting']} (none)"
    print(f"| {run} | {pid} | {name(b)} | {b['db_target']} | {rs} | {b['db_cis']}/{b['db_trans']} | {cells[0]} | {cells[1]} |")

print("\n## Stereocenters: tacticity built, and inversions during equilibration\n")
print("| Run | PID | Polymer | Asked | Built meso/dyads (one chain) | Centers | Inverted by eq1 | Inverted by eq2 |")
print("|---|---|---|---|---|---|---|---|")
for (run, pid), st in by.items():
    b = st.get("build")
    if not b or not n(b, "centers"):
        continue
    inv = [st[s]["centers_inverted_vs_built"] if s in st else "not yet" for s in ("eq1", "eq2")]
    nch = max(n(b, "n_chains"), 1)
    print(f"| {run} | {pid} | {name(b)} | {b['tacticity_rule']} | {b['meso']}/{b['dyads']} | {b['centers']} | {inv[0]} | {inv[1]} |")

print("\n## Amides, esters, carbonates: built, after eq1, after eq2\n")
print("| Run | PID | Polymer | Restraints (dihedrals) | Built | eq1 | eq2 |")
print("|---|---|---|---|---|---|---|")
for (run, pid), st in by.items():
    b = st.get("build")
    if not b or not b["acyl"]:
        continue
    rs = f"{b['restraint_setting']} ({b['restraint_dihedrals']})" if b["restraints_used"] == "True" else f"{b['restraint_setting']} (none)"
    print(f"| {run} | {pid} | {name(b)} | {rs} | {b['acyl']} | {st['eq1']['acyl'] if 'eq1' in st else 'not yet'} | "
          f"{st['eq2']['acyl'] if 'eq2' in st else 'not yet'} |")

print("\n## Rings, bonds and contacts after equilibration\n")
print("| Run | Stage | Structures | With rings | With a bond through a ring | Largest bond deviation (A) | With contacts below 0.9 A |")
print("|---|---|---|---|---|---|---|")
for run in runs:
    for stage in ("build", "eq1", "eq2"):
        rr = [r for r in R if r["run"] == run and r.get("stage") == stage and r["status"] in ("PASS", "FAIL")]
        if rr:
            dev = [float(r["bond_max_dev_A"]) for r in rr if r["bond_max_dev_A"] not in ("", None)]
            print(f"| {run} | {stage} | {len(rr)} | {sum(n(r, 'rings') > 0 for r in rr)} | {sum(n(r, 'rings_speared') > 0 for r in rr)} | "
                  f"{max(dev) if dev else ''} | {sum(n(r, 'contacts_below_limit') > 0 for r in rr)} |")

fails = [r for r in R if r.get("status") == "FAIL"]
print("\n## Every failed stage\n")
if not fails:
    print("None.")
else:
    print("| Run | PID | Polymer | Stage | Failure |")
    print("|---|---|---|---|---|")
    for r in fails:
        print(f"| {r['run']} | {r['pid']} | {name(r)} | {r['stage']} | {r['failures']} |")
