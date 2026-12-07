#!/usr/bin/env python3
"""Check the newest eq1 restart of running jobs (HTCondor spool) against the built cell.
   python early_check.py <tree> <out.csv> <label>=<run folder>=<cluster> ..."""
import csv, glob, os, re, subprocess, sys
from pathlib import Path
tree, out = sys.argv[1], sys.argv[2]
sys.path.insert(0, str(Path(tree) / "3.Analysis"))
import check_structure as CS
rows = []
for spec in sys.argv[3:]:
    label, folder = spec.split("=")
    smi = {}
    with open(Path(folder) / "SMILES.csv", newline="") as fh:
        for r in csv.reader(fh):
            if len(r) >= 2:
                smi[r[0].strip()] = r[1].strip()
    for d in sorted(glob.glob(f"cp/{label}/*")):
        pid = os.path.basename(d)
        rsts = glob.glob(f"{d}/{pid}_eq1_*.rst")
        if not rsts:
            continue
        rst = max(rsts, key=lambda p: int(re.search(r"_(\d+)\.rst$", p).group(1)))
        step = int(re.search(r"_(\d+)\.rst$", rst).group(1))
        built = f"{d}/amorphous_polymer_{pid}.lmps"
        data = f"{label}_{pid}_{step}.data"
        if not os.path.exists(data):
            subprocess.run(["lmp", "-restart2data", rst, data], capture_output=True)
        try:
            rep = CS.check(smi[pid], data, reference=built, hot=True, name=pid)
        except Exception as exc:
            rows.append({"run": label, "pid": pid, "step": step, "note": f"error: {exc}"}); continue
        db = rep["double_bonds"][0] if rep.get("double_bonds") else {}
        vb = rep.get("vs_built", {})
        sc = rep.get("stereocenters") or []
        rows.append({"run": label, "pid": pid, "step": step,
                     "db_target": db.get("target", ""), "db_n": db.get("n", ""), "db_cis": db.get("n_cis", ""),
                     "db_trans": db.get("n_trans", ""), "db_changed": vb.get("double_bonds_changed", ""),
                     "centers": sum(e.get("n") or 0 for e in sc) if sc else "",
                     "centers_inverted": vb.get("stereocenters_inverted", ""),
                     "acyl": "; ".join(f"{g['group']} {g.get('n_abnormal')}/{g['n']}" for g in rep.get("acyl_torsions", []) if g.get("n_abnormal") is not None),
                     "rings_speared": rep.get("rings_speared", ""), "note": " | ".join(rep.get("failures", []))[:200]})
        print(rows[-1], flush=True)
cols = ["run", "pid", "step", "db_target", "db_n", "db_cis", "db_trans", "db_changed", "centers", "centers_inverted", "acyl", "rings_speared", "note"]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for r in rows: w.writerow({k: r.get(k, "") for k in cols})
