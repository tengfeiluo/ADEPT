#!/usr/bin/env python3
"""Structure check of every stage found in OSPool run folders, as one table.

    python collect_structure.py <ADEPT tree> <out.csv> <label>=<run folder>[:<ADEPT_STRUCTURE_RESTRAIN>] ...

A run folder holds SMILES.csv and POLYMER_DATA_full/<task>/POLYMER_DATA/... For every task and every
stage whose structure file is there (build, eq1, eq2) this runs 3.Analysis/structure_step.py of the
given tree (stored outcomes are reused) and writes one row. Nothing stops on a failed stage.
"""
import csv
import json
import os
import sys
from pathlib import Path

tree, out_csv, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
sys.path.insert(0, str(Path(tree) / "3.Analysis"))
import adept_stats as A  # noqa: E402
import structure_step as S  # noqa: E402

COLS = ["run", "task", "pid", "smiles", "stage", "status", "n_chains", "n_units",
        "db_target", "db_n", "db_cis", "db_trans", "db_wrong", "db_changed_vs_built",
        "centers", "centers_inverted_vs_built", "dyads", "meso", "tacticity_rule",
        "acyl", "acyl_changed_vs_built", "rings", "rings_speared", "bond_max_dev_A", "contacts_below_limit",
        "restraint_setting", "restraint_dihedrals", "restraints_used",
        "growth_relaxation", "growth_attempts", "closest_contact_at_placement", "linking_atoms_turned_back",
        "pack_attempts", "failures", "warnings"]
rows = []
for spec in runs:
    label, rest = spec.split("=", 1)
    base_label = label
    folder, _, setting = rest.partition(":")
    if setting:
        os.environ["ADEPT_STRUCTURE_RESTRAIN"] = setting
    else:
        os.environ.pop("ADEPT_STRUCTURE_RESTRAIN", None)
    folder = Path(folder)
    smiles_file = str(folder / "SMILES.csv")
    tasks = sorted((p for p in (folder / "POLYMER_DATA_full").iterdir() if p.is_dir()), key=lambda p: int(p.name))
    for troot in tasks:
        model = troot / "POLYMER_DATA" / "MODEL"
        pids = sorted(p.name for p in model.iterdir() if p.is_dir()) if model.is_dir() else []
        if not pids:
            rows.append({"run": base_label, "task": troot.name, "status": "no output yet"})
            continue
        for pid in pids:
            rec = S.build_record(troot, pid)
            # runs made with the first form of the restraints (fix restrain, which loses forces in parallel
            # runs) are kept apart: they are not results
            rf = model / pid / f"{pid}_structure_restraints.inc"
            old_form = rf.is_file() and any(ln.startswith("fix ") for ln in rf.read_text().splitlines())
            label = base_label + (" (fix restrain, superseded)" if old_form else "")
            any_stage = False
            for stage in S.STAGES:
                data, _built, outdir = S.stage_paths(troot, pid, stage)
                if not data.is_file():
                    continue
                any_stage = True
                try:
                    status, res = S.run_stage(troot, pid, stage, smiles_file, quiet=True)
                    d = A.read_result(res)["details"]
                except Exception as exc:
                    rows.append({"run": label, "task": troot.name, "pid": pid, "stage": stage, "status": f"error: {exc}"})
                    continue
                db = d["double_bonds"][0] if d.get("double_bonds") else {}
                sc = d.get("stereocenters") or []
                vb = d.get("vs_built", {})
                r = d.get("restraints", {})
                rows.append({
                    "run": label, "task": troot.name, "pid": pid, "smiles": d.get("smiles", ""), "stage": stage,
                    "status": status, "n_chains": d.get("n_chains"), "n_units": d.get("n_units"),
                    "db_target": db.get("target") or ("none" if db else ""), "db_n": db.get("n", ""),
                    "db_cis": db.get("n_cis", ""), "db_trans": db.get("n_trans", ""), "db_wrong": db.get("n_wrong", ""),
                    "db_changed_vs_built": vb.get("double_bonds_changed", ""),
                    "centers": sum(e.get("n") or 0 for e in sc) if sc else "",
                    "centers_inverted_vs_built": vb.get("stereocenters_inverted", ""),
                    "dyads": sc[0].get("n_dyads") if sc else "", "meso": sc[0].get("n_meso") if sc else "",
                    "tacticity_rule": d.get("tacticity_rule", ""),
                    "acyl": "; ".join(f"{g['group']} {g.get('n_abnormal')}/{g['n']} not {g['target']}" if g.get("n_abnormal") is not None
                                      else f"{g['group']} n={g['n']} (no target)" for g in d.get("acyl_torsions", [])),
                    "acyl_changed_vs_built": "; ".join(f"{g} {v[0]}/{v[1]}" for g, v in vb.get("acyl_changed", {}).items()),
                    "rings": d.get("rings"), "rings_speared": d.get("rings_speared"),
                    "bond_max_dev_A": None if d.get("bond_max_dev_A") is None else round(d["bond_max_dev_A"], 3),
                    "contacts_below_limit": d.get("contacts_below_limit"),
                    "restraint_setting": r.get("setting"),
                    "restraint_dihedrals": (sum(1 for ln in rf.read_text().splitlines() if ln.strip().startswith("dihedral"))
                                            if old_form else r.get("n_dihedrals")),
                    "restraints_used": True if old_form else r.get("used_in_hot_stages"),
                    "growth_relaxation": rec.get("growth_relaxation", "md (before the option existed)" if rec else ""),
                    "growth_attempts": rec.get("growth_attempts"),
                    "closest_contact_at_placement": None if rec.get("closest_contact_at_placement") is None
                    else round(rec["closest_contact_at_placement"], 2),
                    "linking_atoms_turned_back": rec.get("linking_atoms_turned_back"),
                    "pack_attempts": rec.get("pack_attempts"),
                    "failures": " | ".join(d.get("failures", [])), "warnings": " | ".join(d.get("warnings", []))})
            if not any_stage:
                rows.append({"run": label, "task": troot.name, "pid": pid, "status": "no structure file",
                             "growth_attempts": rec.get("growth_attempts"),
                             "failures": " | ".join(rec.get("check_chain_failures", []) or [])})
with open(out_csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS)
    w.writeheader()
    for r in rows:
        w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in COLS})
print(f"{len(rows)} rows -> {out_csv}")
by = {}
for r in rows:
    by.setdefault((r["run"], r.get("stage", "-")), []).append(r["status"])
for (run, stage), st in sorted(by.items()):
    print(f"  {run:36s} {stage:6s} " + ", ".join(f"{s}: {st.count(s)}" for s in sorted(set(st))))
