#!/usr/bin/env python3
"""ADEPT2 standing structure check: one pipeline step after the build and after each equilibration stage.

    python 3.Analysis/structure_step.py PID build|eq1|eq2 [--root DIR] [--smiles-file FILE] [--force]

Runs 3.Analysis/check_structure.py on the structure of the stage and writes

    <PID>_structure_check_<stage>.json     the full report of check_structure.py
    <PID>_STRUCTURE_<STAGE>.result.json    common result file (schema adept2-result-1): value 1 = pass, 0 = fail

next to the structure:

    build   POLYMER_DATA/MODEL/<PID>/amorphous_polymer_<PID>.lmps
    eq1     POLYMER_DATA/OPTIMIZATION/<PID>/<PID>_eq1.data      compared with the built cell
    eq2     POLYMER_DATA/OPTIMIZATION/<PID>/<PID>_eq2.data      compared with the built cell

What fails. Everything check_structure.py fails (topology, a double bond or stereocenter that is not
what the SMILES says, tacticity, cis amides or E esters above the limits, a bond through a ring, net
charge, bond lengths, close contacts), and for eq1 and eq2 also any change of configuration against
the built cell: a stereocenter that inverted, or a double bond that changed between cis and trans
(with or without a cis/trans mark in the SMILES). Classical MD cannot break a bond, so such a change
means the structure went through a state it should not reach (see docs/verification/structure_control.md).

Two exceptions. The eq1 cell is at 1000 K, where the amide and ester populations are not those of the
material: there they are reported and do not fail the stage (they do at the build and after eq2).
Carbonates, carbamates and ureas are never restrained and both forms are populated at room
temperature: they are reported at every stage and fail only when ADEPT_CARBONATE_E_MAX gives a limit
(a fraction, for example 0.3).

Exit code: 0 on pass; 3 on fail, which stops the pipeline (run_adept.sh runs under set -e). With
ADEPT_STRUCTURE_STRICT=0 a failure is written to the result file and the log and the exit code is 0.
A stage whose result file belongs to the same structure file (SHA-1 of the file) is not checked again;
the stored outcome is returned (so a run that failed fails again when it is resubmitted). --force
checks again.

The SMILES comes from the SMILES file (--smiles-file, $SMILES_FILE, or SMILES.csv in the root), the
tacticity target from the builder's record POLYMER_DATA/MODEL/<PID>/<PID>_structure_build.json (else
$ADEPT_TACTICITY, else atactic). Without RDKit or without a SMILES only ring spearing and the sanity
limits are checked (status PARTIAL, value empty), which does not stop the run.
"""
import argparse
import csv
import hashlib
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_structure as CS  # noqa: E402

STAGES = ("build", "eq1", "eq2")
HOT_STAGES = ("eq1",)        # the eq1 cell is at the anneal temperature (1000 K)
EXIT_FAIL = 3


def stage_paths(root, pid, stage):
    """(structure of the stage, built cell, folder for the output)."""
    model = Path(root) / "POLYMER_DATA" / "MODEL" / pid
    opt = Path(root) / "POLYMER_DATA" / "OPTIMIZATION" / pid
    built = model / f"amorphous_polymer_{pid}.lmps"
    if stage == "build":
        return built, built, model
    return opt / f"{pid}_{stage}.data", built, opt


def find_smiles(pid, smiles_file):
    """Repeat-unit SMILES of the PID from a PID,SMILES file; '' when not found."""
    if not smiles_file or not Path(smiles_file).is_file():
        return ""
    with open(smiles_file, newline="") as fh:
        for row in csv.reader(fh):
            if len(row) >= 2 and row[0].strip() == pid:
                return row[1].strip()
    return ""


def build_record(root, pid):
    f = Path(root) / "POLYMER_DATA" / "MODEL" / pid / f"{pid}_structure_build.json"
    try:
        return json.loads(f.read_text())
    except (OSError, ValueError):
        return {}


def restraint_info(root, pid):
    """What the builder wrote for the hot stages, and whether the pipeline uses it."""
    f = Path(root) / "POLYMER_DATA" / "MODEL" / pid / f"{pid}_structure_restraints.inc"
    setting = os.environ.get("ADEPT_STRUCTURE_RESTRAIN", "double_bonds")
    n = 0
    if f.is_file():
        n = sum(1 for line in f.read_text().splitlines() if line.strip().startswith("create_bonds single/dihedral"))
    used = n > 0 and setting.lower() not in ("off", "0", "no", "none", "false")
    return {"setting": setting, "file": f.name if f.is_file() else "", "n_dihedrals": n, "used_in_hot_stages": used}


def extra_failures(rep, stage, have_built):
    """Changes of configuration against the built cell (eq1, eq2)."""
    out = []
    if stage == "build" or rep.get("status") == "PARTIAL":
        return out
    ref = rep.get("reference")
    if not have_built:
        out.append("no built cell to compare with")
    elif ref is None:
        pass                                   # the structure itself does not match the SMILES: already a failure
    elif "changes" not in ref:
        out.append("not comparable with the built cell: " + (ref.get("problem") or "topology differs"))
    else:
        ch = ref["changes"]
        n = ch["stereocenters_inverted"]["n_changed"]
        if n:
            out.append(f"{n} of {ch['stereocenters_inverted']['n']} stereocenters inverted since the build")
        n = ch["double_bonds_changed"]["n_changed"]
        if n:
            out.append(f"{n} of {ch['double_bonds_changed']['n']} double bonds changed between cis and trans since the build")
    return out


def summary(rep):
    """The numbers of the report that go into the result file."""
    d = {"status": rep["status"], "failures": rep["failures"], "warnings": rep["warnings"]}
    t = rep.get("topology")
    if t:
        d["topology_ok"] = t["ok"]
        d["n_chains"], d["n_units"] = t.get("n_molecules"), t.get("n_units")
    d["double_bonds"] = [{k: e.get(k) for k in ("atoms", "where", "target", "n", "n_cis", "n_trans", "n_wrong", "n_twisted")}
                         for e in rep.get("double_bonds", [])]
    d["stereocenters"] = [{k: e.get(k) for k in ("atom", "where", "target", "n", "n_wrong", "n_dyads", "n_meso",
                                                  "meso_fraction", "tacticity_target", "tacticity_ok", "p_value")}
                          for e in rep.get("stereocenters", [])]
    d["acyl_torsions"] = [{k: g.get(k) for k in ("group", "target", "n", "n_abnormal", "fraction_abnormal")}
                          for g in rep.get("acyl_torsions", [])]
    sp, sa = rep["ring_spearing"], rep["sanity"]
    d["rings"], d["rings_speared"] = sp["n_rings"], sp["n_speared"]
    d["net_charge_e"] = sa["net_charge"]
    d["bond_max_dev_A"] = sa["bonds"]["max_abs_dev"]
    d["contacts_below_limit"] = sa["contacts"]["n_below_fail"]
    ref = rep.get("reference")
    if ref and "changes" in ref:
        ch = ref["changes"]
        d["vs_built"] = {"stereocenters_inverted": ch["stereocenters_inverted"]["n_changed"],
                         "stereocenters": ch["stereocenters_inverted"]["n"],
                         "double_bonds_changed": ch["double_bonds_changed"]["n_changed"],
                         "double_bonds": ch["double_bonds_changed"]["n"],
                         "acyl_changed": {g: [v["n_changed"], v["n"]] for g, v in ch["acyl_changed"].items()}}
    return d


def run_stage(root, pid, stage, smiles_file="", force=False, quiet=False):
    """Check one stage. Returns (status, result file path or None). status: PASS, FAIL, PARTIAL or MISSING."""
    import adept_stats as A
    data, built, outdir = stage_paths(root, pid, stage)
    prop = f"STRUCTURE_{stage.upper()}"
    res = A.result_path(pid, prop, outdir)
    if not data.is_file():
        print(f"[STRUCT][ERROR] {pid} {stage}: structure file not found: {data}")
        return "MISSING", None
    sha1 = hashlib.sha1(data.read_bytes()).hexdigest()
    lim = os.environ.get("ADEPT_CARBONATE_E_MAX", "").strip()
    CS.CARBONATE_E_MAX = float(lim) if lim else None
    rule = {"amide_cis_max": CS.AMIDE_CIS_MAX, "ester_e_max": CS.ESTER_E_MAX, "carbonate_e_max": CS.CARBONATE_E_MAX,
            "hot": stage in HOT_STAGES,
            "bond_dev_fail": CS.BOND_DEV_FAIL_HOT if stage in HOT_STAGES else CS.BOND_DEV_FAIL}
    if res.is_file() and not force:
        try:
            old = A.read_result(res)
            if old["details"]["structure_sha1"] != sha1:
                raise KeyError("structure changed")
            if old["details"].get("rule") != rule:
                raise KeyError("limits changed")
            status = old["details"]["status"]
            print(f"[STRUCT] {pid} {stage}: already checked, {status} ({res.name})"
                  + ("" if status != "FAIL" else ": " + " | ".join(old["details"]["failures"])))
            return status, res
        except (ValueError, KeyError, OSError):
            pass
    smiles = find_smiles(pid, smiles_file)
    rec = build_record(root, pid)
    smiles = smiles or rec.get("smiles", "")
    tacticity = str(rec.get("tacticity") or os.environ.get("ADEPT_TACTICITY") or "atactic")
    reference = None if stage == "build" else (str(built) if built.is_file() else None)
    rep = CS.check(smiles, str(data), reference=reference, tacticity=tacticity, name=f"{pid} {stage}",
                   hot=stage in HOT_STAGES)
    extra = extra_failures(rep, stage, reference is not None)
    if extra:
        rep["failures"] = rep["failures"] + extra
        rep["status"] = "FAIL"
    rep["stage"] = stage
    with open(outdir / f"{pid}_structure_check_{stage}.json", "w") as fh:
        json.dump(rep, fh, indent=1)
        fh.write("\n")
    details = summary(rep)
    details.update(stage=stage, structure=data.name, structure_sha1=sha1, reference=built.name if reference else "",
                   smiles=smiles, tacticity_rule=tacticity, rule=rule, restraints=restraint_info(root, pid),
                   report=f"{pid}_structure_check_{stage}.json")
    value = None if rep["status"] == "PARTIAL" else (1.0 if rep["status"] == "PASS" else 0.0)
    res = A.write_result(pid, prop, value, "1 = pass, 0 = fail",
                         method="check_structure.py: structure against the repeat-unit SMILES"
                                + ("" if stage == "build" else " and against the built cell"),
                         details=details, meta=A.run_meta(), directory=outdir)
    if not quiet:
        print(CS.text_report(rep))
    print(f"[STRUCT] {pid} {stage}: {rep['status']} ({res.name})"
          + ("" if rep["status"] != "FAIL" else ": " + " | ".join(rep["failures"])))
    return rep["status"], res


def main(argv=None):
    ap = argparse.ArgumentParser(description="ADEPT2 standing structure check for one pipeline stage.")
    ap.add_argument("pid")
    ap.add_argument("stage", choices=STAGES)
    ap.add_argument("--root", default=os.environ.get("initial_dir", "."), help="pipeline folder (holds POLYMER_DATA)")
    ap.add_argument("--smiles-file", default="")
    ap.add_argument("--force", action="store_true", help="check again even when a result file is there")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    smiles_file = a.smiles_file or os.environ.get("SMILES_FILE", "") or str(Path(a.root) / "SMILES.csv")
    status, _res = run_stage(a.root, a.pid, a.stage, smiles_file, a.force, a.quiet)
    strict = os.environ.get("ADEPT_STRUCTURE_STRICT", "1") != "0"
    if status in ("FAIL", "MISSING"):
        if strict:
            print(f"[STRUCT][ERROR] {a.pid} {a.stage}: the run stops here (ADEPT_STRUCTURE_STRICT=0 lets it go on)")
            return EXIT_FAIL
        print(f"[STRUCT][WARN] {a.pid} {a.stage}: {status}, going on because ADEPT_STRUCTURE_STRICT=0")
    elif status == "PARTIAL":
        print(f"[STRUCT][WARN] {a.pid} {a.stage}: only ring spearing and sanity limits were checked (no SMILES or no RDKit)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
