#!/usr/bin/env python3
"""Tests of the shared QM charges (1.AmorphousGeneration/apg_charges.py and their use in
APG_qm.py). The builder is the real APG_qm.py, run with the stand-ins of tests/builder_fakes
(no pysimm, RDKit or Psi4 needed). Run:  python tests/test_shared_charges.py     (a few seconds)"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
APG = ROOT / "1.AmorphousGeneration"
FAKES = ROOT / "tests" / "builder_fakes"
sys.path.insert(0, str(APG))
import apg_charges as C  # noqa: E402

FAILS = []


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {'' if cond else info}")


def raises(fn, *a, **k):
    try:
        fn(*a, **k)
    except C.ChargeFileError as exc:
        return str(exc)
    return ""


def module_tests(tmp):
    el = ["C", "C", "H", "H"]
    q = [-0.3, 0.1, 0.1, 0.1]
    f = tmp / "A_monomer_charges.json"
    rec = C.save(f, " *CC* ", "resp", el, q, "fit", fit_pid="A", fit_seed=7, qm={"charge_method": "HF"},
                 geometry=[(0, 0, 0), (1.5, 0, 0), (0, 1, 0), (1.5, 1, 0)], code_commit="abc")
    check("save: record carries schema, upper-case scheme, stripped SMILES, text seed",
          rec["schema"] == C.SCHEMA and rec["scheme"] == "RESP" and rec["smiles"] == "*CC*" and rec["fit_seed"] == "7")
    back = C.load(f, "*CC*", "RESP", el)
    check("load: round trip gives the same charges, bit for bit", back["charges"] == q)
    check("load: SMILES compared after stripping blanks", C.load(f, "  *CC*\n", "resp", el)["charges"] == q)
    check("load: other SMILES text is refused", "fitted for SMILES" in raises(C.load, f, "*C(C)*", "RESP", el))
    check("load: unknown SMILES of the build is refused", "unknown" in raises(C.load, f, "", "RESP", el))
    check("load: other scheme is refused", "holds RESP charges" in raises(C.load, f, "*CC*", "ESP", el))
    check("load: other atom count is refused", "atoms in the file" in raises(C.load, f, "*CC*", "RESP", el + ["H"]))
    check("load: other element at one atom is refused, and the atom is named",
          "atom 3 is H in the file and O" in raises(C.load, f, "*CC*", "RESP", ["C", "C", "O", "H"]))
    check("save: wrong number of charges is refused", "3 charges for 4 atoms" in raises(C.save, tmp / "x.json", "*CC*", "RESP", el, q[:3], "fit"))
    check("save: charges that do not sum to zero are refused", "not zero" in raises(C.save, tmp / "x.json", "*CC*", "RESP", el, [0.1, 0.1, 0.1, 0.1], "fit"))
    check("save: a sum inside the tolerance is accepted", C.save(tmp / "tol.json", "*CC*", "RESP", el, [-0.3, 0.1, 0.1, 0.10005], "fit")["n_atoms"] == 4)
    check("save: a sum just outside the tolerance is refused", "not zero" in raises(C.save, tmp / "x.json", "*CC*", "RESP", el, [-0.3, 0.1, 0.1, 0.1002], "fit"))
    check("save: NaN is refused", "not a finite number" in raises(C.save, tmp / "x.json", "*CC*", "RESP", el, [float("nan"), 0, 0, 0], "fit"))
    check("save: a refused record leaves no file", not (tmp / "x.json").exists() and not (tmp / "x.json.tmp").exists())
    try:
        C.save(tmp / "x.json", "*CC*", "RESP", el, q, "guess")
        bad_source = False
    except ValueError:
        bad_source = True
    check("save: source must be fit or file", bad_source)

    def damaged(name, change):
        d = json.loads(f.read_text())
        change(d)
        p = tmp / name
        p.write_text(json.dumps(d))
        return p
    check("read: other schema is refused", "not a charge file" in raises(C.read, damaged("d1.json", lambda d: d.update(schema="other"))))
    check("read: missing key is refused", "'charges' is missing" in raises(C.read, damaged("d2.json", lambda d: d.pop("charges"))))
    check("read: charges and elements of different length are refused", "charges for" in raises(C.read, damaged("d3.json", lambda d: d["charges"].pop())))
    check("read: a text where a number belongs is refused", "not a finite number" in raises(C.read, damaged("d4.json", lambda d: d["charges"].__setitem__(0, "x"))))
    check("read: an edited charge (sum no longer zero) is refused", "not zero" in raises(C.read, damaged("d5.json", lambda d: d["charges"].__setitem__(0, 0.3))))
    (tmp / "d6.json").write_text("{not json")
    check("read: a broken file is refused", "cannot be read" in raises(C.read, tmp / "d6.json"))
    check("read: a missing file is refused", "cannot be read" in raises(C.read, tmp / "nothing.json"))

    # resolve
    d = tmp / "charges"
    d.mkdir()
    shutil.copy(f, d / "A_monomer_charges.json")
    C.save(d / "A_r2_monomer_charges.json", "*CC*", "RESP", el, q, "fit")
    check("resolve: empty spec means fit as before", C.resolve("", root=tmp, pid="A_r1", base_pid="A") == "")
    check("resolve: folder -> file of the base polymer", C.resolve(d, pid="A_r1", base_pid="A") == os.path.abspath(d / "A_monomer_charges.json"))
    check("resolve: base polymer comes before the PID", C.resolve(d, pid="A_r2", base_pid="A").endswith("/A_monomer_charges.json"))
    check("resolve: no base polymer -> file of the PID", C.resolve(d, pid="A_r2", base_pid="").endswith("/A_r2_monomer_charges.json"))
    check("resolve: relative spec is taken from root", C.resolve("charges", root=tmp, pid="A") == os.path.abspath(d / "A_monomer_charges.json"))
    check("resolve: a file is taken as it is", C.resolve(f, pid="Z") == os.path.abspath(f))
    check("resolve: folder without a file for the polymer stops", "no charge file for this polymer" in raises(C.resolve, d, pid="B_r1", base_pid="B"))
    check("resolve: a path that does not exist stops", "neither a file nor a folder" in raises(C.resolve, tmp / "nowhere", pid="A"))

    # collect: fits only, one per polymer
    runs = tmp / "runs"
    (runs / "1" / "MODEL" / "A").mkdir(parents=True)
    (runs / "2" / "MODEL" / "B").mkdir(parents=True)
    (runs / "3" / "MODEL" / "A_r1").mkdir(parents=True)
    shutil.copy(f, runs / "1" / "MODEL" / "A" / "A_monomer_charges.json")
    C.save(runs / "2" / "MODEL" / "B" / "B_monomer_charges.json", "*CC(*)C", "RESP", el, q, "fit", fit_pid="B")
    C.save(runs / "3" / "MODEL" / "A_r1" / "A_r1_monomer_charges.json", "*CC*", "RESP", el, q, "file", fit_pid="A")
    got = C.collect(runs, tmp / "col")
    check("collect: one file per fitted polymer, copies of charges that were read are left out",
          [g[0] for g in got] == ["A", "B"] and sorted(p.name for p in (tmp / "col").iterdir()) == ["A_monomer_charges.json", "B_monomer_charges.json"])
    check("collect: the copy is byte-identical", C.sha256_of(tmp / "col" / "A_monomer_charges.json") == C.sha256_of(f))
    check("collect: collecting the same fits again is fine", len(C.collect(runs, tmp / "col")) == 2)
    (runs / "4" / "MODEL" / "A").mkdir(parents=True)
    C.save(runs / "4" / "MODEL" / "A" / "A_monomer_charges.json", "*CC*", "RESP", el, [-0.2, 0.0, 0.1, 0.1], "fit", fit_pid="A")
    check("collect: two different fits of one polymer stop", "two different fits for A" in raises(C.collect, runs, tmp / "col2"))
    shutil.rmtree(runs / "4")
    C.save(tmp / "col" / "B_monomer_charges.json", "*CC(*)C", "RESP", el, [-0.2, 0.0, 0.1, 0.1], "fit", fit_pid="B")
    check("collect: an existing, different file in the target is not overwritten", "exists and differs" in raises(C.collect, runs, tmp / "col"))
    check("collect: a folder without fits stops", "no fitted charge file" in raises(C.collect, tmp / "charges" / "..", tmp / "col3") or
          "no fitted charge file" in raises(C.collect, runs / "3", tmp / "col3"))
    check("max_abs_difference", abs(C.max_abs_difference({"elements": el, "charges": q}, {"elements": el, "charges": [-0.2, 0.0, 0.1, 0.1]}) - 0.1) < 1e-12)
    r = subprocess.run([sys.executable, "-B", str(APG / "apg_charges.py"), "collect", str(runs), str(tmp / "col4")], capture_output=True, text=True)
    check("command line: collect works and lists the polymers", r.returncode == 0 and "A:" in r.stdout and "B:" in r.stdout, r.stdout + r.stderr)
    r = subprocess.run([sys.executable, "-B", str(APG / "apg_charges.py"), "collect", str(runs / "3"), str(tmp / "col5")], capture_output=True, text=True)
    check("command line: an error gives exit code 1 and a message", r.returncode == 1 and "[ERROR]" in r.stdout)


def builder_tests(tmp):
    """The real APG_qm.py with the stand-in chemistry: fit, reuse, and every refusal."""
    box = tmp / "box"
    shutil.copytree(APG, box / "1.AmorphousGeneration")
    (box / "SMILES.csv").write_text("PID,SMILES\nPX,*CC*\nPX_r1,*CC*\nPX_r2,*CC*\nPX_r3,*CC*\nPY,*CC*\nPY_r1,*CC*\nQ1,*CCC*\nQ2,*CC*\nQ3,*CC*\nQ4,*CC*\nQ5,*CC*\nG1,*CC*\n")
    qmlog = tmp / "qm.log"

    def apg(pid, script="APG_qm.py", **env):
        e = {"PATH": "/usr/bin:/bin", "FAKE_QM_LOG": str(qmlog)}
        e.update({k: str(v) for k, v in env.items()})
        r = subprocess.run([sys.executable, "-B", str(FAKES / "run_real_apg.py"), script, pid, "1"],
                           cwd=box / "1.AmorphousGeneration", env=e, capture_output=True, text=True)
        return r.stdout + r.stderr

    def model(pid):
        return box / "POLYMER_DATA" / "MODEL" / pid

    def rec(pid):
        return json.loads((model(pid) / f"{pid}_monomer_charges.json").read_text())

    def meta(pid):
        return json.loads((model(pid) / f"{pid}_builder_meta.json").read_text())

    def fits():
        return len(qmlog.read_text().splitlines()) if qmlog.exists() else 0

    # --- two independent fits differ (the problem), as in the build test
    apg("PX", ADEPT_SEED=11)
    apg("PY", ADEPT_SEED=12)
    a, b = rec("PX"), rec("PY")
    check("fit: the build writes its charge file", a["source"] == "fit" and a["fit_pid"] == "PX" and a["fit_seed"] == "11" and a["smiles"] == "*CC*" and a["scheme"] == "RESP")
    check("fit: the file holds every atom of the capped unit, neutral", a["n_atoms"] == 8 and a["elements"] == ["C", "C"] + ["H"] * 6 and abs(sum(a["charges"])) < 1e-9)
    check("fit: QM settings and geometry are recorded", a["qm"].get("charge_method") == "HF" and a["qm"].get("opt_method") == "wb97m-d3bj" and len(a["geometry_xyz"]) == 8)
    check("fit: builder record says charge_source = fit and has no file keys", meta("PX")["charge_source"] == "fit" and "charge_file" not in meta("PX"))
    check("fit: charge_method_applied is still resp", meta("PX")["charge_method_applied"] == "resp" and meta("PX")["charge_by_stage"] == {"monomer_fit": "resp"})
    check("two separate fits give different charges (what sharing removes)", C.max_abs_difference(a, b) > 1e-3, f"{C.max_abs_difference(a, b):.4f} e")
    check("two QM fits were run so far", fits() == 2)

    # --- replicas read the fit of their base polymer
    charges = box / "charges"
    C.collect(model("PX"), charges)
    out = {}
    for i, seed in ((1, 101), (2, 102), (3, 103)):
        out[i] = apg(f"PX_r{i}", ADEPT_SEED=seed, ADEPT_BASE_PID="PX", ADEPT_CHARGES_FROM="charges")
    check("reuse: no QM fit is run for the replicas", fits() == 2 and "no QM fit in this build" in out[1], out[1][-300:])
    check("reuse: the three replicas carry exactly the charges of the fit",
          all(rec(f"PX_r{i}")["charges"] == a["charges"] for i in (1, 2, 3)))
    check("reuse: the replicas still build with their own seeds (structure files differ)",
          len({(model(f"PX_r{i}") / f"amorphous_polymer_PX_r{i}.lmps").read_text().split("\n", 1)[1] for i in (1, 2, 3)}) == 3)
    m1 = meta("PX_r1")
    check("reuse: builder record says file, with path, hash and fitting PID",
          m1["charge_source"] == "file" and m1["charge_fit_pid"] == "PX" and m1["charge_file"].endswith("charges/PX_monomer_charges.json")
          and m1["charge_file_sha256"] == C.sha256_of(charges / "PX_monomer_charges.json") and m1["seed_applied"] == "101")
    check("reuse: charge_method_applied stays resp, the stage says the charges were read",
          m1["charge_method_applied"] == "resp" and m1["charge_by_stage"] == {"monomer_from_file": "resp"})
    r1 = rec("PX_r1")
    check("reuse: the replica's own record is marked as read, and names its source",
          r1["source"] == "file" and r1["fit_pid"] == "PX" and r1["fit_seed"] == "11" and r1["source_sha256"] == m1["charge_file_sha256"])
    check("reuse: the replicas' own records are not collected as fits",
          [g[0] for g in C.collect(box / "POLYMER_DATA" / "MODEL", tmp / "again")] == ["PX", "PY"])
    check("reuse: all builds succeeded", all((model(p) / f"{p}_SUCCESS").exists() for p in ("PX", "PY", "PX_r1", "PX_r2", "PX_r3")))
    n = fits()
    apg("PY_r1", ADEPT_SEED=5, ADEPT_CHARGES_FROM=str(charges / "PX_monomer_charges.json"))
    check("reuse: a file given directly is used whatever its name (same SMILES)", rec("PY_r1")["charges"] == a["charges"] and fits() == n)
    apg("G1", ADEPT_SEED=5, ADEPT_SCHEME="x", ADEPT_CHARGE_SCHEME="ESP")
    check("ESP fit writes an ESP file", rec("G1")["scheme"] == "ESP" and rec("G1")["qm"].get("charge_method") == "wB97X-D")

    # --- refusals: the build stops and no new fit is made
    n = fits()
    o = apg("Q1", ADEPT_BASE_PID="PX", ADEPT_CHARGES_FROM="charges")
    check("refused: other SMILES -> no SUCCESS marker, no fit, message", not (model("Q1") / "Q1_SUCCESS").exists() and fits() == n and "fitted for SMILES" in o, o[-300:])
    check("refused: ... and no builder record", not (model("Q1") / "Q1_builder_meta.json").exists())
    o = apg("Q2", ADEPT_CHARGES_FROM="charges")
    check("refused: folder has no file for the polymer -> stops, no fit", not (model("Q2") / "Q2_SUCCESS").exists() and fits() == n and "no charge file for this polymer" in o)
    o = apg("Q3", ADEPT_CHARGES_FROM="no_such_folder")
    check("refused: ADEPT_CHARGES_FROM that does not exist -> stops, no fit", not (model("Q3") / "Q3_SUCCESS").exists() and fits() == n and "neither a file nor a folder" in o)
    o = apg("Q4", ADEPT_BASE_PID="PX", ADEPT_CHARGES_FROM="charges", ADEPT_CHARGE_SCHEME="ESP")
    check("refused: RESP file for an ESP build -> stops, no fit", not (model("Q4") / "Q4_SUCCESS").exists() and fits() == n and "holds RESP charges" in o)
    o = apg("Q5", FAKE_QM_BAD_SUM=1)
    check("fit with charges that do not sum to zero: build goes on as before, but no charge file is written",
          (model("Q5") / "Q5_SUCCESS").exists() and not (model("Q5") / "Q5_monomer_charges.json").exists() and "not written as a charge file" in o, o[-300:])

    # --- the Gasteiger builder is untouched
    apg("Q2", script="APG_gas.py", ADEPT_CHARGES_FROM="charges")
    check("APG_gas.py ignores ADEPT_CHARGES_FROM and records an empty charge_source",
          (model("Q2") / "Q2_SUCCESS").exists() and meta("Q2")["charge_source"] == "" and meta("Q2")["charge_method_applied"] == "rdkit_gasteiger")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "m").mkdir()
        module_tests(tmp / "m")
        builder_tests(tmp)
    print(f"\n{'ALL PASS' if not FAILS else 'FAILED: ' + '; '.join(FAILS)}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
