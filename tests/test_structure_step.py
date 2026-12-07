#!/usr/bin/env python3
"""Tests of the standing structure check, 3.Analysis/structure_step.py, and of its shell hook
structure_gate in Files/checkpoint.sh. No LAMMPS and no pysimm needed (RDKit and numpy are).
Run:  python tests/test_structure_step.py     (well under a minute)

A pipeline folder is made in a temporary place (SMILES.csv, POLYMER_DATA/MODEL/<PID>/...,
POLYMER_DATA/OPTIMIZATION/<PID>/...) and filled with small structures whose answer is known: the
built cell is right by construction, and the "equilibrated" cells are the built cell shaken a little,
or with one double bond turned, one stereocenter inverted, or a bond put through a ring.
"""
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "3.Analysis"))
import test_check_structure as T  # noqa: E402   helpers that write small structures
import structure_step as S  # noqa: E402

FAILS = []
STEP = str(ROOT / "3.Analysis" / "structure_step.py")


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}")


def place(root, pid, stage, path):
    """Put a data file where the pipeline keeps the structure of that stage."""
    data, _built, outdir = S.stage_paths(root, pid, stage)
    outdir.mkdir(parents=True, exist_ok=True)
    shutil.copy(path, data)
    return data


def shaken(xyz, rng, amp=0.02):
    return [[c + rng.uniform(-amp, amp) for c in p] for p in xyz]


def run(root, pid, stage, strict=None, extra=(), carbonate_max=None):
    env = dict(os.environ)
    env.pop("ADEPT_RUN_META", None)
    env.pop("ADEPT_TACTICITY", None)
    env.pop("ADEPT_STRUCTURE_STRICT", None)
    env.pop("ADEPT_CARBONATE_E_MAX", None)
    if carbonate_max is not None:
        env["ADEPT_CARBONATE_E_MAX"] = str(carbonate_max)
    if strict is not None:
        env["ADEPT_STRUCTURE_STRICT"] = strict
    p = subprocess.run([sys.executable, STEP, pid, stage, "--root", str(root), *extra],
                       capture_output=True, text=True, env=env)
    _d, _b, outdir = S.stage_paths(root, pid, stage)
    res = outdir / f"{pid}_STRUCTURE_{stage.upper()}.result.json"
    rec = json.loads(res.read_text()) if res.is_file() else None
    return p, rec


def test_double_bonds(root, rng):
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms
    cis = "*C/C=C\\C*"
    mh = T.zip_chain([cis] * 6, seed=5)
    e, x, b = T.mol_arrays(mh)
    cell = T.two_copies(e, x, b, rng)                 # elems, xyz, bonds, mol, ids
    built = T.write_data("pb_built", cell[0], cell[1], cell[2], mol=cell[3], ids=cell[4])
    for pid in ("X1", "X2"):                          # X1: cis in the SMILES; X2: no mark in the SMILES
        place(root, pid, "build", built)
    p, rec = run(root, "X1", "build")
    check("built cis cell: pass, exit code 0, result file in the common schema",
          p.returncode == 0 and rec and rec["schema"] == "adept2-result-1" and rec["property"] == "STRUCTURE_BUILD"
          and rec["value"] == 1.0 and rec["details"]["status"] == "PASS"
          and rec["details"]["double_bonds"][0]["n_cis"] == 12 and rec["details"]["n_chains"] == 2,
          f"exit {p.returncode}")
    full = Path(root) / "POLYMER_DATA" / "MODEL" / "X1" / "X1_structure_check_build.json"
    check("the full report is written next to the structure", full.is_file() and json.loads(full.read_text())["stage"] == "build")

    # eq1: the built cell shaken by 0.02 A
    ok = T.write_data("pb_eq_ok", cell[0], shaken(cell[1], rng), cell[2], mol=cell[3], ids=cell[4])
    place(root, "X1", "eq1", ok)
    p, rec = run(root, "X1", "eq1")
    vb = rec["details"].get("vs_built", {}) if rec else {}
    check("equilibrated cell with every double bond kept: pass, 0 of 12 changed",
          p.returncode == 0 and rec["value"] == 1.0 and vb.get("double_bonds_changed") == 0 and vb.get("double_bonds") == 12,
          f"exit {p.returncode}, {vb}")

    # eq2: one double bond of the first chain turned to trans
    patt = Chem.MolFromSmarts("[CH2][CH]=[CH][CH2]")
    hit = mh.GetSubstructMatches(patt)[2]
    rdMolTransforms.SetDihedralDeg(mh.GetConformer(), hit[0], hit[1], hit[2], hit[3], 180.0)
    e2, x2, b2 = T.mol_arrays(mh)
    n = len(e)
    bad_xyz = x2 + cell[1][n:]
    bad = T.write_data("pb_eq_bad", cell[0], bad_xyz, cell[2], mol=cell[3], ids=cell[4])
    place(root, "X1", "eq2", bad)
    p, rec = run(root, "X1", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("one double bond turned to trans: fail, exit code 3, the failure names it",
          p.returncode == S.EXIT_FAIL and rec["value"] == 0.0 and "1 of 12 are not cis" in fl
          and "1 of 12 double bonds changed" in fl and "the run stops here" in p.stdout, f"exit {p.returncode}; {fl}")
    p, rec = run(root, "X1", "eq2", strict="0")
    check("the same with ADEPT_STRUCTURE_STRICT=0: exit code 0, result still says fail",
          p.returncode == 0 and rec["value"] == 0.0 and "already checked, FAIL" in p.stdout, f"exit {p.returncode}")
    p, rec = run(root, "X1", "eq2")
    check("a failed stage fails again when the run is repeated (stored outcome)",
          p.returncode == S.EXIT_FAIL and "already checked, FAIL" in p.stdout, f"exit {p.returncode}")
    place(root, "X1", "eq2", ok)
    p, rec = run(root, "X1", "eq2")
    check("a new structure file is checked again", p.returncode == 0 and rec["value"] == 1.0
          and "already checked" not in p.stdout, f"exit {p.returncode}")

    # X2: SMILES without a cis/trans mark. The build has no target; a change since the build still fails.
    p, rec = run(root, "X2", "build")
    check("double bond without a mark in the SMILES: built cell passes, cis and trans are counted",
          p.returncode == 0 and rec["value"] == 1.0 and rec["details"]["double_bonds"][0]["target"] is None
          and rec["details"]["double_bonds"][0]["n_cis"] == 12, f"exit {p.returncode}")
    place(root, "X2", "eq2", bad)
    p, rec = run(root, "X2", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("double bond without a mark: a bond that changed since the build fails the stage",
          p.returncode == S.EXIT_FAIL and "1 of 12 double bonds changed between cis and trans since the build" in fl
          and "not cis" not in fl, f"exit {p.returncode}; {fl}")


def test_stereocenters(root):
    built = T.write_data("pvc_built", *T.zigzag_vinyl([1, -1, 1, 1, -1, -1]))
    same = T.write_data("pvc_same", *T.zigzag_vinyl([1, -1, 1, 1, -1, -1]))
    inv = T.write_data("pvc_inv", *T.zigzag_vinyl([1, -1, -1, 1, -1, -1]))
    place(root, "X3", "build", built)
    place(root, "X3", "eq1", same)
    place(root, "X3", "eq2", inv)
    p, rec = run(root, "X3", "build")
    check("PVC hexamer built: pass", p.returncode == 0 and rec["value"] == 1.0
          and rec["details"]["tacticity_rule"] == "atactic", f"exit {p.returncode}")
    p, rec = run(root, "X3", "eq1")
    check("PVC with every center kept: pass, 0 of 6 inverted", p.returncode == 0
          and rec["details"]["vs_built"]["stereocenters_inverted"] == 0 and rec["details"]["vs_built"]["stereocenters"] == 6)
    p, rec = run(root, "X3", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("PVC with one center inverted since the build: fail, exit code 3",
          p.returncode == S.EXIT_FAIL and "1 of 6 stereocenters inverted since the build" in fl, f"exit {p.returncode}; {fl}")
    # the builder's record gives the tacticity target
    model = Path(root) / "POLYMER_DATA" / "MODEL" / "X4"
    place(root, "X4", "build", built)
    (model / "X4_structure_build.json").write_text(json.dumps({"pid": "X4", "smiles": "*CC(*)Cl", "tacticity": "isotactic"}))
    p, rec = run(root, "X4", "build")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("tacticity target from the builder's record: a mixed chain is not isotactic, fail",
          p.returncode == S.EXIT_FAIL and rec["details"]["tacticity_rule"] == "isotactic" and "is not isotactic" in fl, fl)


def test_populations(root):
    """Amide and ester populations: a failure at the build and after eq2, reported only for the eq1 cell
    (1000 K). Carbonates: reported only, unless ADEPT_CARBONATE_E_MAX gives a limit."""
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms
    mh = T.zip_chain(["*CCCCCC(=O)N*"] * 4, seed=7)
    hits = mh.GetSubstructMatches(Chem.MolFromSmarts("[CX4][CX3](=O)[NX3;H1][CX4]"))
    conf = mh.GetConformer()
    for h in hits:
        rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[3], h[4], 180.0)
    built = T.write_data("step_pa6_built", *T.mol_arrays(mh))
    h = hits[1]
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[3], h[4], 0.0)
    onecis = T.write_data("step_pa6_onecis", *T.mol_arrays(mh))
    place(root, "X7", "build", built)
    place(root, "X7", "eq1", onecis)
    place(root, "X7", "eq2", onecis)
    p, rec = run(root, "X7", "build")
    check("nylon 6 tetramer built all trans: pass", p.returncode == 0 and rec["value"] == 1.0, f"exit {p.returncode}")
    p, rec = run(root, "X7", "eq1")
    w = " | ".join(rec["details"]["warnings"]) if rec else ""
    check("one of four amides cis in the eq1 cell (1000 K): pass, reported as a warning",
          p.returncode == 0 and rec["value"] == 1.0 and "secondary amide: 1 of 4 not trans" in w and "hot cell" in w
          and rec["details"]["rule"]["hot"] is True, f"exit {p.returncode}; {w}")
    p, rec = run(root, "X7", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("the same cell after eq2 (300 K): fail, exit code 3",
          p.returncode == S.EXIT_FAIL and "secondary amide: 1 of 4 not trans" in fl and rec["details"]["rule"]["hot"] is False,
          f"exit {p.returncode}; {fl}")
    smi = "*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O"
    mh = T.zip_chain([smi] * 2, seed=4)
    built = T.write_data("step_pc_built", *T.mol_arrays(mh))
    h = mh.GetSubstructMatches(Chem.MolFromSmarts("O=[CX3]([OX2]c)[OX2]c"))[0]
    conf = mh.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[2], h[3], 0.0)
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[4], h[5], 180.0)
    one_e = T.write_data("step_pc_oneE", *T.mol_arrays(mh))
    place(root, "X8", "build", built)
    place(root, "X8", "eq2", one_e)
    run(root, "X8", "build")
    p, rec = run(root, "X8", "eq2")
    w = " | ".join(rec["details"]["warnings"]) if rec else ""
    check("polycarbonate with one of two carbonate torsions E after eq2: pass, reported",
          p.returncode == 0 and rec["value"] == 1.0 and "carbonate: 1 of 2 not Z" in w
          and rec["details"]["rule"]["carbonate_e_max"] is None, f"exit {p.returncode}; {w}")
    p, rec = run(root, "X8", "eq2", carbonate_max=0.2)
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("with ADEPT_CARBONATE_E_MAX=0.2 the stored outcome is not reused and the stage fails",
          p.returncode == S.EXIT_FAIL and "already checked" not in p.stdout and "carbonate: 1 of 2 not Z" in fl,
          f"exit {p.returncode}; {fl}")
    p, rec = run(root, "X8", "eq2", carbonate_max=0.2)
    check("checked again with the same limit: stored outcome reused, still exit code 3",
          p.returncode == S.EXIT_FAIL and "already checked" in p.stdout, f"exit {p.returncode}")
    # bond lengths: the eq1 cell (1000 K) has its own, wider limit
    e, x, b = T.butene(True)
    place(root, "X9", "build", T.write_data("step_bond_built", e, x, b))
    far = T.write_data("step_bond_far", e, x, b, r0={0: 1.10})             # that bond is 1.50 A long
    place(root, "X9", "eq1", far)
    place(root, "X9", "eq2", far)
    run(root, "X9", "build")
    p, rec = run(root, "X9", "eq1")
    w = " | ".join(rec["details"]["warnings"]) if rec else ""
    check("a bond 0.40 A from its force-field length in the eq1 cell (1000 K): pass, reported",
          p.returncode == 0 and rec["value"] == 1.0 and "hot cell: fails above 0.6 A" in w
          and rec["details"]["rule"]["bond_dev_fail"] == 0.6, f"exit {p.returncode}; {w}")
    p, rec = run(root, "X9", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("the same bond after eq2 (300 K): fail, exit code 3",
          p.returncode == S.EXIT_FAIL and "1 bond(s) more than 0.3 A" in fl and rec["details"]["rule"]["bond_dev_fail"] == 0.3,
          f"exit {p.returncode}; {fl}")


def test_no_smiles_and_rings(root):
    e, x, b, mol = T.benzene_and_ethane((0.0, 0.0, 8.0))
    place(root, "X5", "build", T.write_data("ring_apart", e, x, b, mol=mol))
    p, rec = run(root, "X5", "build")
    check("PID without a SMILES: rings and sanity only, status PARTIAL, value empty, exit code 0",
          p.returncode == 0 and rec["value"] is None and rec["details"]["status"] == "PARTIAL"
          and rec["details"]["rings"] == 1 and rec["details"]["rings_speared"] == 0, f"exit {p.returncode}")
    e, x, b, mol = T.benzene_and_ethane((0.0, 0.0, 0.0))
    place(root, "X5", "eq2", T.write_data("ring_speared", e, x, b, mol=mol))
    p, rec = run(root, "X5", "eq2")
    fl = " | ".join(rec["details"]["failures"]) if rec else ""
    check("a bond through a ring after equilibration: fail, exit code 3",
          p.returncode == S.EXIT_FAIL and rec["value"] == 0.0 and "ring spearing" in fl, f"exit {p.returncode}; {fl}")
    p, rec = run(root, "X6", "eq1")
    check("structure file missing: exit code 3, no result file", p.returncode == S.EXIT_FAIL and rec is None
          and "structure file not found" in p.stdout, f"exit {p.returncode}")


def test_shell_hook(root):
    """structure_gate in Files/checkpoint.sh: runs the step, hands its exit code on, can be switched off."""
    bindir = Path(root) / "bin"
    bindir.mkdir()
    (bindir / "python").symlink_to(sys.executable)
    (Path(root) / "3.Analysis").symlink_to(ROOT / "3.Analysis")      # the run folder is a copy of the repository
    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}", initial_dir=str(root), SMILES_FILE=str(Path(root) / "SMILES.csv"))
    env.pop("ADEPT_STRUCTURE_STRICT", None)
    env.pop("ADEPT_RUN_META", None)

    def gate(pid, stage, **more):
        script = f'source "{ROOT}/Files/checkpoint.sh"; structure_gate {pid} {stage}'
        return subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=dict(env, **more))

    p = gate("X1", "build")
    check("shell hook: built cell that passes returns 0", p.returncode == 0 and "X1 build" in p.stdout, f"exit {p.returncode} {p.stderr[-200:]}")
    p = gate("X3", "eq2")
    check("shell hook: failed stage returns 3", p.returncode == S.EXIT_FAIL, f"exit {p.returncode} {p.stderr[-200:]}")
    p = gate("X3", "eq2", ADEPT_STRUCTURE_STRICT="0")
    check("shell hook: ADEPT_STRUCTURE_STRICT=0 returns 0 for the failed stage", p.returncode == 0, f"exit {p.returncode}")
    p = gate("X3", "eq2", ADEPT_STRUCTURE_CHECK="0")
    check("shell hook: ADEPT_STRUCTURE_CHECK=0 skips the step", p.returncode == 0 and "structure check disabled" in p.stdout)
    p = subprocess.run(["bash", "-c", f'set -euo pipefail; source "{ROOT}/Files/checkpoint.sh"; structure_gate X3 eq2; echo went-on'],
                       capture_output=True, text=True, env=env)
    check("shell hook under set -e: a failed stage stops the script", p.returncode == S.EXIT_FAIL and "went-on" not in p.stdout,
          f"exit {p.returncode}")


def test_restraint_note(root):
    model = Path(root) / "POLYMER_DATA" / "MODEL" / "X1"
    (model / "X1_structure_restraints.inc").write_text(
        "# test\ndihedral_coeff ${structT0} 1 15 1 180\ncreate_bonds single/dihedral ${structT0} 1 2 3 4 special no\n"
        "create_bonds single/dihedral ${structT0} 5 6 7 8 special no\n")
    p, rec = run(root, "X1", "build", extra=("--force",))
    r = rec["details"]["restraints"]
    check("the result records the restraints of the hot stages", r["n_dihedrals"] == 2 and r["used_in_hot_stages"] is True
          and r["setting"] == "double_bonds", str(r))


def main():
    if not T.HAVE_RDKIT:
        print("SKIP  RDKit not available")
        return 0
    rng = random.Random(3)
    with tempfile.TemporaryDirectory() as tmp:
        T.TMP = tmp
        root = Path(tmp) / "run"
        root.mkdir()
        (root / "SMILES.csv").write_text("PID,SMILES\nX1,*C/C=C\\C*\nX2,*CC=CC*\nX3,*CC(*)Cl\nX4,*CC(*)Cl\n"
                                         "X7,*CCCCCC(=O)N*\nX8,*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O\n"
                                         "X9,*C/C=C\\C*\n")
        test_double_bonds(root, rng)
        test_stereocenters(root)
        test_populations(root)
        test_no_smiles_and_rings(root)
        test_shell_hook(root)
        test_restraint_note(root)
    print(f"\n{len(FAILS)} failed" if FAILS else "\nall checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
