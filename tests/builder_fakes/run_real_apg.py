#!/usr/bin/env python3
"""Run a real builder script without pysimm, RDKit, Psi4 or LAMMPS (see README.md in this folder).

Usage (in 1.AmorphousGeneration, like the pipeline): run_real_apg.py APG_gas.py PID NPROC

The script's text is executed as it is. Only the functions named in OVERRIDES are replaced, right
after the script defines them, and `pysimm` / `rdkit` resolve to the fakes next to this file.
"""
import ast
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


# ---- stand-ins for the functions that need real chemistry -----------------------------------
def GenMolFile(file_name, smiles):
    with open(file_name, "w") as fh:
        fh.write(f"fake mol file for {smiles}\n")


def rewrite_atom_block_clean(filepath):
    return None


def GetHeadTailAtoms(mol_file):
    return [1, 2]


def GetCapHydrogens(mol_file):
    return {}


def remove_cap_fold_charge(s, p_end, cap_tag):
    return None


def calculate_polymer_properties(mol_file, pid, natoms=600, replica=6):
    return None


def assign_rdkit_gasteiger_charges(s, stage):
    if os.environ.get("FAKE_CHARGE_FAIL"):
        raise ValueError("fake: RDKit Gasteiger charge assignment failed")
    for p in s.particles:
        p.charge = 0.0


def assign_resp_charges(pysimm_obj=None, **kwargs):
    if os.environ.get("FAKE_QM_FAIL"):
        return None
    # FAKE_QM_EXIT85_ONCE names a marker file: the first fit that finds no marker writes it and
    # leaves the way the real fit does for a self-checkpoint (apg_fit.optimize_geometry: SystemExit(85))
    marker = os.environ.get("FAKE_QM_EXIT85_ONCE")
    if marker and not os.path.exists(marker):
        open(marker, "w").write(f"checkpoint={kwargs.get('checkpoint')} smiles={kwargs.get('smiles')}\n")
        raise SystemExit(85)
    # Like a real fit: neutral, and not the same from one run to the next. The values come from a
    # generator of their own (seeded with ADEPT_SEED when it is set, else from the system), so two
    # builds with different seeds get different charges and the global `random` stream, which the
    # packing draws from, is left alone. FAKE_QM_LOG names a file that gets one line per fit, so a
    # test can count the QM runs.
    import random
    seed = os.environ.get("ADEPT_SEED", "")
    rng = random.Random(int(seed)) if seed.isdigit() else random.Random()
    ps = list(pysimm_obj.particles)
    q = [round(rng.uniform(-0.5, 0.5), 6) for _ in ps]
    q[-1] = -sum(q[:-1])
    if os.environ.get("FAKE_QM_BAD_SUM"):
        q[0] += 0.5
    for p, v in zip(ps, q):
        p.charge = v
    if os.environ.get("FAKE_QM_LOG"):
        with open(os.environ["FAKE_QM_LOG"], "a") as fh:
            fh.write("fit\n")
    return pysimm_obj


OVERRIDES = {f.__name__: f for f in (GenMolFile, rewrite_atom_block_clean, GetHeadTailAtoms, GetCapHydrogens,
                                     remove_cap_fold_charge, calculate_polymer_properties,
                                     assign_rdkit_gasteiger_charges, assign_resp_charges)}


def main():
    script = sys.argv[1]
    src = open(script).read()
    tree = ast.parse(src, filename=script)
    body = []
    for node in tree.body:
        body.append(node)
        if isinstance(node, ast.FunctionDef) and node.name in OVERRIDES:
            # NAME = __apg_overrides__["NAME"], placed right after the script's own definition
            body.append(ast.parse(f'{node.name} = __apg_overrides__["{node.name}"]').body[0])
    tree.body = body
    ast.fix_missing_locations(tree)
    sys.path.insert(0, os.path.dirname(os.path.abspath(script)))   # the real apg_meta.py, apg_charges.py
    sys.path.insert(0, HERE)                                       # fake pysimm and rdkit
    sys.argv = sys.argv[1:]
    glob = {"__name__": "__main__", "__file__": os.path.abspath(script), "__apg_overrides__": OVERRIDES}
    exec(compile(tree, script, "exec"), glob)


if __name__ == "__main__":
    main()
