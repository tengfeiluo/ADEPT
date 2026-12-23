#!/usr/bin/env python
# coding: utf-8

import csv
import os
import sys
from rdkit import rdBase, Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdPartialCharges
from pysimm import system, lmps, forcefield
from pysimm.apps.random_walk import random_walk, copolymer
import numpy as np

nproc = 6
smiles_csv = "../SMILES.csv"
mol_file_dir = "./test/"
mol_file_gen = True
charge_method = os.environ.get('APG_CHARGE_METHOD', 'rdkit_gasteiger').strip().lower()
charge_fallback = os.environ.get('APG_CHARGE_FALLBACK', 'fail').strip().lower()
# Use this variable to take a single gen_pid from the command line
gen_pid = sys.argv[1]  # Command-line argument to capture single gen_pid

import apg_meta  # ADEPT2: replica seed, force-field and charge bookkeeping
import apg_charges  # ADEPT2: charges fitted once per polymer and shared by its replicas
import apg_fit  # ADEPT2: checkpointed geometry optimization before the charge fit
apg_meta.apply_seed()
SMILES_OF = {}  # PID -> SMILES text of SMILES.csv, filled where the MOL file is generated

script_dir = os.path.dirname(os.path.abspath(__file__))
ch3_mol_path = os.path.join(script_dir, 'CH3.mol')
ter = system.read_mol(ch3_mol_path)

# --- QM charge scheme (RESP | ESP); typing identical to APG_gas.py ---
CHARGE_SCHEME = os.environ.get("ADEPT_CHARGE_SCHEME", "RESP").upper()   # RESP | ESP  (added 2026-10-17)
SCHEME_QM = {"RESP": dict(charge_method="HF", charge_basis="6-31G*", restraint=True),
             "ESP":  dict(charge_method="wB97X-D", charge_basis="def2-TZVP", restraint=False)}[CHARGE_SCHEME]

ch3_charges = np.array([-0.54422096, 0.18133882, 0.18154373, 0.18133841])
ch3_positions = [
        (-2.5721942e-05, 1.7851831e-05, 4.4830327e-05),
        (-0.16312222344, -1.022431951556, 0.307698571486),
        (0.89613005499, 0.51962506855, 0.305933966401),
        (-0.732701564789, 0.502594324309, -0.614166324907),
    ]



all_gen = False
natoms = 600
replica = 6
density = 0.01


def expected_output_files(pid):
    return [
        'polymer.lmps',
        'polymer.xyz',
        f'amorphous_polymer_{pid}.lmps',
        f'amorphous_polymer_{pid}.xyz',
    ]


def write_status_marker(status_dir, pid, success, message=''):
    status_dir = os.path.abspath(status_dir)
    os.makedirs(status_dir, exist_ok=True)
    success_path = os.path.join(status_dir, f'{pid}_SUCCESS')
    fail_path = os.path.join(status_dir, f'{pid}_FAIL')
    target_path = success_path if success else fail_path
    stale_path = fail_path if success else success_path

    if os.path.exists(stale_path):
        os.remove(stale_path)

    with open(target_path, 'w') as f:
        f.write('SUCCESS\n' if success else 'FAIL\n')
        if message:
            f.write(f'{message}\n')

    print(f'Status marker written: {target_path}')


def validate_run_outputs(status_dir, pid):
    status_dir = os.path.abspath(status_dir)
    missing = [
        name for name in expected_output_files(pid)
        if not os.path.exists(os.path.join(status_dir, name))
    ]
    return missing


def log_charge_event(stage, message, logfile='charge_assignment.log'):
    line = f'[{stage}] {message}'
    print(line)
    with open(os.path.abspath(logfile), 'a') as f:
        f.write(line + '\n')


def log_forcefield_event(stage, message, logfile='forcefield_assignment.log'):
    line = f'[{stage}] {message}'
    print(line)
    with open(os.path.abspath(logfile), 'a') as f:
        f.write(line + '\n')


def assign_zero_charges(s, stage):
    for p in s.particles:
        p.charge = 0.0
    log_charge_event(stage, f'Assigned zero charges to {s.particles.count} particles.')


def infer_bond_order_from_r0(elem_a, elem_b, r0):
    if r0 is None:
        return Chem.rdchem.BondType.SINGLE

    a_sym, b_sym = sorted((elem_a, elem_b))

    if a_sym in {'H', 'F', 'Cl', 'Br', 'I'} or b_sym in {'H', 'F', 'Cl', 'Br', 'I'}:
        return Chem.rdchem.BondType.SINGLE
    if (a_sym, b_sym) == ('C', 'C'):
        if r0 >= 1.41:
            return Chem.rdchem.BondType.SINGLE
        if 1.39 <= r0 < 1.41:
            return Chem.rdchem.BondType.AROMATIC
        if 1.33 <= r0 < 1.39:
            return Chem.rdchem.BondType.DOUBLE
        if 1.22 <= r0 < 1.33:
            return Chem.rdchem.BondType.SINGLE
        return Chem.rdchem.BondType.TRIPLE
    if (a_sym, b_sym) == ('C', 'N'):
        if r0 >= 1.34:
            return Chem.rdchem.BondType.SINGLE
        if 1.339 <= r0 < 1.340:
            return Chem.rdchem.BondType.AROMATIC
        if 1.29 <= r0 < 1.339:
            return Chem.rdchem.BondType.SINGLE
        if 1.16 <= r0 < 1.29:
            return Chem.rdchem.BondType.DOUBLE
        return Chem.rdchem.BondType.TRIPLE
    if (a_sym, b_sym) == ('C', 'O'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.22 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('N', 'O'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.25 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('N', 'N'):
        if r0 >= 1.30:
            return Chem.rdchem.BondType.SINGLE
        if 1.16 < r0 < 1.30:
            return Chem.rdchem.BondType.DOUBLE
        return Chem.rdchem.BondType.TRIPLE
    if (a_sym, b_sym) == ('O', 'O'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.44 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('C', 'P'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.70 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('N', 'P'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.65 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('O', 'P'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.53 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('P', 'P'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.80 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('C', 'S'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.64 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('N', 'S'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.58 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('O', 'S'):
        return Chem.rdchem.BondType.SINGLE if r0 >= 1.56 else Chem.rdchem.BondType.DOUBLE
    if (a_sym, b_sym) == ('S', 'S'):
        return Chem.rdchem.BondType.SINGLE
    return Chem.rdchem.BondType.SINGLE


def particle_type_name(p):
    return getattr(getattr(p, 'type', None), 'name', '') or ''


def oxygen_neighbor_count(p):
    return sum(1 for nb in getattr(p, 'bonded_to', []) if getattr(nb, 'elem', '') == 'O')


def is_nitro_like_nitrogen(p):
    if getattr(p, 'elem', '') != 'N':
        return False
    oxygen_neighbors = [nb for nb in getattr(p, 'bonded_to', []) if getattr(nb, 'elem', '') == 'O']
    return len(oxygen_neighbors) >= 2


def aromatic_particle(p):
    type_name = particle_type_name(p)
    if is_nitro_like_nitrogen(p):
        return False
    aromatic_types = {
        'ca', 'cp', 'cq', 'cc', 'cd', 'ce', 'cf', 'cg', 'ch',
        'cu', 'cv', 'nb', 'nc', 'nd', 'ne', 'nf', 'nh', 'no'
    }
    return type_name in aromatic_types


def guess_bond_type(a, b, bond):
    order = getattr(bond, 'order', None)
    if order in (1, 1.0):
        return Chem.rdchem.BondType.SINGLE
    if order in (2, 2.0):
        return Chem.rdchem.BondType.DOUBLE
    if order in (3, 3.0):
        return Chem.rdchem.BondType.TRIPLE
    if order in ('A', 'a', 1.5):
        return Chem.rdchem.BondType.AROMATIC

    if aromatic_particle(a) and aromatic_particle(b):
        return Chem.rdchem.BondType.AROMATIC

    if is_nitro_like_nitrogen(a) and getattr(b, 'elem', '') == 'O':
        return Chem.rdchem.BondType.DOUBLE if oxygen_neighbor_count(b) == 1 and particle_type_name(b) == 'o' else Chem.rdchem.BondType.SINGLE
    if is_nitro_like_nitrogen(b) and getattr(a, 'elem', '') == 'O':
        return Chem.rdchem.BondType.DOUBLE if oxygen_neighbor_count(a) == 1 and particle_type_name(a) == 'o' else Chem.rdchem.BondType.SINGLE

    r0 = getattr(getattr(bond, 'type', None), 'r0', None)
    if r0 is not None:
        r0 = float(r0)
    return infer_bond_order_from_r0(a.elem, b.elem, r0)


def particle_formal_charge(p):
    type_name = getattr(getattr(p, 'type', None), 'name', '') or ''
    elem = getattr(p, 'elem', '')
    bonded_to = list(getattr(p, 'bonded_to', []))

    if elem == 'N' and (type_name in {'n4', 'nx', 'ny', 'nz', 'n+'} or len(bonded_to) >= 4):
        return 1
    if is_nitro_like_nitrogen(p):
        return 1
    if elem == 'O':
        for nb in bonded_to:
            if is_nitro_like_nitrogen(nb):
                return -1 if particle_type_name(p) != 'o' else 0
    return 0


def system_to_rdkit_mol(s):
    rwmol = Chem.RWMol()
    particles = sorted(list(s.particles), key=lambda p: p.tag)
    tag_to_idx = {}

    for p in particles:
        atom = Chem.Atom(p.elem)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(particle_formal_charge(p))
        idx = rwmol.AddAtom(atom)
        tag_to_idx[p.tag] = idx

    for b in s.bonds:
        if b.a.tag not in tag_to_idx or b.b.tag not in tag_to_idx:
            continue

        bond_type = guess_bond_type(b.a, b.b, b)

        rwmol.AddBond(tag_to_idx[b.a.tag], tag_to_idx[b.b.tag], bond_type)
        if bond_type == Chem.rdchem.BondType.AROMATIC:
            rwmol.GetAtomWithIdx(tag_to_idx[b.a.tag]).SetIsAromatic(True)
            rwmol.GetAtomWithIdx(tag_to_idx[b.b.tag]).SetIsAromatic(True)
            rwmol.GetBondBetweenAtoms(tag_to_idx[b.a.tag], tag_to_idx[b.b.tag]).SetIsAromatic(True)

    mol = rwmol.GetMol()
    sanitize_result = Chem.SanitizeMol(mol, catchErrors=True)
    if sanitize_result == Chem.SanitizeFlags.SANITIZE_NONE:
        return mol, particles

    if sanitize_result == Chem.SanitizeFlags.SANITIZE_KEKULIZE:
        ops = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
        retry_result = Chem.SanitizeMol(mol, sanitizeOps=ops, catchErrors=True)
        if retry_result == Chem.SanitizeFlags.SANITIZE_NONE:
            return mol, particles

    if sanitize_result == Chem.SanitizeFlags.SANITIZE_PROPERTIES:
        mol.UpdatePropertyCache(strict=False)
        ops = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
        retry_result = Chem.SanitizeMol(mol, sanitizeOps=ops, catchErrors=True)
        if retry_result == Chem.SanitizeFlags.SANITIZE_NONE:
            return mol, particles

    raise ValueError(f'RDKit could not sanitize topology for charge assignment: {sanitize_result}')


def assign_rdkit_gasteiger_charges(s, stage):
    mol, particles = system_to_rdkit_mol(s)
    rdPartialCharges.ComputeGasteigerCharges(mol)

    missing = []
    for atom, particle in zip(mol.GetAtoms(), particles):
        charge = atom.GetProp('_GasteigerCharge') if atom.HasProp('_GasteigerCharge') else None
        if charge is None or charge.lower() in {'nan', '-nan', 'inf', '-inf'}:
            missing.append(particle.tag)
            continue
        particle.charge = float(charge)

    if missing:
        raise ValueError(f'RDKit Gasteiger charge assignment failed for particles {missing[:10]}')

    log_charge_event(stage, f'Assigned RDKit Gasteiger charges to {len(particles)} particles.')


def apply_charges_safe(s, ff, stage):
    applied = _apply_charges(s, ff, stage)
    # ADEPT2: keep what was really applied; a fallback to zero charges is recorded as 'zero'
    apg_meta.note_charges(stage, applied)
    return applied


def _apply_charges(s, ff, stage):
    method = charge_method or 'gasteiger'
    if method == 'zero':
        assign_zero_charges(s, stage)
        return 'zero'

    try:
        log_charge_event(stage, f"Applying {method} charges.")
        if method == 'rdkit_gasteiger':
            assign_rdkit_gasteiger_charges(s, stage)
        else:
            s.apply_charges(ff, charges=method)
            missing = [p.tag for p in s.particles if getattr(p, 'charge', None) is None]
            if missing:
                raise ValueError(f'Charge assignment left None charges on particles {missing[:10]}')
        return method
    except Exception as e:
        log_charge_event(stage, f'Charge assignment failed: {e}')
        if charge_fallback == 'zero':
            log_charge_event(stage, 'Falling back to zero charges because Gasteiger parameters are missing.')
            assign_zero_charges(s, stage)
            return 'zero'
        raise


GAFF2_SUPPORTED_ELEMENTS = {'H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br', 'I'}


def system_elements(s):
    return sorted({getattr(p, 'elem', None) for p in s.particles if getattr(p, 'elem', None)})


def validate_typed_particles(s, ff_name):
    missing = [p.tag for p in s.particles if getattr(p, 'type', None) is None]
    if missing:
        raise ValueError(f'{ff_name} left untyped particles {missing[:10]}')


def describe_interaction(obj):
    labels = []
    for attr in ('a', 'b', 'c', 'd'):
        atom = getattr(obj, attr, None)
        if atom is None:
            continue
        labels.append(getattr(getattr(atom, 'type', None), 'name', getattr(atom, 'elem', '?')))
    if labels:
        return ','.join(labels)
    return repr(obj)


def validate_forcefield_terms(s, ff_name):
    missing = []
    for collection_name in ('bonds', 'angles', 'dihedrals', 'impropers'):
        collection = getattr(s, collection_name, None)
        if not collection:
            continue
        for obj in collection:
            if getattr(obj, 'type', None) is None:
                missing.append(f'{collection_name[:-1]}:{describe_interaction(obj)}')
                if len(missing) >= 10:
                    break
        if len(missing) >= 10:
            break
    if missing:
        raise ValueError(f'{ff_name} left untyped bonded terms {missing}')


def forcefield_name(ff):
    name = getattr(ff, 'name', None)
    if name:
        return str(name).lower()
    return ff.__class__.__name__.lower()


def instantiate_forcefield(name):
    if name == 'dreiding':
        return forcefield.Dreiding()
    if name == 'gaff2':
        return forcefield.Gaff2()
    raise ValueError(f'Unknown force field {name}')


def apply_existing_forcefield(s, ff, stage):
    ff_name = forcefield_name(ff)
    log_forcefield_event(stage, f'Applying {ff_name} force field.')
    s.apply_forcefield(ff)
    validate_typed_particles(s, ff_name)
    validate_forcefield_terms(s, ff_name)


def choose_forcefield(s, stage):
    elems = system_elements(s)
    unsupported = sorted([elem for elem in elems if elem not in GAFF2_SUPPORTED_ELEMENTS])
    candidates = []
    if unsupported:
        log_forcefield_event(stage, 'Using dreiding because GAFF2 does not cover elements: ' + ', '.join(unsupported))
        candidates = ['dreiding']
    else:
        candidates = ['gaff2', 'dreiding']

    last_error = None
    for name in candidates:
        ff = instantiate_forcefield(name)
        try:
            apply_existing_forcefield(s, ff, stage)
            apg_meta.note_forcefield(stage, name)
            return ff
        except Exception as exc:
            last_error = exc
            log_forcefield_event(stage, f'{name} force field assignment failed: {exc}')

    raise RuntimeError(f'No usable force field found for {stage}: {last_error}')


def rewrite_atom_block_clean(filepath):
    with open(filepath, 'r') as f:
        lines = f.readlines()

    counts_line = lines[3]
    natoms = int(counts_line[:3])
    nbonds = int(counts_line[3:6])
    print(f"Cleaning .mol file: Atoms = {natoms}, Bonds = {nbonds}")

    atom_lines = lines[4:4+natoms]
    cleaned = []

    for line in atom_lines:
        fields = line.strip().split()
        if len(fields) < 4:
            raise ValueError(f"Malformed atom line: {line}")
        x, y, z, element = fields[:4]
        extras = fields[4:] + ['0'] * (12 - len(fields[4:]))
        cleaned_line = f"{float(x):>10.4f}{float(y):>10.4f}{float(z):>10.4f} {element:<3}" + ''.join(f"{int(val):3d}" for val in extras[:12]) + '\n'
        cleaned.append(cleaned_line)

    lines[4:4+natoms] = cleaned
    with open(filepath, 'w') as f:
        f.writelines(lines)

    print(f"Finished cleaning {filepath}")

def GenMolFile(file_name, smiles):
    try:
        e = ''
        smiles = smiles.replace('*', '[3H]')
        mol = Chem.MolFromSmiles(smiles)
        mol, e = ETKDG(mol, version=2)
        if e:
            print('Polymer ID = '+str(gen_pid)+'\n'+str(e))
        else:
            Chem.MolToMolFile(mol, file_name, kekulize=False)
    except:
        pass


def ETKDG(mol, version=1):
    mh = Chem.AddHs(mol)
    if version == 1:
        p = AllChem.ETKDG()
    elif version == 2:
        p = AllChem.ETKDGv2()
    else:
        print('invalid input')

    try:
        apg_meta.seed_etkdg(p)
        AllChem.EmbedMolecule(mh, p)
    except Exception as e:
        return [mh, e]
        
    return [mh, '']

def GetHeadTailAtoms(mol_file):
    mol = Chem.MolFromMolFile(mol_file, removeHs=False)
    if mol is None:
        raise ValueError(f'Could not read MOL file {mol_file}')
    idx_list = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "H" and atom.GetIsotope() == 3:
            idx = atom.GetNeighbors()[0].GetIdx()
            idx+=1
            idx_list.append(idx)
    if len(idx_list) != 2:
        raise ValueError(f'Expected 2 labeled head/tail atoms, found {len(idx_list)}')
    return idx_list

def GetCapHydrogens(mol_file):
    """{head/tail atom tag: tag of its [3H] cap} (pysimm tag = RDKit index + 1, as in GetHeadTailAtoms)."""
    mol = Chem.MolFromMolFile(mol_file, removeHs=False)
    return {a.GetNeighbors()[0].GetIdx() + 1: a.GetIdx() + 1
            for a in mol.GetAtoms() if a.GetSymbol() == "H" and a.GetIsotope() == 3}


def remove_cap_fold_charge(s, p_end, cap_tag):
    """Remove the tagged cap H bonded to p_end and fold its fitted charge onto p_end (2026-11-08).
    Falls back to the first bonded H (old behavior) if the tag is missing or not bonded to p_end."""
    nbrs = [b.a if b.b is p_end else b.b for b in p_end.bonds]
    pb = next((q for q in nbrs if q.tag == cap_tag and q.elem == 'H'), None)
    if pb is None:
        pb = next((q for q in nbrs if q.elem == 'H'), None)
        log_charge_event('cap', f'tagged cap H {cap_tag} not bonded to atom {p_end.tag}; removed first bonded H instead')
    if pb is None:
        raise RuntimeError(f'no H bonded to linker atom {p_end.tag}')
    p_end._qfit += pb._qfit
    s.particles.remove(pb.tag, update=False)


def assign_resp_charges(
    pysimm_obj,
    output_xyz="output.xyz",
    nproc=1,
    opt=True,  # Unified parameter for geometry optimization and PySIMM update
    opt_method='wb97m-d3bj',
    opt_basis='6-31G(d,p)',
    geom_iter=200,
    charge_method='HF',
    charge_basis='6-31G(d)',
    total_charge=0,
    total_multiplicity=1,
    log_name='charge',
    checkpoint=None,   # ADEPT2: file that holds the geometry after every optimization step (apg_fit.py)
    smiles=''
):
    """
    Assign RESP charges and optionally optimized geometry to a PySIMM object using Psi4 and the RESP plugin.
    Writes an XYZ file, calculates RESP charges, and assigns charges directly to particles.
    If `opt` is True, geometry optimization is performed and the PySIMM object is updated with optimized coordinates.
    """
    import psi4
    import resp

    psi4.set_num_threads(nproc)
    psi4.set_memory('4 GB')

    try:
        # ADEPT2: a checkpoint of an earlier start of this fit replaces the built conformer, so the
        # optimization goes on from the last saved geometry (or is skipped when it had converged)
        fit_ck = None
        if opt:
            fit_ck = apg_fit.FitCheckpoint.open(checkpoint, apg_fit.FitCheckpoint.make_identity(
                smiles, [p.elem for p in pysimm_obj.particles], opt_method, opt_basis, total_charge, total_multiplicity))
            if fit_ck.note:
                print(f"[fit] {fit_ck.note}", flush=True)
            if fit_ck.resumed:
                for particle, pos in zip(pysimm_obj.particles, fit_ck.geometry):
                    particle.x, particle.y, particle.z = pos

        # Step 1: Write XYZ file from PySIMM object
        pysimm_obj.write_xyz(output_xyz)
        print(f"XYZ file written to: {output_xyz}")

        # Step 2: Read XYZ file for Psi4
        with open(output_xyz, 'r') as f:
            mol_str = f.read()
        psi4_mol = psi4.geometry(mol_str)
        psi4_mol.set_molecular_charge(total_charge)
        psi4_mol.set_multiplicity(total_multiplicity)

        # Step 3: Set Psi4 options
        #psi4.set_options({
            #'reference': 'uhf' if total_multiplicity > 1 else 'rhf',  # Use UHF for radicals
            #'basis': charge_basis,
            #'scf_type': 'df',
       # })
        psi4.set_options({
            'reference': 'uhf' if total_multiplicity > 1 else 'rhf',
            'basis': charge_basis,
            'scf_type': 'df',
            'maxiter': 200,
            'diis': True,
            'damping_percentage': 30,
            'guess': 'sad',
        })

        # Step 4: Geometry Optimization and Update (if opt=True)
        if opt:
            # ADEPT2: the optking sequence of Psi4's optimize(), one step at a time, with the geometry
            # saved after every step and a restart in other coordinates when the optimizer is stuck
            # (apg_fit.py). The convergence criteria are optking's defaults, as before.
            if fit_ck.status != "optimized":
                backend = apg_fit.Psi4Backend(psi4, psi4_mol, f"{opt_method}/{opt_basis}")
                try:
                    apg_fit.optimize_geometry(backend, fit_ck, log=lambda text: print(text, flush=True))
                except apg_fit.FitError:
                    backend.close()
                    raise
            pysimm_obj._fit_summary = fit_ck.summary()

            # Update PySIMM object with optimized geometry
            optimized_geometry = psi4_mol.save_string_xyz()
            with open(f"optimized_monomer.xyz", "w") as f:
                f.write(optimized_geometry)
            positions = []
            for line in optimized_geometry.splitlines()[1:]:  # Skip first two lines of XYZ format
                parts = line.split()
                if len(parts) == 4:
                    x, y, z = map(float, parts[1:])
                    positions.append((x, y, z))

            # Validate position count
            if len(positions) != len(pysimm_obj.particles):
                raise ValueError("Number of positions in the Psi4 molecule does not match the number of particles.")

            # Assign the new positions to the particles
            for particle, pos in zip(pysimm_obj.particles, positions):
                particle.x, particle.y, particle.z = pos

            
            print(f"Optimized geometry updated in PySIMM object.")
        else:
            print(f"Skipping geometry optimization and PySIMM geometry update.")

        # Step 5: RESP Fitting
        options = {
            'RESP_A': 0.0005,
            'RESP_B': 0.1,
            'VDW_SCALE_FACTORS': [1.4, 1.6, 1.8, 2.0],
            'VDW_POINT_DENSITY': 1.0,
            'RESTRAINT': SCHEME_QM['restraint'],
            'METHOD_ESP': SCHEME_QM['charge_method'],
            'BASIS_ESP': SCHEME_QM['charge_basis'],
        }
        charges = resp.resp([psi4_mol], options)
        qfit = charges[1] if SCHEME_QM['restraint'] else charges[0]   # restraint off -> plugin returns only the ESP set

        # Step 6: Verify and Assign RESP charges to PySIMM particles
        if len(qfit) != len(pysimm_obj.particles):
            raise ValueError(
                f"RESP charges ({len(qfit)}) do not match PySIMM particles ({len(pysimm_obj.particles)})."
            )

        for i, particle in enumerate(pysimm_obj.particles):
            particle.charge = qfit[i]

        print(f"RESP charges successfully assigned to PySIMM particles.")
        return pysimm_obj  # Return updated PySIMM object with RESP charges and geometry (if optimized)

    except Exception as e:
        print(f"Error in RESP charge assignment: {e}")
        return None


def PolymerGen(mol_file, head, tail, length=20, natoms=None, density=0.1, nproc=1, debug=False, pid=None):

    os.environ['OMP_NUM_THREADS'] = str(nproc)

    s = system.read_mol(mol_file)
    if natoms:
        na = s.particles.count
        length = int(natoms/(na - 2) + 0.5)
        print("Polymer length = %d, Num. of atoms = %d" % (length, length*(na - 2)))
    p_head = s.particles[head]
    p_tail = s.particles[tail]
    p_head.linker = 'head'
    p_tail.linker = 'tail'

    # fit charges on the closed-shell, H-capped monomer; fold each removed cap-H charge onto its head/tail atom
    # ADEPT2: with ADEPT_CHARGES_FROM the charges of an earlier fit of this polymer are read instead
    # (one fit per polymer, shared by its replicas; see apg_charges.py). No QM runs then, and the
    # repeat unit keeps this build's own RDKit conformer. A file that was asked for and cannot be
    # used stops the build (ChargeFileError); it never falls back to a new fit.
    smiles_text = SMILES_OF.get(pid, "")
    elements = [pp.elem for pp in s.particles]
    charge_file = apg_charges.resolve(os.environ.get(apg_charges.ENV_FROM, ""), root=os.path.dirname(script_dir),
                                      pid=pid or "", base_pid=os.environ.get("ADEPT_BASE_PID", ""))
    own_record = apg_charges.file_name(pid or "monomer")
    if charge_file:
        shared = apg_charges.load(charge_file, smiles=smiles_text, scheme=CHARGE_SCHEME, elements=elements)
        for pp, q in zip(s.particles, shared["charges"]):
            pp.charge = q
        file_hash = apg_charges.sha256_of(charge_file)
        print(f"[{CHARGE_SCHEME}] charges read from {charge_file} (fitted by build {shared.get('fit_pid', '')!r}); no QM fit in this build", flush=True)
        apg_meta.note_charges('monomer_from_file', CHARGE_SCHEME)
        apg_meta.note_charge_source('file', path=charge_file, sha256=file_hash, fit_pid=shared.get('fit_pid', ''))
        if os.path.abspath(own_record) != charge_file:
            apg_charges.save(own_record, smiles_text, CHARGE_SCHEME, elements, [pp.charge for pp in s.particles], 'file',
                             fit_pid=shared.get('fit_pid', ''), fit_seed=shared.get('fit_seed', ''), qm=shared.get('qm'),
                             geometry=shared.get('geometry_xyz'), source_file=charge_file, source_sha256=file_hash,
                             code_commit=shared.get('code_commit', ''))
    else:
        s = assign_resp_charges(pysimm_obj=s, output_xyz="monomer_capped.xyz", nproc=nproc, opt=True, total_multiplicity=1,
                                checkpoint=apg_fit.file_name(pid or "monomer"), smiles=smiles_text)
        if s is None:
            raise RuntimeError(f"{CHARGE_SCHEME} charge fit failed on the capped monomer")
        # ADEPT2: the fitted monomer charges are carried through the whole build (the CH3 caps use fixed
        # RESP-fitted charges in both schemes), so this is what the written structure carries
        apg_meta.note_charges('monomer_fit', CHARGE_SCHEME)
        apg_meta.note_charge_source('fit')
        # the fit of this build, for the replicas of this polymer to read (ADEPT_CHARGES_FROM)
        # (a fit that cannot be written as a charge file does not stop this build, which then
        # proceeds as it did before this file existed; the replicas cannot read such a fit)
        try:
            apg_charges.save(own_record, smiles_text, CHARGE_SCHEME, elements, [pp.charge for pp in s.particles], 'fit',
                             fit_pid=pid or "", fit_seed="" if apg_meta.SEED is None else apg_meta.SEED,
                             qm=dict(SCHEME_QM, opt_method='wb97m-d3bj', opt_basis='6-31G(d,p)',
                                     **getattr(s, '_fit_summary', {})),
                             geometry=[(pp.x, pp.y, pp.z) for pp in s.particles])
            print(f"[{CHARGE_SCHEME}] fitted charges written to {own_record}", flush=True)
        except apg_charges.ChargeFileError as exc:
            print(f"[WARNING] fitted charges not written as a charge file: {exc}", flush=True)
    for pp in s.particles:
        pp._qfit = pp.charge
    p_head = s.particles[head]; p_tail = s.particles[tail]

    # remove exactly the [3H] caps from the MOL file, not just the first H bonded to each linker atom
    cap_of = GetCapHydrogens(mol_file)
    remove_cap_fold_charge(s, p_head, cap_of.get(head))
    remove_cap_fold_charge(s, p_tail, cap_of.get(tail))

    s.remove_spare_bonding()

    f = choose_forcefield(s, 'monomer')
    if debug:
        for p in s.particles:
            print(getattr(getattr(p, 'type', None), 'name', None))
    s.add_particle_bonding()
    for pp in s.particles:
        pp.charge = pp._qfit
    print(f"[{CHARGE_SCHEME}] repeat-unit charge sum = {sum(pp.charge for pp in s.particles):+.6f}", flush=True)
    lmps.quick_min(s, min_style='sd')

    lmps.quick_min(s, min_style='fire')

    print('Building polymer chain by random walk')
    rw_reassign = forcefield_name(f) != 'gaff2'
    try:
        polymer = random_walk(s, nmon=length, forcefield=f, reassign=rw_reassign)
    except Exception as exc:
        if not rw_reassign:
            log_forcefield_event('random_walk', f'Initial random_walk failed: {exc}. Retrying with reassign=True.')
            polymer = random_walk(s, nmon=length, forcefield=f, reassign=True)
        else:
            raise

    # Fix bond order
    for b in polymer.bonds:
        if b.order == None:
            b.order = 1

    # Termination of a polymer chain by -CH3
    # Getting the terminal atoms in the generated polymer
    p_count = polymer.particles.count
    flag = False
    for p in polymer.particles:
        if p.linker == 'tail' and not flag:  # Updated: 'is' replaced with '==' 
            p_tail = p
            flag = True
        elif p.linker == 'head':  # Updated: 'is' replaced with '==' 
            p_head = p
        p.linker = None

    p_head.linker = 'head'
    p_tail.linker = 'tail'
    print("Polymer head = %s\ttail = %s\tcount = %s" % (p_head.tag, p_tail.tag, p_count))

    ter = system.read_mol(ch3_mol_path)
    ter.particles[1].linker = 'tail'
    apply_existing_forcefield(ter, f, 'terminator')
    for i, particle in enumerate(ter.particles[-4:]):   # RESP-fitted CH3 cap (same as APG_resp.py)
        particle.charge = ch3_charges[i]
        particle.x, particle.y, particle.z = ch3_positions[i]

    # Termination process 1
    print('Terminating polymer chain, process 1')
    c1_polymer = copolymer([polymer, ter], nmon=1, forcefield=f, traj=False)

    # Getting the terminal atoms in the generated polymer
    p_count = c1_polymer.particles.count
    flag = False
    for p in c1_polymer.particles:
        if p.linker == 'tail' and not flag:  # Updated: 'is' replaced with '==' 
            p_tail = p
            flag = True
        elif p.linker == 'head':  # Updated: 'is' replaced with '==' 
            p_head = p
        p.linker = None

    p_head.linker = 'tail'  # Replacement of head to tail
    p_tail.linker = 'head'
    print("Polymer head = %s\ttail = %s\tcount = %s" % (p_head.tag, p_tail.tag, p_count))

    # Termination process 2
    print('Terminating polymer chain, process 2')
    c2_polymer = copolymer([c1_polymer, ter], nmon=1, forcefield=f, traj=False)
    if debug:
        for p in c2_polymer.particles:
            print(p.type.name)

    # Fix linker and bond order
    for p in c2_polymer.particles:
        p.linker = None
    for b in c2_polymer.bonds:
        if b.order == None:
            b.order = 1
    # Re-assignment of forcefield and charge for a terminated polymer
    print("Re-assignment of forcefield and charge")
    apply_existing_forcefield(c2_polymer, f, 'terminated_polymer')
    if debug:
        for p in c2_polymer.particles:
            print(getattr(getattr(p, 'type', None), 'name', None))
    # keep the QM monomer + CH3 charges carried through random_walk/copolymer
    print(f"[{CHARGE_SCHEME}] chain charge sum = {sum(pp.charge for pp in c2_polymer.particles):+.6f}", flush=True)

    c2_polymer.set_mm_dist()
    lmps.quick_min(c2_polymer, min_style='sd')
    lmps.quick_min(c2_polymer, min_style='fire')
    c2_polymer.write_lammps('polymer.lmps')
    c2_polymer.write_xyz('polymer.xyz')

    return c2_polymer


def calculate_polymer_properties(mol_file, pid, natoms=600,replica=6):
 
    mol = Chem.MolFromMolFile(mol_file, removeHs=False)
    if mol is None:
        raise ValueError("Invalid molecular file or format.")

    # Add explicit hydrogens
    mol = Chem.AddHs(mol)

    # Reset isotopic masses to defaults
    for atom in mol.GetAtoms():
        atom.SetIsotope(0)  # Reset all isotopes

    # Identify head and tail atoms connected to isotopic hydrogens (if present)
    head_tail_atoms = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "H" and atom.GetIsotope() == 3:
            head_tail_atoms.append(atom.GetNeighbors()[0].GetIdx())
    print(f"Head and Tail Atoms: {head_tail_atoms}")

    # Calculate monomer molar mass
    monomer_weight = 0.0
    num_atoms_in_monomer = mol.GetNumAtoms()
    for atom in mol.GetAtoms():
        monomer_weight += atom.GetMass()

    # Adjust for head and tail hydrogens (2 hydrogens removed)
    removed_h_weight = 2 * 1.008  # Hydrogen atomic mass
    adjusted_monomer_weight = monomer_weight - removed_h_weight

    # Calculate the number of monomers in the chain
    n_monomers = int(natoms / (num_atoms_in_monomer - 2) + 0.5)

    # Add termination group weight (CH3 on both ends)
    termination_group_weight = 2 * (12.01 + 3 * 1.008)  # CH3 group on both sides
    total_chain_weight = n_monomers * adjusted_monomer_weight + termination_group_weight
    ampolymer_weight=total_chain_weight*replica
    # Print results
    print(f"Monomer Molar Mass (g/mol): {adjusted_monomer_weight:.2f}")
    print(f"Number of Monomers in Chain: {n_monomers}")
    print(f"Total Chain Molar Mass (g/mol): {total_chain_weight:.2f}")
    print(f"Amorphous Polymer Molar Mass (g/mol): {ampolymer_weight:.2f}")
    # Save each value to separate files
    with open(f"{pid}_monomer_weight.dat", "w") as f:
        f.write(f"{adjusted_monomer_weight:.2f}\n")

    with open(f"{pid}_number_of_monomers.dat", "w") as f:
        f.write(f"{n_monomers}\n")

    with open(f"{pid}_total_chain_weight.dat", "w") as f:
        f.write(f"{total_chain_weight:.2f}\n")

    with open(f"{pid}_ampolymer_weight.dat", "w") as f:
        f.write(f"{ampolymer_weight:.2f}\n")

    print(f"Values saved to separate files with prefix '{pid}'")

def AmorphousGen(polymer, pid, replica=10, density=0.1, nproc=1, debug=False):
    os.environ['OMP_NUM_THREADS'] = str(nproc)

    print('Building amorphous cell of polymer')
    amo_polymer = system.replicate(polymer, replica, density=density, rand=True)
    print('amo gen done')
    amo_polymer.set_mm_dist()
    amo_polymer.write_lammps('amorphous_polymer_{}.lmps'.format(pid))
    amo_polymer.write_xyz('amorphous_polymer_{}.xyz'.format(pid))
    
    return amo_polymer

print(gen_pid)

if mol_file_gen:
    with open(smiles_csv, encoding='ISO-8859-1') as f:  # Updated: Added encoding to prevent UnicodeDecodeError
        reader = csv.reader(f)
        data_found = False
        for row in reader:
            if row[0] == gen_pid:
                file_name = mol_file_dir + row[0] + '.mol'
                smiles = row[1]
                SMILES_OF[row[0]] = smiles.strip()
                GenMolFile(file_name, smiles)
                data_found = True
                break  # Stop after processing the matching PID
                
        if not data_found:
            print(f"PID {gen_pid} not found in SMILES.csv")

# Proceed with the rest of the script for generating polymers and amorphous structures...

# Determining atom indexes of head and tail atom
head_tail = {}
pid_list = []
if all_gen:
    file_list = sorted(os.listdir(mol_file_dir))
else:
    file_list = [f'{gen_pid}.mol']
for file_name in file_list:
    if os.path.isfile(mol_file_dir + file_name) and file_name.endswith(".mol"):
        pid = file_name.rstrip(".mol")  # ✅ define pid early
        try:
            mol_path = mol_file_dir + file_name

            # Clean the .mol file before parsing
            rewrite_atom_block_clean(mol_path)

            # Get head/tail from cleaned file
            tail, head = GetHeadTailAtoms(mol_path)

            pid_list.append(pid)
            head_tail[pid] = {"head": head, "tail": tail}
            print(f"Polymer ID = {pid}\tHead = {head}\tTail = {tail}\n")
        except Exception as e:
            print(f"Polymer ID = {pid} Failed! Reason: {e}")
if all_gen:
    pid_list = pid_list
else:
    pid_list = [gen_pid]  # Just the single PID you passed as an argument

for pid in pid_list:
    if os.path.isdir(mol_file_dir + pid) and all_gen:
        continue

    print(pid)
    if not os.path.exists(mol_file_dir + pid):
        os.makedirs(mol_file_dir + pid)

    polymer_data_dir = os.path.abspath('../POLYMER_DATA/MODEL/' + pid)
    if not os.path.exists(polymer_data_dir):
        os.makedirs(polymer_data_dir)

    cwd = os.getcwd()
    os.chdir(polymer_data_dir)

    try:
        mol_file_path = os.path.join(script_dir, 'test', f'{pid}.mol')
        if pid not in head_tail:
            raise KeyError(f'No head/tail labels found for {pid}')
        polymer = PolymerGen(mol_file_path, head_tail[pid]["head"], head_tail[pid]["tail"],
                             natoms=natoms, density=density, nproc=nproc, debug=True, pid=pid)
        calculate_polymer_properties(mol_file_path, pid)
        AmorphousGen(polymer, pid, replica=replica, density=density, nproc=nproc, debug=True)
        apg_meta.write_builder_meta(pid)
        missing_outputs = validate_run_outputs(polymer_data_dir, pid)
        if missing_outputs:
            write_status_marker(
                polymer_data_dir,
                pid,
                False,
                'Missing expected output files: ' + ', '.join(missing_outputs)
            )
        else:
            write_status_marker(polymer_data_dir, pid, True)
    except Exception as e:
        print(e)
        write_status_marker(polymer_data_dir, pid, False, str(e))
    finally:
        os.chdir(cwd)
