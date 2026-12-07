import os, sys
sys.path.insert(0, os.path.expanduser("~/ADEPT2_st/stage_topo/3.Analysis"))
import check_structure as CS
pid, smi, cell, kinds = os.environ["PID"], os.environ["SMI"], os.environ["CELL"], os.environ["KINDS"]
st = CS.Structure(cell)
_part, keep = CS.analyze(smi, st, "atactic")
kk = ("double bond",) if kinds == "double_bonds" else CS.RESTRAIN_KINDS
r = CS.write_restraints(CS.restraint_terms(keep, kk), f"new_{pid}.inc", n_dihedral_types=CS.dihedral_types_of(cell))
print(f"{pid}: {r['n']} dihedrals {r['by_kind']}, cell has {r['n_dihedral_types_cell']} dihedral types")
