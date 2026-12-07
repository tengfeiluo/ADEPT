import os, sys
sys.path.insert(0, "../stage_wip/3.Analysis")
import check_structure as CS
pid, smi, cell, kinds = (os.environ[k] for k in ("PID", "SMI", "CELL", "KINDS"))
kinds = ("double bond",) if kinds == "double_bonds" else ("double bond", "secondary amide", "ester")
st = CS.Structure(cell, "auto")
part, keep = CS.analyze(smi, st, "atactic", "auto")
r = CS.write_restraints(CS.restraint_terms(keep, kinds), f"new_{pid}.inc")
print(pid, smi, r["by_kind"], "limit", r["energy_limit_built_cell"])
