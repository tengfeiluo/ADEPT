"""Temperature of every chain in LAMMPS data files with velocities (one line per file)."""
import sys, re
import numpy as np
print("file,chains,T_cell_K,T_chain_min_K,T_chain_max_K,max_over_min,com_speed_m_per_s")
for f in sys.argv[1:]:
    mass = {}; atoms = {}; vel = {}; sec = None
    for l in open(f):
        s = l.split("#")[0].split()
        if not s: continue
        if re.match(r"^[A-Z][a-z]+( Coeffs)?\s*(#.*)?$", l.strip()): sec = l.strip().split("#")[0].strip(); continue
        if sec == "Masses" and len(s) >= 2: mass[int(s[0])] = float(s[1])
        elif sec == "Atoms" and len(s) >= 7: atoms[int(s[0])] = (int(s[1]), int(s[2]))
        elif sec == "Velocities" and len(s) >= 4: vel[int(s[0])] = [float(x) for x in s[1:4]]
    if not vel:
        print(f"{f},no velocities"); continue
    ids = sorted(atoms)
    mol = np.array([atoms[i][0] for i in ids]); m = np.array([mass[atoms[i][1]] for i in ids]); v = np.array([vel[i] for i in ids])
    def T(sel):
        dof = 3 * sel.sum() - int((m[sel] < 1.5).sum())
        return (m[sel, None] * v[sel] ** 2).sum() * 1e7 / 4184.0 / (dof * 0.0019872)
    tc = [T(mol == c) for c in sorted(set(mol))]
    vc = (m[:, None] * v).sum(0) / m.sum()
    print(f"{f.replace('_1070000.data','')},{len(tc)},{T(np.ones(len(m), bool)):.0f},{min(tc):.0f},{max(tc):.0f},{max(tc)/min(tc):.2f},{np.linalg.norm(vc)*1e5:.1f}")
