import gzip, glob, sys, re
import numpy as np
d, data = sys.argv[1], sys.argv[2]
mass = {}; sec = None; am = {}
for l in open(data):
    s = l.split("#")[0].split()
    if not s: continue
    if re.match(r"^[A-Z][a-z]+( Coeffs)?\s*(#.*)?$", l.strip()): sec = l.strip().split("#")[0].strip(); continue
    if sec == "Masses" and len(s) >= 2: mass[int(s[0])] = float(s[1])
files = sorted(glob.glob(d + "/trig_*.dump.gz"), key=lambda f: int(re.search(r"_(\d+)\.dump", f).group(1)))
pick = sorted(set([0, 1, 2, len(files)//4, len(files)//2, 3*len(files)//4, len(files)-1]))
for k in pick:
    with gzip.open(files[k], "rt") as fh: L_ = fh.readlines()
    step = int(L_[1]); box = np.array([list(map(float, x.split())) for x in L_[5:8]])
    arr = np.array([x.split() for x in L_[9:]], dtype=float)
    mol = arr[:, 1].astype(int); m = np.array([mass[int(t)] for t in arr[:, 2]]); v = arr[:, 6:9]; xyz = arr[:, 3:6]
    out = f"trigger {k+1} step {step}:"
    for c in sorted(set(mol)):
        s = mol == c
        nH = int((m[s] < 1.5).sum()); dof = 3 * s.sum() - nH
        ke = 0.5 * (m[s, None] * v[s] ** 2).sum() * 1e7 / 4184.0   # (g/mol)(A/fs)^2 -> kcal/mol
        T = 2 * ke / (dof * 0.0019872)
        vc = (m[s, None] * v[s]).sum(0) / m[s].sum()
        out += f"  chain {c}: {T:.0f} K (com speed {np.linalg.norm(vc)*1e5:.0f} m/s, x {xyz[s,0].min():.0f}..{xyz[s,0].max():.0f} y {xyz[s,1].min():.0f}..{xyz[s,1].max():.0f} z {xyz[s,2].min():.0f}..{xyz[s,2].max():.0f})\n   "
    print(out)
print("box", box.tolist())
