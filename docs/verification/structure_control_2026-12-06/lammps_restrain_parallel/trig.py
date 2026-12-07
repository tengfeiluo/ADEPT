"""Where are the hot bonds? One line per trigger frame."""
import gzip, glob, sys, re
import numpy as np
d, inc, data = sys.argv[1], sys.argv[2], sys.argv[3]
toks = open(inc).read().replace("&\n", " ").split()
dih = []
i = 0
while i < len(toks):
    if toks[i] == "dihedral":
        try:
            dih.append([int(t) for t in toks[i+1:i+5]]); i += 8; continue
        except ValueError:
            pass
    i += 1
sec = None; bonds = []; bc = {}; atype = {}; names = {}
for l in open(data):
    raw = l
    s = l.split("#")[0].split()
    if not s: continue
    if re.match(r"^[A-Z][a-z]+( Coeffs)?\s*(#.*)?$", raw.strip()):
        sec = raw.strip().split("#")[0].strip(); continue
    if sec == "Bond Coeffs" and len(s) >= 3:
        bc[int(s[0])] = (float(s[1]), float(s[2]), raw.split("#")[-1].strip())
    elif sec == "Pair Coeffs" and len(s) >= 3:
        names[int(s[0])] = raw.split("#")[-1].strip()
    elif sec == "Atoms" and len(s) >= 7:
        atype[int(s[0])] = int(s[2])
    elif sec == "Bonds" and len(s) == 4:
        bonds.append((int(s[1]), int(s[2]), int(s[3])))
B = np.array(bonds); K = np.array([bc[t][0] for t in B[:, 0]]); R0 = np.array([bc[t][1] for t in B[:, 0]])
inres = {}
for k, q in enumerate(dih):
    for a in q: inres.setdefault(a, []).append(k)
nb = {}
for t, a, b in bonds:
    nb.setdefault(a, set()).add(b); nb.setdefault(b, set()).add(a)
def mi(v, L): return v - L * np.round(v / L)
def ang(a, b, c, L):
    u = mi(a - b, L); v = mi(c - b, L)
    return np.degrees(np.arccos(np.clip(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
def tors(p, L):
    b1 = mi(p[1]-p[0], L); b2 = mi(p[2]-p[1], L); b3 = mi(p[3]-p[2], L)
    n1 = np.cross(b1, b2); n2 = np.cross(b2, b3)
    m = np.cross(n1, b2/np.linalg.norm(b2))
    return np.degrees(np.arctan2(np.dot(m, n2), np.dot(n1, n2)))
files = sorted(glob.glob(d + "/trig_*.dump.gz"), key=lambda f: int(re.search(r"_(\d+)\.dump", f).group(1)))
nat = len(atype); per = nat // 6
count_dist = {}
for f in files:
    with gzip.open(f, "rt") as fh:
        L_ = fh.readlines()
    step = int(L_[1]); box = np.array([list(map(float, x.split())) for x in L_[5:8]]); L = box[:, 1] - box[:, 0]
    arr = np.array([x.split() for x in L_[9:]], dtype=float)
    xyz = arr[:, 3:6]; v = arr[:, 6:9]
    dr = mi(xyz[B[:, 1] - 1] - xyz[B[:, 2] - 1], L); r = np.linalg.norm(dr, axis=1)
    e = K * (r - R0) ** 2
    j = int(np.argmax(e)); a, b = int(B[j, 1]), int(B[j, 2])
    # graph distance from the hot bond to the nearest restrained atom
    seen = {a: 0, b: 0}; front = [a, b]; dist = None; hit = None
    for depth in range(0, 8):
        for x in front:
            if x in inres: dist = depth; hit = inres[x][0]; break
        if dist is not None: break
        nxt = []
        for x in front:
            for y in nb[x]:
                if y not in seen: seen[y] = depth + 1; nxt.append(y)
        front = nxt
    count_dist[dist] = count_dist.get(dist, 0) + 1
    tn = re.search(r"_(\d+)\.dump", f).group(1)
    out = f"{tn:>3s} step {step} hot bond {a}-{b} ({bc[B[j,0]][2]}) r={r[j]:.2f} r0={R0[j]:.3f} E={e[j]:.0f}; in-chain index {(a-1)%per+1}/{per}; bonds to nearest restrained atom: {dist}"
    if hit is not None:
        q = dih[hit]; p = xyz[[x - 1 for x in q]]
        out += f"; dihedral {q} phi={tors(p, L):.0f} angles {ang(p[0],p[1],p[2],L):.0f},{ang(p[1],p[2],p[3],L):.0f}"
        # the most distorted restrained dihedral in the cell
    worst = max(((max(ang(xyz[q[0]-1], xyz[q[1]-1], xyz[q[2]-1], L), ang(xyz[q[1]-1], xyz[q[2]-1], xyz[q[3]-1], L)), q) for q in dih), key=lambda t: t[0])
    out += f"; widest inner angle of any restrained dihedral {worst[0]:.0f} at {worst[1]}"
    print(out)
print("bonds between hot bond and nearest restrained atom:", sorted(count_dist.items(), key=lambda t: (t[0] is None, t[0])))
