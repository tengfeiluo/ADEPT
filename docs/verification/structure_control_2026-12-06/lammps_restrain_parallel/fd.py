"""Is the force of `fix restrain dihedral` the gradient of its energy? Four atoms, finite differences."""
import subprocess, numpy as np, sys
def place(r12, r23, r34, a123, a234, phi):
    p2 = np.zeros(3); p3 = np.array([r23, 0, 0.0])
    t1 = np.radians(a123); t2 = np.radians(a234); ph = np.radians(phi)
    p1 = p2 + r12 * np.array([np.cos(t1), np.sin(t1), 0])
    p4 = p3 + r34 * np.array([-np.cos(t2), np.sin(t2) * np.cos(ph), np.sin(t2) * np.sin(ph)])
    return np.array([p1, p2, p3, p4])
def run(xyz, arg):
    with open("g.data", "w") as fh:
        fh.write("four atoms\n\n4 atoms\n1 atom types\n\n-20 20 xlo xhi\n-20 20 ylo yhi\n-20 20 zlo zhi\n\nMasses\n\n1 12.0\n\nAtoms\n\n")
        for i, p in enumerate(xyz):
            fh.write(f"{i+1} 1 1 0.0 {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n")
    open("t.in", "w").write(f"""units real
atom_style full
boundary f f f
read_data g.data
pair_style zero 8.0
pair_coeff * *
fix R all restrain dihedral 1 2 3 4 15 15 {arg}
fix_modify R energy yes
run 0
print "E $(f_R:%.10f)"
print "F $(fx[1]:%.8f) $(fy[1]:%.8f) $(fz[1]:%.8f) $(fx[2]:%.8f) $(fy[2]:%.8f) $(fz[2]:%.8f) $(fx[3]:%.8f) $(fy[3]:%.8f) $(fz[3]:%.8f) $(fx[4]:%.8f) $(fy[4]:%.8f) $(fz[4]:%.8f)"
""")
    out = subprocess.run(["lmp", "-in", "t.in", "-log", "none"], capture_output=True, text=True).stdout
    e = [l for l in out.splitlines() if l.startswith("E ")][0].split()[1]
    f = [l for l in out.splitlines() if l.startswith("F ")][0].split()[1:]
    return float(e), np.array(f, dtype=float).reshape(4, 3)
h = 1e-4
for label, geo in (("ester-like, phi 40", (1.22, 1.36, 1.43, 123, 117, 40)), ("phi 150", (1.22, 1.36, 1.43, 123, 117, 150)),
                   ("wide angle 150, phi 25", (1.22, 1.36, 1.43, 123, 150, 25)), ("wide angle 170, phi -60", (1.22, 1.36, 1.43, 170, 117, -60))):
    for arg in (180, 0):
        x = place(*geo)
        e0, f = run(x, arg)
        num = np.zeros((4, 3))
        for i in range(4):
            for k in range(3):
                xp = x.copy(); xp[i, k] += h; xm = x.copy(); xm[i, k] -= h
                num[i, k] = -(run(xp, arg)[0] - run(xm, arg)[0]) / (2 * h)
        print(f"{label}, argument {arg}: E = {e0:.4f} kcal/mol; largest |F| {np.abs(f).max():.3f}; largest |F - (-dE/dx)| {np.abs(f - num).max():.5f}; "
              f"net force {np.abs(f.sum(0)).max():.2e}; ratio F/numeric (largest component) {f.flat[np.abs(num).argmax()] / num.flat[np.abs(num).argmax()]:.4f}")
