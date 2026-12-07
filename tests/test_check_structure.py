#!/usr/bin/env python3
"""Tests of 3.Analysis/check_structure.py on structures with known answers. No LAMMPS needed.
Run:  python tests/test_check_structure.py     (about a minute)

Two kinds of cases:
  hand-built   coordinates typed from geometry (cis and trans 2-butene, (R)- and (S)-2-fluorobutane,
               a planar zigzag vinyl chain with the substituents placed on chosen sides, a benzene
               ring with a bond through it). The answer is known without any chemistry software.
  RDKit-built  oligomers whose stereochemistry is chosen unit by unit, assembled with RDKit's
               molzip and embedded in 3D by RDKit (which honors the chosen stereochemistry). The
               checker does not use molzip or the embedding, so this is an independent builder.
"""
import math
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "3.Analysis"))
import check_structure as CS  # noqa: E402

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms
    HAVE_RDKIT = True
except Exception:
    HAVE_RDKIT = False

FAILS = []
TMP = None
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Cl": 35.45, "S": 32.06, "Si": 28.086}


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}")


# ------------------------------------------------------------------------------ writing data files
def write_data(name, elems, xyz, bonds, charges=None, box=60.0, ids=None, mol=None, r0=None, wrap=False,
               center=True):
    """Write a LAMMPS data file (atom_style full). One bond type per bond, r0 = its own length
    unless r0 gives another value. ids renumbers the atoms. Coordinates are centered in the box unless
    center is False; wrap folds them into the box."""
    n = len(elems)
    ids = ids or list(range(1, n + 1))
    types = sorted(set(elems))
    lo = [min(p[k] for p in xyz) for k in range(3)]
    shift = [box / 2 - (lo[k] + max(p[k] for p in xyz)) / 2 if center else 0.0 for k in range(3)]
    pts = [[p[k] + shift[k] for k in range(3)] for p in xyz]
    if wrap:
        pts = [[c % box for c in p] for p in pts]
    L = ["hand-made test structure", "", f"{n} atoms", f"{len(bonds)} bonds", "",
         f"{len(types)} atom types", f"{len(bonds)} bond types", "",
         f"0.0 {box} xlo xhi", f"0.0 {box} ylo yhi", f"0.0 {box} zlo zhi", "", "Masses", ""]
    L += [f"{k + 1} {MASS[e]}" for k, e in enumerate(types)]
    L += ["", "Bond Coeffs", ""]
    for k, (i, j) in enumerate(bonds):
        d = math.dist(xyz[i], xyz[j])
        L.append(f"{k + 1} 300.0 {r0[k] if r0 and r0.get(k) else d:.5f}")
    L += ["", "Atoms # full", ""]
    order = sorted(range(n), key=lambda i: ids[i])
    for i in order:
        q = charges[i] if charges else 0.0
        L.append(f"{ids[i]} {mol[i] if mol else 1} {types.index(elems[i]) + 1} {q:.6f} "
                 f"{pts[i][0]:.6f} {pts[i][1]:.6f} {pts[i][2]:.6f}")
    L += ["", "Bonds", ""]
    L += [f"{k + 1} {k + 1} {ids[i]} {ids[j]}" for k, (i, j) in enumerate(bonds)]
    path = Path(TMP) / f"{name}.data"
    path.write_text("\n".join(L) + "\n")
    return path


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def methyl_h(c, toward, length=1.09):
    """Three hydrogens on carbon c whose fourth bond points to 'toward'."""
    ax = unit([c[k] - toward[k] for k in range(3)])            # away from the bonded atom
    ref = [0.0, 0.0, 1.0] if abs(ax[2]) < 0.9 else [1.0, 0.0, 0.0]
    e1 = unit(CS.cross(ax, ref))
    e2 = CS.cross(ax, e1)
    out = []
    for k in range(3):
        a = 2 * math.pi * k / 3
        d = [0.333 * ax[i] + 0.943 * (math.cos(a) * e1[i] + math.sin(a) * e2[i]) for i in range(3)]
        out.append([c[i] + length * d[i] for i in range(3)])
    return out


# ------------------------------------------------------------------------------ hand-built molecules
def butene(cis):
    """2-butene in the xy plane. C2=C3 along x; C1 on C2 at 120 degrees; C4 on the same side of the
    double bond as C1 (cis) or the opposite side (trans)."""
    s = 1.0 if cis else -1.0
    c2, c3 = [0.0, 0.0, 0.0], [1.34, 0.0, 0.0]
    c1 = [-0.75, 1.30, 0.0]
    c4 = [2.09, 1.30 * s, 0.0]
    h2 = [-0.545, -0.944, 0.0]
    h3 = [1.885, -0.944 * s, 0.0]
    elems = ["C", "C", "C", "C", "H", "H"]
    xyz = [c1, c2, c3, c4, h2, h3]
    bonds = [(0, 1), (1, 2), (2, 3), (1, 4), (2, 5)]
    for c, t in ((0, 1), (3, 2)):
        for h in methyl_h(xyz[c], xyz[t]):
            elems.append("H")
            xyz.append(h)
            bonds.append((c, len(xyz) - 1))
    return elems, xyz, bonds


def fluorobutane(r_form):
    """2-fluorobutane CH3-CH2-CHF-CH3. The center sits at the origin with H pointing to -z. Seen
    from +z (H away from the viewer) F -> ethyl -> methyl runs clockwise for R, counterclockwise for S.
    CIP priorities: F > CH2CH3 > CH3 > H."""
    def up(az, length):
        a = math.radians(az)
        return [0.943 * length * math.cos(a), 0.943 * length * math.sin(a), 0.333 * length]
    az = {"F": 90.0, "Et": -30.0, "Me": 210.0} if r_form else {"F": 90.0, "Et": 210.0, "Me": -30.0}
    cen = [0.0, 0.0, 0.0]
    f, ce, cm, h = up(az["F"], 1.38), up(az["Et"], 1.53), up(az["Me"], 1.53), [0.0, 0.0, -1.09]
    ce2 = [ce[k] * 1.9 + (0.0, 0.0, 0.6)[k] for k in range(3)]     # CH3 of the ethyl group
    elems = ["C", "C", "C", "C", "F", "H"]                      # ethyl CH3, ethyl CH2, center, methyl, F, H
    xyz = [ce2, ce, cen, cm, f, h]
    bonds = [(0, 1), (1, 2), (2, 3), (2, 4), (2, 5)]
    for c, t in ((0, 1), (3, 2)):
        for hh in methyl_h(xyz[c], xyz[t]):
            elems.append("H")
            xyz.append(hh)
            bonds.append((c, len(xyz) - 1))
    # two H on the ethyl CH2, roughly perpendicular to its two C-C bonds
    a, b = unit(CS.sub(ce2, ce)), unit(CS.sub(cen, ce))
    nrm = unit(CS.cross(a, b))
    bis = unit([-(a[k] + b[k]) for k in range(3)])
    for s in (1, -1):
        elems.append("H")
        xyz.append([ce[k] + 1.09 * (0.58 * bis[k] + s * 0.81 * nrm[k]) for k in range(3)])
        bonds.append((1, len(xyz) - 1))
    return elems, xyz, bonds


def zigzag_vinyl(sides, sub="Cl"):
    """CH3-[CH2-CH(X)]n-CH3 as a planar zigzag in the xz plane. sides[i] = +1 or -1 puts the
    substituent of unit i on the +y or -y side. Same side on neighboring units = meso dyad."""
    n = len(sides)
    nb = 2 * n + 2                                              # backbone carbons incl. the two caps
    elems, xyz, bonds = [], [], []
    for k in range(nb):
        elems.append("C")
        xyz.append([1.27 * k, 0.0, 0.44 * (-1) ** k])
        if k:
            bonds.append((k - 1, k))

    def put(k, e, y, length):
        z = (0.6 if k % 2 == 0 else -0.6)                      # away from the two chain neighbors
        d = unit([0.0, y, z])
        elems.append(e)
        xyz.append([xyz[k][i] + length * d[i] for i in range(3)])
        bonds.append((k, len(xyz) - 1))

    for k in range(1, nb - 1):
        if k % 2 == 1:                                          # CH2
            put(k, "H", 0.9, 1.09)
            put(k, "H", -0.9, 1.09)
        else:                                                   # CH(X), unit (k - 2) // 2
            s = sides[(k - 2) // 2]
            put(k, sub, 0.9 * s, 1.78)
            put(k, "H", -0.9 * s, 1.09)
    for k, t in ((0, 1), (nb - 1, nb - 2)):
        for h in methyl_h(xyz[k], xyz[t]):
            elems.append("H")
            xyz.append(h)
            bonds.append((k, len(xyz) - 1))
    return elems, xyz, bonds


def benzene_and_ethane(offset):
    """Benzene in the xy plane at the origin and an ethane whose C-C bond lies along z, centered at
    'offset'. offset (0,0,0) puts the bond through the middle of the ring."""
    elems, xyz, bonds = [], [], []
    for k in range(6):
        a = math.pi / 3 * k
        elems.append("C")
        xyz.append([1.40 * math.cos(a), 1.40 * math.sin(a), 0.0])
    for k in range(6):
        a = math.pi / 3 * k
        elems.append("H")
        xyz.append([2.48 * math.cos(a), 2.48 * math.sin(a), 0.0])
        bonds.append((k, (k + 1) % 6))
        bonds.append((k, 6 + k))
    c1 = [offset[0], offset[1], offset[2] - 0.77]
    c2 = [offset[0], offset[1], offset[2] + 0.77]
    i1, i2 = len(xyz), len(xyz) + 1
    elems += ["C", "C"]
    xyz += [c1, c2]
    bonds.append((i1, i2))
    for c, t in ((i1, i2), (i2, i1)):
        for h in methyl_h(xyz[c], xyz[t]):
            elems.append("H")
            xyz.append(h)
            bonds.append((c, len(xyz) - 1))
    mol = [1] * 12 + [2] * 8
    return elems, xyz, bonds, mol


# ------------------------------------------------------------------------------ RDKit-built oligomers
def zip_chain(units, seed=11):
    """CH3-capped chain from a list of repeat-unit SMILES (one per unit, each with two '*'),
    joined tail to head with molzip and embedded in 3D. Returns (elems, xyz, bonds, mol)."""
    parts = ["C[*:1]"]
    for i, u in enumerate(units):
        a = u.index("*")
        b = u.index("*", a + 1)
        parts.append(u[:a] + f"[*:{i + 1}]" + u[a + 1:b] + f"[*:{i + 2}]" + u[b + 1:])
    parts.append(f"C[*:{len(units) + 1}]")
    combo = Chem.MolFromSmiles(parts[0])
    for p in parts[1:]:
        combo = Chem.CombineMols(combo, Chem.MolFromSmiles(p))
    m = Chem.molzip(combo)
    Chem.SanitizeMol(m)
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useRandomCoords = True
    if AllChem.EmbedMolecule(mh, ps) != 0:
        raise RuntimeError("embedding failed")
    return mh


def mol_arrays(mh):
    conf = mh.GetConformer()
    elems = [a.GetSymbol() for a in mh.GetAtoms()]
    xyz = [list(conf.GetAtomPosition(i)) for i in range(mh.GetNumAtoms())]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mh.GetBonds()]
    return elems, xyz, bonds


def shuffled_ids(n, rng):
    ids = list(range(1, n + 1))
    rng.shuffle(ids)
    return ids


def two_copies(elems, xyz, bonds, rng, dx=25.0):
    """The molecule and a rotated, shifted copy (a rigid copy keeps every configuration)."""
    n = len(elems)
    c, s = math.cos(1.1), math.sin(1.1)
    xyz2 = [[c * p[0] - s * p[1] + dx, s * p[0] + c * p[1], p[2] + 3.0] for p in xyz]
    return (elems * 2, xyz + xyz2, bonds + [(i + n, j + n) for i, j in bonds], [1] * n + [2] * n,
            shuffled_ids(2 * n, rng))


def run_check(smiles, path, **kw):
    return CS.check(smiles, str(path), **kw)


# ------------------------------------------------------------------------------ tests
def test_helpers():
    check("perm_parity identity", CS.perm_parity([1, 2, 3, 4], [1, 2, 3, 4]) == 1)
    check("perm_parity one swap", CS.perm_parity([1, 2, 3, 4], [2, 1, 3, 4]) == -1)
    check("perm_parity three-cycle", CS.perm_parity([1, 2, 3, 4], [2, 3, 1, 4]) == 1)
    check("perm_parity four-cycle", CS.perm_parity([1, 2, 3, 4], [2, 3, 4, 1]) == -1)
    # dihedral: cis = 0, trans = 180, +90 by the right-hand rule
    # atoms (0,1,0) (0,0,0) (1,0,0) and then (1,1,0) for cis or (1,-1,0) for trans
    d = CS.dihedral_deg([0, -1, 0], [1, 0, 0], [0, 1, 0])
    check("dihedral cis is 0", abs(d) < 1e-9, f"{d:.3f}")
    d = CS.dihedral_deg([0, -1, 0], [1, 0, 0], [0, -1, 0])
    check("dihedral trans is 180", abs(abs(d) - 180) < 1e-9, f"{d:.3f}")
    d = CS.dihedral_deg([0, -1, 0], [1, 0, 0], [0, 0, 1])
    check("dihedral of a quarter turn is 90 in magnitude", abs(abs(d) - 90) < 1e-9, f"{d:.3f}")
    # exact binomial: 3 of 10 at p = 0.5 two-sided = 2 * P(X <= 3) = 0.34375
    p = CS.binom_p(3, 10, 0.5)
    check("binomial two-sided p", abs(p - 0.34375) < 1e-9, f"{p}")
    check("binomial p at the mode is 1", abs(CS.binom_p(5, 10, 0.5) - 1.0) < 1e-9)
    # against the direct sum of binomial terms, for every outcome of 40 trials at p = 0.3
    worst = 0.0
    for k in range(41):
        pm = [math.comb(40, i) * 0.3 ** i * 0.7 ** (40 - i) for i in range(41)]
        ref = min(1.0, sum(x for x in pm if x <= pm[k] * (1 + 1e-9)))
        worst = max(worst, abs(CS.binom_p(k, 40, 0.3) - ref))
    check("binomial p equals the direct sum for 40 trials at p = 0.3", worst < 1e-9, f"{worst:.2e}")
    # thousands of dyads must not overflow: 1400 of 3000 at 0.5 is z = 3.65, p about 2.6e-4
    p = CS.binom_p(1400, 3000, 0.5)
    check("binomial p for 3000 trials is finite and right", 2.0e-4 < p < 3.2e-4, f"{p:.3g}")
    check("binomial p for 3000 trials at the mode is 1", abs(CS.binom_p(1500, 3000, 0.5) - 1.0) < 1e-9)
    w = CS.wilson(5, 10)
    check("Wilson interval 5/10", abs(w[0] - 0.2366) < 1e-3 and abs(w[1] - 0.7634) < 1e-3, f"{w}")
    # volume of four neighbors of an ideal tetrahedral center = -4 v1.(v2 x v3)
    v = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    t = CS.dot(v[0], CS.cross(v[1], v[2]))
    check("neighbor volume = -4 triple product", abs(CS.neighbor_volume(*v) + 4 * t) < 1e-12)


def test_butene():
    for cis in (True, False):
        e, x, b = butene(cis)
        f = write_data(f"butene_{'cis' if cis else 'trans'}", e, x, b)
        for smi, tgt in (("*C/C=C\\C*", "cis"), ("*C/C=C/C*", "trans"), ("*CC=CC*", None)):
            r = run_check(smi, f)
            db = r["double_bonds"][0]
            want_state = "cis" if cis else "trans"
            ok = r["topology"]["ok"] and r["topology"]["cap"] == "H" and db["n"] == 1 and \
                db["n_" + want_state] == 1 and db["where"] == "backbone" and db["target"] == tgt
            if tgt is None:
                ok = ok and db["n_wrong"] is None and r["status"] == "PASS"
            else:
                ok = ok and db["n_wrong"] == (0 if tgt == want_state else 1) and \
                    r["status"] == ("PASS" if tgt == want_state else "FAIL")
            check(f"hand-built {want_state}-2-butene against {smi}", ok,
                  f"measured {db['n_cis']} cis {db['n_trans']} trans, wrong {db['n_wrong']}, {r['status']}")
    # the SMILES with the bond written the other way round, or with an explicit H, means the same
    e, x, b = butene(True)
    f = write_data("butene_cis2", e, x, b)
    for smi in ("*C\\C=C/C*", "*C/C=C(/[H])C*", "*C/C([H])=C(/[H])C*"):
        try:
            r = run_check(smi, f)
            ok = r["double_bonds"][0]["target"] == "cis" and r["status"] == "PASS"
        except Exception as exc:
            ok, r = False, {"status": str(exc)}
        check(f"cis-2-butene against equivalent SMILES {smi}", ok, r["status"])


def test_fluorobutane():
    # which repeat-unit SMILES is R? Ask RDKit for the CIP label of the same string with '*' -> C.
    label = {}
    for ru in ("*C[C@H](*)F", "*C[C@@H](*)F", "F[C@H](*)C*", "F[C@@H](*)C*", "*[C@H](F)C*", "*[C@@H](F)C*"):
        m = Chem.MolFromSmiles(ru.replace("*", "C"))
        label[ru] = Chem.FindMolChiralCenters(m, useLegacyImplementation=False)[0][1]
    check("the six SMILES forms cover both labels", set(label.values()) == {"R", "S"}, str(label))
    for r_form in (True, False):
        e, x, b = fluorobutane(r_form)
        f = write_data(f"fluorobutane_{'R' if r_form else 'S'}", e, x, b)
        built = "R" if r_form else "S"
        for ru, lab in label.items():
            r = run_check(ru, f, cap="CH3")
            sc = r["stereocenters"]
            ok = r["topology"]["ok"] and len(sc) == 1 and sc[0]["n"] == 1 and \
                sc[0]["n_wrong"] == (0 if lab == built else 1) and \
                r["status"] == ("PASS" if lab == built else "FAIL")
            check(f"hand-built ({built})-2-fluorobutane against {ru} ({lab})", ok,
                  f"wrong {sc[0]['n_wrong'] if sc else '?'}, {r['status']}")


def test_zigzag():
    cases = {"isotactic": ([1] * 8, 7, 7), "syndiotactic": ([1, -1] * 4, 7, 0),
             "pattern ++--+-": ([1, 1, -1, -1, 1, -1], 5, 2), "all on -y": ([-1] * 6, 5, 5)}
    for name, (sides, nd, nm) in cases.items():
        e, x, b = zigzag_vinyl(sides)
        f = write_data("zigzag_" + name.replace(" ", "_"), e, x, b)
        r = run_check("*CC(*)Cl", f, tacticity="any")
        sc = r["stereocenters"][0]
        tri = sc["triads"]
        seq = [s == t for s, t in zip(sides, sides[1:])]
        want_tri = {"mm": 0, "mr": 0, "rr": 0}
        for a, c in zip(seq, seq[1:]):
            want_tri["mm" if a and c else "rr" if not a and not c else "mr"] += 1
        ok = r["topology"]["ok"] and sc["n"] == len(sides) and sc["n_dyads"] == nd and sc["n_meso"] == nm and \
            all(tri.get(k, 0) == v for k, v in want_tri.items())
        check(f"hand-built zigzag vinyl chain, {name}", ok,
              f"meso {sc['n_meso']}/{sc['n_dyads']} (expected {nm}/{nd}), triads {tri}")
    # tacticity targets
    e, x, b = zigzag_vinyl([1] * 30)
    f = write_data("zigzag_iso30", e, x, b, box=200.0)
    for tac, status in (("atactic", "FAIL"), ("isotactic", "PASS"), ("syndiotactic", "FAIL"), ("any", "PASS"),
                        ("1.0", "PASS")):
        r = run_check("*CC(*)Cl", f, tacticity=tac)
        check(f"isotactic 30-mer against target {tac}", r["status"] == status, r["status"])
    rng = random.Random(5)
    sides = [rng.choice((1, -1)) for _ in range(60)]
    e, x, b = zigzag_vinyl(sides)
    f = write_data("zigzag_random60", e, x, b, box=400.0)
    r = run_check("*CC(*)Cl", f)
    nm = sum(s == t for s, t in zip(sides, sides[1:]))
    sc = r["stereocenters"][0]
    check("random 60-mer: dyads counted exactly and accepted as atactic",
          sc["n_meso"] == nm and sc["n_dyads"] == 59 and r["status"] == "PASS",
          f"meso {sc['n_meso']}/{sc['n_dyads']}, expected {nm}/59, p = {sc.get('p_value')}")
    # other vinyl substituents in the same zigzag: methyl needs the chain end left out
    e, x, b = zigzag_vinyl([1, 1, -1, 1, 1, 1], sub="F")
    r = run_check("*CC(*)F", write_data("zigzag_F", e, x, b), tacticity="any")
    check("zigzag with F: 3 of 5 dyads meso", r["stereocenters"][0]["n_meso"] == 3 and
          r["stereocenters"][0]["n_dyads"] == 5, f"{r['stereocenters'][0]['n_meso']}/{r['stereocenters'][0]['n_dyads']}")


def test_random_oligomers():
    rng = random.Random(2026)
    # vinyl-type and other stereocenters: (name, open SMILES, the two specified forms)
    centers = [("PS", "*CC(*)c1ccccc1", "*C[C@H](*)c1ccccc1", "*C[C@@H](*)c1ccccc1"),
               ("PP", "*CC(*)C", "*C[C@H](*)C", "*C[C@@H](*)C"),
               ("PMMA", "*CC(*)(C)C(=O)OC", "*C[C@](*)(C)C(=O)OC", "*C[C@@](*)(C)C(=O)OC"),
               ("PPOX", "*CC(C)O*", "*C[C@H](C)O*", "*C[C@@H](C)O*"),
               ("PLA", "*OC(C)C(*)=O", "*O[C@H](C)C(*)=O", "*O[C@@H](C)C(*)=O")]
    for name, open_smi, s1, s2 in centers:
        n = 7
        pat = [rng.choice((0, 1)) for _ in range(n)]
        mh = zip_chain([(s1, s2)[p] for p in pat], seed=rng.randrange(1, 10 ** 6))
        e, x, b = mol_arrays(mh)
        e2, x2, b2, mol, ids = two_copies(e, x, b, rng)
        f = write_data(f"olig_{name}", e2, x2, b2, ids=ids, mol=mol, wrap=True)
        r = run_check(open_smi, f, tacticity="any")
        sc = r["stereocenters"][0]
        # PP and PMMA: the last unit carries two methyl groups (its own and the chain end), so it
        # is not a stereocenter and is left out
        last = n - 1 if name in ("PP", "PMMA") else n
        want_m = sum(pat[i] == pat[i + 1] for i in range(last - 1))
        ok = r["topology"]["ok"] and sc["n_dyads"] == last - 1 and sc["n_meso"] == want_m and \
            sc["n_distinct_chains"] == 1 and sc["n"] == 2 * last
        check(f"{name} 7-mer with chosen configurations {pat}: dyads", ok,
              f"meso {sc['n_meso']}/{sc['n_dyads']}, expected {want_m}/{last - 1}; chains {sc['n_chains']}")
        for spec, own in ((s1, 0), (s2, 1)):
            r = run_check(spec, f)
            sc = r["stereocenters"][0]
            want_wrong = 2 * sum(p != own for p in pat[:last])
            check(f"{name} 7-mer against specified {spec}", sc["n_wrong"] == want_wrong,
                  f"wrong {sc['n_wrong']}, expected {want_wrong}")
    # double bonds on the backbone and in a side group
    dbl = [("PBD", "*CC=CC*", "*C/C=C\\C*", "*C/C=C/C*", "backbone"),
           ("PI", "*CC(C)=CC*", "*C/C(C)=C\\C*", "*C/C(C)=C/C*", "backbone"),
           ("side", "*CC(*)C=CC", "*CC(*)/C=C\\C", "*CC(*)/C=C/C", "side group")]
    for name, open_smi, s_cis, s_trans, where in dbl:
        n = 8
        pat = [rng.choice((0, 1)) for _ in range(n)]
        mh = zip_chain([(s_cis, s_trans)[p] for p in pat], seed=rng.randrange(1, 10 ** 6))
        e, x, b = mol_arrays(mh)
        e2, x2, b2, mol, ids = two_copies(e, x, b, rng)
        f = write_data(f"olig_{name}", e2, x2, b2, ids=ids, mol=mol, wrap=True)
        r = run_check(open_smi, f, tacticity="any")
        db = r["double_bonds"][0]
        ncis = 2 * pat.count(0)
        check(f"{name} 8-mer with chosen geometry {pat}: counts",
              r["topology"]["ok"] and db["n"] == 2 * n and db["n_cis"] == ncis and db["where"] == where and
              db["target"] is None, f"{db['n_cis']} cis of {db['n']}, expected {ncis}; {db['where']}")
        r = run_check(s_cis, f, tacticity="any")
        db = r["double_bonds"][0]
        check(f"{name} 8-mer against the cis SMILES", db["target"] == "cis" and db["n_wrong"] == 2 * n - ncis and
              r["status"] == ("PASS" if ncis == 2 * n else "FAIL"), f"wrong {db['n_wrong']}, expected {2 * n - ncis}")
        r = run_check(s_trans, f, tacticity="any")
        db = r["double_bonds"][0]
        check(f"{name} 8-mer against the trans SMILES", db["target"] == "trans" and db["n_wrong"] == ncis,
              f"wrong {db['n_wrong']}, expected {ncis}")
    # the cis-polyisoprene SMILES written two ways (as in the build test) describe the same target
    mh = zip_chain(["*C/C(C)=C\\C*"] * 6, seed=3)
    e, x, b = mol_arrays(mh)
    f = write_data("olig_cisPI", e, x, b)
    for smi in ("*C/C(C)=C\\C*", "*C/C=C(/C)C*"):
        r = run_check(smi, f)
        db = r["double_bonds"][0]
        check(f"all-cis polyisoprene 6-mer against {smi}", db["n_cis"] == 6 and db["n_wrong"] == 0 and
              r["status"] == "PASS", f"{db['n_cis']} cis, wrong {db['n_wrong']}, {r['status']}")


def test_reference_compare():
    a = zigzag_vinyl([1, 1, 1, 1, 1, 1])
    b = zigzag_vinyl([1, -1, 1, 1, -1, -1])
    fa, fb = write_data("cmp_a", *a), write_data("cmp_b", *b)
    r = run_check("*CC(*)Cl", fb, reference=fa, tacticity="any")
    ch = r["reference"]["changes"]["stereocenters_inverted"]
    check("reference comparison counts inverted centers", ch["n"] == 6 and ch["n_changed"] == 3, str(ch))
    r = run_check("*CC(*)Cl", fa, reference=fa, tacticity="any")
    check("reference comparison with itself: none", r["reference"]["changes"]["stereocenters_inverted"]["n_changed"] == 0)


def test_acyl():
    # nylon 6 tetramer: RDKit builds trans amides; then one is turned to cis by hand
    mh = zip_chain(["*CCCCCC(=O)N*"] * 4, seed=7)
    patt = Chem.MolFromSmarts("[CX4][CX3](=O)[NX3;H1][CX4]")
    hits = mh.GetSubstructMatches(patt)
    conf = mh.GetConformer()
    for h in hits:                                              # start from all trans
        rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[3], h[4], 180.0)
    e, x, b = mol_arrays(mh)
    r = run_check("*CCCCCC(=O)N*", write_data("pa6_trans", e, x, b))
    g = [q for q in r["acyl_torsions"] if q["group"] == "secondary amide"][0]
    check("nylon 6 tetramer, all trans", len(hits) == 4 and g["n"] == 4 and g["n_abnormal"] == 0 and
          r["status"] == "PASS", f"{g['states']}, {r['status']}")
    h = hits[1]
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[3], h[4], 0.0)
    e, x, b = mol_arrays(mh)
    f = write_data("pa6_onecis", e, x, b)
    r = run_check("*CCCCCC(=O)N*", f)
    g = [q for q in r["acyl_torsions"] if q["group"] == "secondary amide"][0]
    check("nylon 6 tetramer, one amide turned cis", g["states"].get("cis") == 1 and g["n_abnormal"] == 1 and
          r["status"] == "FAIL", f"{g['states']}, {r['status']}")
    r = run_check("*CCCCCC(=O)N*", f, hot=True)
    check("the same cell marked as hot (anneal temperature): reported, not a failure", r["status"] == "PASS" and
          any("secondary amide: 1 of 4" in w and "hot cell" in w for w in r["warnings"]), f"{r['status']}, {r['warnings']}")
    # methyl acrylate trimer: one side-group ester turned to E
    mh = zip_chain(["*CC(*)C(=O)OC"] * 3, seed=9)
    patt = Chem.MolFromSmarts("O=[CX3][OX2][CH3]")
    hits = mh.GetSubstructMatches(patt)
    conf = mh.GetConformer()
    for h in hits:
        rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[2], h[3], 0.0)
    rdMolTransforms.SetDihedralDeg(conf, hits[0][0], hits[0][1], hits[0][2], hits[0][3], 180.0)
    e, x, b = mol_arrays(mh)
    r = run_check("*CC(*)C(=O)OC", write_data("pma_oneE", e, x, b), tacticity="any")
    g = [q for q in r["acyl_torsions"] if q["group"] == "ester"][0]
    check("methyl acrylate trimer, one ester turned E", len(hits) == 3 and g["n"] == 3 and
          g["states"].get("E") == 1 and g["states"].get("Z") == 2, f"{g['states']}")
    # PET dimer CH3-[O-CH2CH2-O-C(=O)-Ph-C(=O)]2-CH3: three ester C(=O)-O bonds, one of them the bond
    # that joins the two units; the last C(=O) carries the methyl end and is a ketone
    mh = zip_chain(["*OCCOC(=O)c1ccc(cc1)C(*)=O"] * 2, seed=4)
    e, x, b = mol_arrays(mh)
    r = run_check("*OCCOC(=O)c1ccc(cc1)C(*)=O", write_data("pet2", e, x, b))
    g = [q for q in r["acyl_torsions"] if q["group"] == "ester"]
    check("PET dimer: three ester C(=O)-O bonds, one of them across a junction", g and g[0]["n"] == 3 and
          g[0]["n_abnormal"] == sum(abs(rdMolTransforms.GetDihedralDeg(mh.GetConformer(), *h)) > 90 for h in
                                    mh.GetSubstructMatches(Chem.MolFromSmarts("O=[CX3][OX2][#6]"))),
          f"{g[0]['n'] if g else 0} found, {g[0].get('n_abnormal') if g else '?'} E (RDKit dihedrals agree)")
    mh = zip_chain(["*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O"] * 2, seed=4)
    e, x, b = mol_arrays(mh)
    r = run_check("*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O", write_data("pc2", e, x, b))
    # polycarbonate dimer: one carbonate between the units (two C(=O)-O torsions); the C(=O) of the
    # last unit carries the methyl end and counts as an ester (one torsion)
    g = {q["group"]: q["n"] for q in r["acyl_torsions"]}
    check("polycarbonate dimer: one carbonate (two torsions) and the chain-end ester (one)",
          g.get("carbonate") == 2 and g.get("ester (chain end)") == 1, str(g))
    # one of the two carbonate torsions turned to E: reported, and a failure only when a limit is set
    patt = Chem.MolFromSmarts("O=[CX3]([OX2]c)[OX2]c")
    h = mh.GetSubstructMatches(patt)[0]
    conf = mh.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[2], h[3], 0.0)
    rdMolTransforms.SetDihedralDeg(conf, h[0], h[1], h[4], h[5], 180.0)
    f = write_data("pc2_oneE", *mol_arrays(mh))
    r = run_check("*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O", f)
    g = [q for q in r["acyl_torsions"] if q["group"] == "carbonate"][0]
    check("polycarbonate dimer, one carbonate torsion turned E: counted and reported, no limit by default",
          g["states"].get("E") == 1 and g["states"].get("Z") == 1 and
          not any("carbonate" in x for x in r["failures"]) and any("carbonate: 1 of 2 not Z" in w for w in r["warnings"]),
          f"{g['states']}, failures {r['failures']}")
    old, CS.CARBONATE_E_MAX = CS.CARBONATE_E_MAX, 0.2
    try:
        r = run_check("*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O", f)
    finally:
        CS.CARBONATE_E_MAX = old
    check("with a carbonate limit of 20%: fail", r["status"] == "FAIL" and
          any("carbonate: 1 of 2 not Z" in x for x in r["failures"]), f"{r['status']}, {r['failures']}")
    check("limits by group: amide 2%, ester 5%, carbonate, carbamate and urea none",
          CS.acyl_limit("secondary amide") == CS.AMIDE_CIS_MAX and CS.acyl_limit("ester") == CS.ESTER_E_MAX and
          CS.acyl_limit("ester (chain end)") == CS.ESTER_E_MAX and CS.acyl_limit("carbonate") is None and
          CS.acyl_limit("carbamate") is None and CS.acyl_limit("carbamate N") is None and CS.acyl_limit("urea N") is None)
    r = run_check("*c1ccc2c(c1)C(=O)N(*)C2=O",
                  write_data("imide2", *mol_arrays(zip_chain(["*c1ccc2c(c1)C(=O)N(*)C2=O"] * 2, seed=6))))
    g = r["acyl_torsions"]
    check("imide ring: amide bonds inside the ring are skipped, nothing fails",
          all(q["n"] == 0 for q in g) and sum(q["n_ring_skipped"] for q in g) == 4 and r["status"] == "PASS",
          f"{[(q['group'], q['n'], q['n_ring_skipped']) for q in g]}, {r['status']}")


def test_spearing():
    for name, off, want in (("through the center", (0.0, 0.0, 0.0), 1), ("0.9 A off center", (0.9, 0.0, 0.0), 1),
                            ("outside the ring", (1.9, 0.0, 0.0), 0), ("far away", (6.0, 0.0, 0.0), 0),
                            ("above the ring", (0.0, 0.0, 3.0), 0)):
        e, x, b, mol = benzene_and_ethane(off)
        r = run_check("", write_data("spear_" + name.replace(" ", "_"), e, x, b, mol=mol, box=20.0))
        sp = r["ring_spearing"]
        ok = sp["n_rings"] == 1 and sp["n_speared"] == want and r["status"] == ("FAIL" if want else "PARTIAL")
        if want:
            ok = ok and sp["speared"][0]["bond_elements"] == "C-C" and not sp["speared"][0]["same_molecule"]
        check(f"benzene and a C-C bond {name}: {want} speared", ok, f"{sp['n_speared']} speared, {r['status']}")
    # the same through-the-center case with the ring sitting on a periodic boundary
    e, x, b, mol = benzene_and_ethane((0.0, 0.0, 0.0))
    x = [[p[0] + 19.6, p[1] + 19.9, p[2] + 10.0] for p in x]     # ring center 0.4 A from the x face
    r = run_check("", write_data("spear_pbc", e, x, b, mol=mol, box=20.0, wrap=True, center=False), periodic="yes")
    check("speared ring across a periodic boundary", r["ring_spearing"]["n_speared"] == 1,
          f"{r['ring_spearing']['n_speared']}")
    f = Path(TMP) / "spear_pbc.data"
    xs = [float(l.split()[4]) for l in f.read_text().split("Atoms # full")[1].split("Bonds")[0].strip().split("\n")]
    check("  (the ring atoms really are on both sides of the box)", max(xs) - min(xs) > 10.0, f"x span {max(xs) - min(xs):.1f}")
    # two interlocked rings, as found in the equilibrated polystyrene cells
    e, x, b, _ = benzene_and_ethane((6.0, 0.0, 0.0))
    e, b = e[:12], [q for q in b if q[0] < 12 and q[1] < 12]
    c30, s30 = math.cos(math.pi / 6), math.sin(math.pi / 6)
    x = [[c30 * p[0] - s30 * p[1], s30 * p[0] + c30 * p[1], p[2]] for p in x[:12]]   # ring 1 turned 30 degrees
    # ring 2: the same ring stood up in the xz plane and shifted so that one bond of each ring
    # passes through the middle of the other
    x2 = [[p[0] + 1.4 * c30, p[2], p[1]] for p in x]
    r = run_check("", write_data("catenane", e * 2, x + x2, b + [(i + 12, j + 12) for i, j in b],
                                 mol=[1] * 12 + [2] * 12, box=20.0))
    check("two interlocked benzene rings: each speared once", r["ring_spearing"]["n_speared"] == 2,
          f"{r['ring_spearing']['n_speared']}")


def test_sanity():
    e, x, b = butene(True)
    q = [0.0] * len(e)
    q[0], q[1] = 0.25, -0.20
    r = run_check("*C/C=C\\C*", write_data("san_charge", e, x, b, charges=q))
    check("net charge +0.05 reported and failed", abs(r["sanity"]["net_charge"] - 0.05) < 1e-6 and r["status"] == "FAIL",
          f"{r['sanity']['net_charge']:+.4f}")
    r = run_check("*C/C=C\\C*", write_data("san_stretch", e, x, b, r0={0: 1.10}))   # C1-C2 is 1.50 A
    bd = r["sanity"]["bonds"]
    check("a bond 0.40 A from its force-field length", bd["n_dev_gt_fail"] == 1 and abs(bd["max_abs_dev"] - 0.401) < 0.01
          and r["status"] == "FAIL", f"max dev {bd['max_abs_dev']:.3f}")
    r = run_check("*C/C=C\\C*", write_data("san_stretch", e, x, b, r0={0: 1.10}), hot=True)
    check("the same bond in a hot cell (anneal temperature): reported, not a failure", r["status"] == "PASS" and
          any("1 bond(s) more than 0.3 A" in w and "hot cell: fails above 0.6 A" in w for w in r["warnings"]),
          f"{r['status']}, {r['warnings']}")
    r = run_check("*C/C=C\\C*", write_data("san_stretch_far", e, x, b, r0={0: 0.85}), hot=True)
    check("a bond 0.65 A from its force-field length fails in a hot cell too", r["status"] == "FAIL" and
          r["sanity"]["bonds"]["n_dev_gt_fail_hot"] == 1 and any("more than 0.6 A" in f for f in r["failures"]),
          f"{r['status']}, {r['failures']}")
    r = run_check("*C/C=C\\C*", write_data("san_ok", e, x, b))
    check("clean cis-2-butene passes every sanity limit", r["status"] == "PASS" and r["sanity"]["bonds"]["max_abs_dev"] < 1e-4
          and r["sanity"]["contacts"]["n_below_fail"] == 0 and r["sanity"]["sp2_carbons"]["n_pyramidal"] == 0)
    e2, x2, b2 = e * 2, x + [[p[0] + 0.5, p[1], p[2] + 0.6] for p in x], b + [(i + len(e), j + len(e)) for i, j in b]
    r = run_check("*C/C=C\\C*", write_data("san_overlap", e2, x2, b2, mol=[1] * len(e) + [2] * len(e)))
    check("two overlapping molecules: close contacts fail", r["sanity"]["contacts"]["n_below_fail"] > 0 and
          r["status"] == "FAIL", f"{r['sanity']['contacts']['n_below_fail']} contacts, closest "
          f"{r['sanity']['contacts']['min_distance']:.2f}")
    x3 = [list(p) for p in x]
    x3[1][2] += 0.6                                             # push sp2 carbon C2 out of its plane
    r = run_check("*C/C=C\\C*", write_data("san_pyr", e, x3, b))
    check("pyramidal sp2 carbon is noted", r["sanity"]["sp2_carbons"]["n_pyramidal"] >= 1,
          f"{r['sanity']['sp2_carbons']['n_pyramidal']}")
    # an isolated molecule in a tight box (pysimm polymer.lmps) is treated as not periodic
    lo = [min(p[k] for p in x) for k in range(3)]
    hi = [max(p[k] for p in x) for k in range(3)]
    txt = write_data("san_tight", e, x, b).read_text()
    shift = [30.0 - (lo[k] + hi[k]) / 2 for k in range(3)]
    for k, ax in enumerate("xyz"):
        txt = txt.replace(f"0.0 60.0 {ax}lo {ax}hi", f"{lo[k] + shift[k]:.6f} {hi[k] + shift[k]:.6f} {ax}lo {ax}hi")
    f = Path(TMP) / "san_tight.data"
    f.write_text(txt)
    r = run_check("*C/C=C\\C*", f)
    check("molecule in a tight box: recognized as not periodic, still passes",
          r["sanity"]["periodic"] is False and r["status"] == "PASS", f"periodic {r['sanity']['periodic']}, {r['status']}")


def test_topology():
    rng = random.Random(1)
    # head-to-head isomer with the same composition as the head-to-tail dimer
    for name, smi, ok_want in (("head-to-tail", "CCC(Cl)CC(Cl)C", True), ("head-to-head", "CCC(Cl)C(Cl)CC", False)):
        mh = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(mh, randomSeed=5)
        e, x, b = mol_arrays(mh)
        r = run_check("*CC(*)Cl", write_data("topo_" + name, e, x, b, ids=shuffled_ids(len(e), rng)), tacticity="any")
        check(f"{name} dimer against *CC(*)Cl", r["topology"]["ok"] == ok_want and
              r["status"] == ("PASS" if ok_want else "FAIL"), r["topology"].get("problem", "ok"))
    mh = Chem.AddHs(Chem.MolFromSmiles("CCC(Cl)CC(Br)C".replace("Br", "F")))
    AllChem.EmbedMolecule(mh, randomSeed=5)
    r = run_check("*CC(*)Cl", write_data("topo_wrong_atom", *mol_arrays(mh)))
    check("one Cl replaced by F: topology fails", not r["topology"]["ok"] and r["status"] == "FAIL",
          r["topology"].get("problem", ""))
    # chains of different length in one cell
    m1 = mol_arrays(zip_chain(["*CC(*)Cl"] * 3, seed=2))
    m2 = mol_arrays(zip_chain(["*CC(*)Cl"] * 4, seed=2))
    n1 = len(m1[0])
    e, x = m1[0] + m2[0], m1[1] + [[p[0] + 20, p[1], p[2]] for p in m2[1]]
    b = m1[2] + [(i + n1, j + n1) for i, j in m2[2]]
    r = run_check("*CC(*)Cl", write_data("topo_two_lengths", e, x, b, mol=[1] * n1 + [2] * len(m2[0])))
    check("two chain lengths in one cell: topology fails", not r["topology"]["ok"], r["topology"].get("problem", ""))
    # large symmetric chain: polyethylene 100-mer maps (graph matching does not stall)
    mh = zip_chain(["*CC*"] * 40, seed=8)
    r = run_check("*CC*", write_data("pe40", *mol_arrays(mh), box=200.0))
    check("polyethylene 40-mer maps onto its target", r["topology"]["ok"] and r["topology"]["n_units"] == 40 and
          r["status"] == "PASS", r["status"])
    # a bad SMILES is an error, not a pass
    try:
        run_check("*CC", write_data("pe_bad", *mol_arrays(mh), box=200.0))
        ok = False
    except ValueError:
        ok = True
    check("SMILES with one '*' raises an error", ok)


def test_cli():
    import json
    import subprocess
    e, x, b = butene(False)
    f = write_data("cli_trans", e, x, b)
    out = Path(TMP) / "cli.json"
    p = subprocess.run([sys.executable, str(ROOT / "3.Analysis" / "check_structure.py"), "--smiles", "*C/C=C\\C*",
                        "--data", str(f), "--json", str(out), "--name", "T1"], capture_output=True, text=True)
    rep = json.loads(out.read_text())
    check("command line: exit code 1 and FAIL for the wrong isomer", p.returncode == 1 and rep["status"] == "FAIL" and
          rep["schema"] == CS.SCHEMA and "STATUS FAIL" in p.stdout, f"exit {p.returncode}")
    p = subprocess.run([sys.executable, str(ROOT / "3.Analysis" / "check_structure.py"), "--smiles", "*C/C=C/C*",
                        "--data", str(f), "--quiet"], capture_output=True, text=True)
    check("command line: exit code 0 for the right isomer", p.returncode == 0 and p.stdout == "", f"exit {p.returncode}")


def main():
    global TMP
    with tempfile.TemporaryDirectory() as tmp:
        TMP = tmp
        test_helpers()
        test_spearing()
        if not HAVE_RDKIT:
            print("SKIP  RDKit not available: only the helper and ring tests ran")
        else:
            test_butene()
            test_fluorobutane()
            test_zigzag()
            test_random_oligomers()
            test_reference_compare()
            test_acyl()
            test_sanity()
            test_topology()
            test_cli()
    print(f"\n{len(FAILS)} failed" if FAILS else "\nall checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
