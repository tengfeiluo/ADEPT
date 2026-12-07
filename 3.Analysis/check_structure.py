#!/usr/bin/env python3
"""ADEPT2 structure check: does a built or equilibrated cell contain the polymer its SMILES describes?

    python check_structure.py --smiles '*C/C=C\\C*' --data amorphous_polymer_X.lmps
    python check_structure.py --smiles '*CC(*)c1ccccc1' --data X_eq2.data --reference amorphous_polymer_X.lmps

What is checked
  topology   every molecule is cap-(repeat unit)n-cap, joined head to tail, with the same n
  (a) double bonds   cis or trans geometry of every double bond that can have one, on the backbone
                     and in side groups, against the SMILES
  (b) stereocenters  configuration of every tetrahedral stereocenter against the SMILES; for
                     centers the SMILES leaves open, the tacticity that was built (meso and racemo
                     dyads, triads)
  (c) acyl torsions  amide (trans or cis) and ester, carbonate, carbamate (Z or E) populations
  (d) ring spearing  a bond that passes through a ring
  (e) sanity         net charge, bond lengths against the force-field values, close contacts,
                     flattened sp3 centers and pyramidal sp2 carbons

How it works. The repeat-unit SMILES (two '*' ends) defines the target chain: n copies joined
tail to head with a methyl group (or H) on each end, n taken from the atom count. Each molecule in
the data file is matched to that chain atom by atom (graph matching on elements and bonds; bond
orders are not needed from the data file). After that every double bond, stereocenter and acyl
group of the target is known in the built structure and is measured from the coordinates:

  double bond   dihedral ref_a - a = b - ref_b; cis below 90 degrees, trans above. On the backbone
                the reference atoms are the chain neighbors, so cis and trans have the polymer
                meaning (cis-1,4 and trans-1,4).
  stereocenter  sign of the volume spanned by its four neighbors, taken in a fixed order of roles
                (previous unit, atoms of its own unit by SMILES position, next unit). Two centers
                with the same sign are the same configurational unit.
  dyad          neighboring units with the same sign are meso (m), with opposite sign racemo (r).
                For vinyl polymers this is the usual definition (checked on a hand-built zigzag
                chain in tests/test_check_structure.py). Isotactic is all m, syndiotactic all r,
                atactic (Bernoulli) half and half.
  acyl torsion  dihedral O=C-X-R (X is N or O, R the substituent on X). Near 0 is the normal
                state: trans amide, Z ester. Near 180 is cis amide, E ester.

The target. What the SMILES says is required. What it does not say follows these rules:
  double bond without / or \\         no target; cis and trans are counted and reported
  stereocenter without @ or @@       atactic: meso fraction 0.5 (change with --tacticity)
  secondary amide                    trans
  ester, carbonate, carbamate        Z
  tertiary amide, ring bonds         no target; reported or skipped (rings smaller than 8 atoms
                                     cannot isomerize)

A result fails when the topology does not match, a specified double bond or stereocenter is wrong,
the meso fraction is inconsistent with the tacticity target (exact binomial test), more than
AMIDE_CIS_MAX of the secondary amides are cis, more than ESTER_E_MAX of the esters are E, any ring
is speared, or a sanity limit is exceeded. Carbonates, carbamates and ureas are counted and reported
but have no limit unless CARBONATE_E_MAX is set. With --hot (a cell at the anneal temperature) the
amide and ester populations are reported and do not fail the cell, and the bond-length limit is
BOND_DEV_FAIL_HOT instead of BOND_DEV_FAIL (at 1000 K about one cell in twenty has a bond 0.30 to 0.39 A
from its force-field length at a given instant; the hot limit only catches a structure that has come
apart). Limits are the constants below and can be changed on the command line.

Needs RDKit for the SMILES target. Without RDKit (or without --smiles) only parts (d) and (e) run
and the status is PARTIAL. No numpy. The data file must be atom_style full with an orthogonal box.

Limits of the method
  * The cells of a build are rigid copies of one grown chain, so dyads are counted on the distinct
    chains only (the copies add no information).
  * In a repeat unit whose chain reads the same in both directions, a specified stereocenter has
    no absolute meaning; only the dyads are meaningful.
  * Units at the chain ends whose substituents become equivalent (the last unit of polypropylene
    carries two methyl groups) are left out.
"""
import argparse
import json
import math
import sys
from collections import Counter, defaultdict, deque

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # RDKit missing: parts (d) and (e) still run
    Chem = None

SCHEMA = "adept2-structure-check-1"

# ---- limits (see the rules in the module text)
CHARGE_TOL = 0.01          # |net charge| above this fails, e
BOND_DEV_FAIL = 0.30       # a bond this far from its force-field length fails, Angstrom
BOND_DEV_FAIL_HOT = 0.60   # the same limit for a cell at the anneal temperature (--hot)
BOND_DEV_WARN = 0.20       # counted and reported
CONTACT_FAIL = 0.90        # two atoms that are not bonded neighbors closer than this fail, Angstrom
RESTRAIN_K = 15.0          # kcal/mol: a restrained torsion costs 2K in the opposite form
RESTRAIN_KINDS = ("double bond", "secondary amide", "ester")
CONTACT_SCAN = 1.50        # contacts are searched up to this distance
MAX_RING = 12              # rings up to this size are tested for spearing
AMIDE_CIS_MAX = 0.02       # allowed fraction of cis secondary amides
ESTER_E_MAX = 0.05         # allowed fraction of E esters
CARBONATE_E_MAX = None     # carbonates, carbamates, ureas: both forms are populated at room temperature and
                           # nothing restrains them, so by default they are reported and never fail a cell
TACTICITY_P = 0.01         # meso fraction inconsistent with the target below this p-value
TACTIC_PURE = 0.95         # isotactic / syndiotactic targets need this fraction of m / r dyads
FLAT_VOLUME = 2.0          # |volume| of the four neighbors below this: center flattened, Angstrom^3
SP2_PYRAMID = 0.35         # sp2 carbon this far out of the plane of its neighbors, Angstrom

MASSES = {"H": 1.008, "D": 2.014, "Li": 6.94, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
          "F": 18.998, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.086, "P": 30.974,
          "S": 32.06, "Cl": 35.45, "K": 39.098, "Ca": 40.078, "Ge": 72.63, "Se": 78.971,
          "Br": 79.904, "Sn": 118.71, "I": 126.904}


# ------------------------------------------------------------------------------ LAMMPS data file
class Structure:
    """Atoms, bonds and box of a LAMMPS data file (atom_style full, orthogonal box)."""

    def __init__(self, path, periodic="auto"):
        self.path = str(path)
        self.box_lo, self.box_hi = [0.0] * 3, [0.0] * 3
        self.mass, self.atoms, self.bonds, self.bond_coeff = {}, {}, [], {}
        self._read(path)
        self.L = [self.box_hi[k] - self.box_lo[k] for k in range(3)]
        self.elem = {i: element_of(self.mass[a[1]]) for i, a in self.atoms.items()}
        self.pos = {i: a[3] for i, a in self.atoms.items()}
        self.nb = defaultdict(list)
        for _, a, b in self.bonds:
            self.nb[a].append(b)
            self.nb[b].append(a)
        self.periodic = self._is_periodic() if periodic == "auto" else (periodic in (True, "yes"))
        self.molecules = self._components()

    def _read(self, path):
        sec = None
        with open(path) as fh:
            lines = fh.read().split("\n")
        for ln, raw in enumerate(lines):
            s = raw.split("#")[0].strip()
            if ln == 0 or not s:
                continue
            a = s.split()
            if a[0][0].isalpha():
                sec = s
                if sec == "Atoms" and "#" in raw and raw.split("#")[1].strip() not in ("", "full"):
                    raise ValueError(f"{path}: atom_style {raw.split('#')[1].strip()!r}; only full is read")
                continue
            if sec is None:
                if s.endswith("xlo xhi"):
                    self.box_lo[0], self.box_hi[0] = float(a[0]), float(a[1])
                elif s.endswith("ylo yhi"):
                    self.box_lo[1], self.box_hi[1] = float(a[0]), float(a[1])
                elif s.endswith("zlo zhi"):
                    self.box_lo[2], self.box_hi[2] = float(a[0]), float(a[1])
                elif s.endswith("xy xz yz"):
                    raise ValueError(f"{path}: triclinic box is not supported")
            elif sec == "Masses":
                self.mass[int(a[0])] = float(a[1])
            elif sec == "Atoms":
                self.atoms[int(a[0])] = (int(a[1]), int(a[2]), float(a[3]),
                                         (float(a[4]), float(a[5]), float(a[6])))
            elif sec == "Bonds":
                self.bonds.append((int(a[1]), int(a[2]), int(a[3])))
            elif sec == "Bond Coeffs":
                self.bond_coeff[int(a[0])] = [float(x) for x in a[1:] if _isfloat(x)]
        if not self.atoms:
            raise ValueError(f"{path}: no Atoms section found")

    def _is_periodic(self):
        """A single molecule written with the box drawn tightly around it (pysimm polymer.lmps) is
        not a periodic cell: atoms then sit on both faces of the box along every axis."""
        for k in range(3):
            lo = min(p[k] for p in self.pos.values())
            hi = max(p[k] for p in self.pos.values())
            if abs(lo - self.box_lo[k]) > 1e-3 or abs(hi - self.box_hi[k]) > 1e-3:
                return True
        return False

    def _components(self):
        seen, out = set(), []
        for i in sorted(self.atoms):
            if i in seen:
                continue
            comp, q = [], deque([i])
            seen.add(i)
            while q:
                u = q.popleft()
                comp.append(u)
                for v in self.nb[u]:
                    if v not in seen:
                        seen.add(v)
                        q.append(v)
            out.append(sorted(comp))
        return out

    def d(self, i, j):
        """Vector from atom i to atom j (minimum image in a periodic cell)."""
        return self.dp(self.pos[i], self.pos[j])

    def dp(self, p, q):
        v = [q[k] - p[k] for k in range(3)]
        if self.periodic:
            for k in range(3):
                v[k] -= self.L[k] * round(v[k] / self.L[k])
        return v


def _isfloat(x):
    try:
        float(x)
        return True
    except ValueError:
        return False


def element_of(mass):
    best = min(MASSES, key=lambda e: abs(MASSES[e] - mass))
    if abs(MASSES[best] - mass) > 0.15:
        raise ValueError(f"no element for mass {mass}")
    return "H" if best == "D" else best


# ------------------------------------------------------------------------------ small vector math
def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def norm(a):
    return math.sqrt(dot(a, a))


def dihedral_deg(b1, b2, b3):
    """Dihedral angle of three consecutive bond vectors, degrees, in (-180, 180]."""
    n1, n2 = cross(b1, b2), cross(b2, b3)
    l2 = norm(b2) or 1.0
    return math.degrees(math.atan2(dot(cross(n1, n2), [x / l2 for x in b2]), dot(n1, n2)))


def neighbor_volume(v1, v2, v3, v4):
    """Six times the signed volume of the tetrahedron of four neighbor positions given relative to
    the center. For an ideal center this is -4 * v1.(v2 x v3); it does not move with the center."""
    return dot(sub(v2, v1), cross(sub(v3, v1), sub(v4, v1)))


def perm_parity(src, dst):
    """+1 or -1: parity of the permutation that takes the order src to the order dst."""
    idx = [src.index(x) for x in dst]
    par, seen = 1, [False] * len(idx)
    for i in range(len(idx)):
        if seen[i]:
            continue
        j, n = i, 0
        while not seen[j]:
            seen[j] = True
            j = idx[j]
            n += 1
        if n % 2 == 0:
            par = -par
    return par


def wilson(k, n, z=1.96):
    if n == 0:
        return None
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [max(0.0, c - h), min(1.0, c + h)]


def binom_p(k, n, p):
    """Two-sided exact binomial p-value (sum of outcomes no more likely than the observed one)."""
    if n == 0:
        return None
    if p <= 0.0:
        return 1.0 if k == 0 else 0.0
    if p >= 1.0:
        return 1.0 if k == n else 0.0
    lp, lq = math.log(p), math.log(1.0 - p)      # in logarithms, so that long chains do not overflow
    lg = [math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
          for i in range(n + 1)]
    return min(1.0, sum(math.exp(x) for x in lg if x <= lg[k] + 1e-9))


# ------------------------------------------------------------------------------ cell list
class Grid:
    """Points in cells of side >= cut, for neighbor searches in a periodic or open box."""

    def __init__(self, st, points, cut):
        self.st, self.cut = st, cut
        if st.periodic:
            self.lo, L = st.box_lo, st.L
        else:
            self.lo = [min(p[k] for p in points.values()) - 1e-6 for k in range(3)]
            L = [max(p[k] for p in points.values()) - self.lo[k] + 1e-3 for k in range(3)]
        self.n = [max(1, int(L[k] / cut)) for k in range(3)]
        self.w = [L[k] / self.n[k] for k in range(3)]
        self.cells = defaultdict(list)
        self.points = points
        for key, p in points.items():
            self.cells[self._cell(p)].append(key)

    def _cell(self, p):
        c = []
        for k in range(3):
            i = int(math.floor((p[k] - self.lo[k]) / self.w[k]))
            c.append(i % self.n[k] if self.st.periodic else min(max(i, 0), self.n[k] - 1))
        return tuple(c)

    def near(self, p):
        """Keys of all points in the cells around p."""
        c = self._cell(p)
        seen = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    q = [c[0] + dx, c[1] + dy, c[2] + dz]
                    if self.st.periodic:
                        q = [q[k] % self.n[k] for k in range(3)]
                    elif any(q[k] < 0 or q[k] >= self.n[k] for k in range(3)):
                        continue
                    q = tuple(q)
                    if q in seen:
                        continue
                    seen.add(q)
                    yield from self.cells.get(q, ())


# ------------------------------------------------------------------------------ (e) sanity
def sanity(st):
    out = {}
    q = sum(a[2] for a in st.atoms.values())
    out["net_charge"] = q
    out["n_atoms"] = len(st.atoms)
    out["n_molecules"] = len(st.molecules)
    out["periodic"] = st.periodic
    # bond lengths against the harmonic r0 in the file
    devs, no_r0 = [], 0
    for t, a, b in st.bonds:
        c = st.bond_coeff.get(t)
        if not c or len(c) < 2:
            no_r0 += 1
            continue
        devs.append((norm(st.d(a, b)) - c[1], a, b, c[1]))
    devs.sort(key=lambda x: -abs(x[0]))
    out["bonds"] = {"n": len(st.bonds), "n_without_r0": no_r0,
                    "max_abs_dev": abs(devs[0][0]) if devs else None,
                    "n_dev_gt_warn": sum(abs(x[0]) > BOND_DEV_WARN for x in devs),
                    "n_dev_gt_fail": sum(abs(x[0]) > BOND_DEV_FAIL for x in devs),
                    "n_dev_gt_fail_hot": sum(abs(x[0]) > BOND_DEV_FAIL_HOT for x in devs),
                    "worst": [{"atoms": [x[1], x[2]], "elements": st.elem[x[1]] + "-" + st.elem[x[2]],
                               "r0": x[3], "dev": x[0]} for x in devs[:5]]}
    # close contacts between atoms that are not 1-2 or 1-3 neighbors
    grid = Grid(st, st.pos, CONTACT_SCAN)
    close, rmin = [], None
    for i in st.atoms:
        excl = set(st.nb[i])
        for j in st.nb[i]:
            excl.update(st.nb[j])
        for j in grid.near(st.pos[i]):
            if j <= i or j in excl:
                continue
            r = norm(st.d(i, j))
            if r < CONTACT_SCAN:
                if rmin is None or r < rmin:
                    rmin = r
                if r < CONTACT_FAIL:
                    close.append((r, i, j))
    close.sort()
    out["contacts"] = {"min_distance": rmin, "scan": CONTACT_SCAN, "n_below_fail": len(close),
                       "closest": [{"atoms": [i, j], "elements": st.elem[i] + "..." + st.elem[j], "r": r}
                                   for r, i, j in close[:5]]}
    # carbons with three neighbors should be planar
    pyr = []
    for i in st.atoms:
        if st.elem[i] == "C" and len(st.nb[i]) == 3:
            v = [st.d(i, j) for j in st.nb[i]]
            n = cross(sub(v[1], v[0]), sub(v[2], v[0]))
            h = abs(dot(v[0], n)) / (norm(n) or 1.0)
            if h > SP2_PYRAMID:
                pyr.append((h, i))
    pyr.sort(reverse=True)
    out["sp2_carbons"] = {"n": sum(1 for i in st.atoms if st.elem[i] == "C" and len(st.nb[i]) == 3),
                          "n_pyramidal": len(pyr), "worst": [{"atom": i, "out_of_plane": h} for h, i in pyr[:5]]}
    return out


# ------------------------------------------------------------------------------ (d) ring spearing
def find_rings(st, max_size=MAX_RING):
    """Smallest ring through every ring bond, up to max_size atoms."""
    rings = {}
    for _, a, b in st.bonds:
        if len(st.nb[a]) < 2 or len(st.nb[b]) < 2:
            continue
        prev, q = {a: None}, deque([(a, 0)])
        found = False
        while q and not found:
            u, depth = q.popleft()
            if depth >= max_size - 1:
                continue
            for v in st.nb[u]:
                if u == a and v == b:
                    continue
                if v in prev:
                    continue
                prev[v] = u
                if v == b:
                    found = True
                    break
                q.append((v, depth + 1))
        if found:
            path, u = [], b
            while u is not None:
                path.append(u)
                u = prev[u]
            key = frozenset(path)
            if key not in rings:
                rings[key] = path
    return list(rings.values())


def _seg_tri(p0, p1, t0, t1, t2):
    """True when segment p0-p1 crosses triangle t0 t1 t2."""
    e1, e2, dr = sub(t1, t0), sub(t2, t0), sub(p1, p0)
    h = cross(dr, e2)
    a = dot(e1, h)
    if abs(a) < 1e-12:
        return False
    f = 1.0 / a
    s = sub(p0, t0)
    u = f * dot(s, h)
    if u < 0.0 or u > 1.0:
        return False
    qv = cross(s, e1)
    v = f * dot(dr, qv)
    if v < 0.0 or u + v > 1.0:
        return False
    t = f * dot(e2, qv)
    return 0.0 <= t <= 1.0


def ring_spearing(st):
    rings = find_rings(st)
    mol_of = {i: m for m, comp in enumerate(st.molecules) for i in comp}
    mids = {}
    for k, (_, a, b) in enumerate(st.bonds):
        d = st.d(a, b)
        mids[k] = [st.pos[a][x] + 0.5 * d[x] for x in range(3)]
    reach = 0.5 * MAX_RING * 1.6 / math.pi + 1.2      # largest ring radius plus half a bond
    grid = Grid(st, mids, reach) if mids else None
    spears = []
    for ring in rings:
        rs = set(ring)
        # ring atoms relative to the first one, then to the centroid
        rel = [[0.0, 0.0, 0.0]]
        for i in range(1, len(ring)):
            rel.append(add(rel[-1], st.d(ring[i - 1], ring[i])))
        c = [sum(p[k] for p in rel) / len(rel) for k in range(3)]
        rel = [sub(p, c) for p in rel]
        radius = max(norm(p) for p in rel)
        origin = add(list(st.pos[ring[0]]), c)                # centroid in file coordinates
        for k in set(grid.near(origin)):
            _, a, b = st.bonds[k]
            if a in rs or b in rs:
                continue
            pa = st.dp(origin, st.pos[a])
            dab = st.d(a, b)
            pb = add(pa, dab)
            if norm([pa[x] + 0.5 * dab[x] for x in range(3)]) > radius + 0.5 * norm(dab):
                continue
            n = len(rel)
            if any(_seg_tri(pa, pb, [0.0, 0.0, 0.0], rel[i], rel[(i + 1) % n]) for i in range(n)):
                spears.append({"ring": ring, "ring_size": len(ring),
                               "ring_kind": "planar (all ring atoms 3-coordinate)" if all(
                                   len(st.nb[i]) <= 3 for i in ring) else "aliphatic",
                               "bond": [a, b], "bond_elements": st.elem[a] + "-" + st.elem[b],
                               "same_molecule": mol_of[a] == mol_of[ring[0]]})
    return {"n_rings": len(rings), "ring_sizes": dict(Counter(len(r) for r in rings)),
            "n_speared": len(spears), "speared": spears}


# ------------------------------------------------------------------------------ target chain
class Target:
    """The chain a repeat-unit SMILES describes, and the stereo elements of the repeat unit."""

    def __init__(self, smiles):
        if Chem is None:
            raise RuntimeError("RDKit is not available")
        ru = Chem.MolFromSmiles(smiles)
        if ru is None:
            raise ValueError(f"RDKit cannot read SMILES {smiles!r}")
        dummies = [a.GetIdx() for a in ru.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummies) != 2:
            raise ValueError(f"repeat unit needs exactly two '*' ends, found {len(dummies)}: {smiles}")
        for k, i in enumerate(dummies):
            a = ru.GetAtomWithIdx(i)
            if a.GetDegree() != 1 or a.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
                raise ValueError(f"each '*' must hang on one single bond: {smiles}")
            a.SetIsotope(k + 1)                      # make the two ends distinguishable
        m = Chem.AddHs(ru)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        self.smiles, self.m = smiles, m
        self.d1, self.d2 = dummies
        self.a1 = m.GetAtomWithIdx(self.d1).GetNeighbors()[0].GetIdx()   # atom bonded to the first '*'
        self.a2 = m.GetAtomWithIdx(self.d2).GetNeighbors()[0].GetIdx()
        self.ru_atoms = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 0]
        self.slot = {i: k for k, i in enumerate(self.ru_atoms)}
        self.nat = len(self.ru_atoms)
        self.path = [self.a1] if self.a1 == self.a2 else list(Chem.GetShortestPath(m, self.a1, self.a2))
        mk = Chem.Mol(m)
        Chem.Kekulize(mk, clearAromaticFlags=True)
        self.kek = mk
        self._stereo()

    def _nbrs(self, i):
        a = self.m.GetAtomWithIdx(i)
        return [b.GetOtherAtomIdx(i) for b in a.GetBonds()]

    def _stereo(self):
        m = self.m
        info = Chem.FindPotentialStereo(m, cleanIt=False, flagPossible=True)
        self.bonds, self.centers = [], []
        NOATOM = 4294967295
        for s in info:
            if s.type == Chem.StereoType.Bond_Double:
                b = m.GetBondWithIdx(s.centeredOn)
                a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                ctrl = [x for x in s.controllingAtoms if x != NOATOM]
                ca = [x for x in ctrl if x in self._nbrs(a) and x != c]
                cc = [x for x in ctrl if x in self._nbrs(c) and x != a]
                rel = None
                if s.specified == Chem.StereoSpecified.Specified:
                    rel = {Chem.StereoDescriptor.Bond_Cis: "cis", Chem.StereoDescriptor.Bond_Trans: "trans"}.get(
                        s.descriptor)
                backbone = a in self.path and c in self.path
                ra, rc = self._bond_ref(a, c, backbone), self._bond_ref(c, a, backbone)
                if rel is not None:                 # RDKit's relation is for ca[0] and cc[0]
                    for mine, theirs in ((ra, ca[0]), (rc, cc[0])):
                        if mine != theirs:
                            rel = "trans" if rel == "cis" else "cis"
                self.bonds.append({"a": a, "b": c, "ref_a": ra, "ref_b": rc, "target": rel,
                                   "where": "backbone" if backbone else "side group",
                                   "atoms": m.GetAtomWithIdx(a).GetSymbol() + "=" + m.GetAtomWithIdx(c).GetSymbol()})
            elif s.type == Chem.StereoType.Atom_Tetrahedral:
                c = s.centeredOn
                nb = self._nbrs(c)
                if len(nb) != 4:
                    continue
                roles = sorted(nb)                  # fixed order of roles: SMILES position
                tag = m.GetAtomWithIdx(c).GetChiralTag()
                want = None
                if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW):
                    # RDKit: seen from the first neighbor, the other three run counterclockwise for
                    # CCW, which makes v1.(v2 x v3) positive for neighbors in bond order
                    want = (1 if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW else -1) * perm_parity(nb, roles)
                self.centers.append({"c": c, "roles": roles, "target": want,
                                     "where": "backbone" if c in self.path else "side group",
                                     "atom": m.GetAtomWithIdx(c).GetSymbol()})

    def _bond_ref(self, e, other, backbone):
        """Reference substituent on double-bond atom e: the chain neighbor on the backbone, else
        the heavy atom that comes first in the SMILES, else a hydrogen."""
        cand = [x for x in self._nbrs(e) if x != other]
        if backbone:
            for x in cand:
                if x in self.path or x in (self.d1, self.d2):
                    return x
        heavy = [x for x in cand if self.m.GetAtomWithIdx(x).GetAtomicNum() != 1]
        return min(heavy) if heavy else min(cand)

    # ---- the chain of n units
    def chain(self, n, cap):
        """Atoms and bonds of cap-(unit)n-cap. Returns a dict with element list, bond list with
        orders, and index helpers. cap is 'CH3' or 'H'."""
        elem, bonds, unit = [], [], []
        ncap = 4 if cap == "CH3" else 1

        def add_cap(u):
            i0 = len(elem)
            if cap == "CH3":
                elem.extend(["C", "H", "H", "H"])
                unit.extend([u] * 4)
                bonds.extend([(i0, i0 + k, 1) for k in (1, 2, 3)])
            else:
                elem.append("H")
                unit.append(u)
            return i0

        head = add_cap(-1)
        base = []
        for u in range(n):
            b0 = len(elem)
            base.append(b0)
            for i in self.ru_atoms:
                elem.append(self.m.GetAtomWithIdx(i).GetSymbol())
                unit.append(u)
            for b in self.kek.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in self.slot and j in self.slot:
                    bonds.append((b0 + self.slot[i], b0 + self.slot[j], int(b.GetBondTypeAsDouble())))
            prev = head if u == 0 else base[u - 1] + self.slot[self.a2]
            bonds.append((prev, b0 + self.slot[self.a1], 1))
        tail = add_cap(n)
        bonds.append((base[-1] + self.slot[self.a2], tail, 1))
        return {"n": n, "cap": cap, "ncap": ncap, "elem": elem, "bonds": bonds, "unit": unit, "base": base,
                "head": head, "tail": tail}

    def resolve(self, ch, u, i):
        """Chain index of repeat-unit atom i as seen from unit u ('*' ends resolve to the neighbor unit)."""
        if i == self.d1:
            return ch["head"] if u == 0 else ch["base"][u - 1] + self.slot[self.a2]
        if i == self.d2:
            return ch["tail"] if u == ch["n"] - 1 else ch["base"][u + 1] + self.slot[self.a1]
        return ch["base"][u] + self.slot[i]


def flat_mol(elems, bonds):
    """RDKit molecule with single bonds only, for graph matching."""
    rw = Chem.RWMol()
    for e in elems:
        a = Chem.Atom(e)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j in bonds:
        rw.AddBond(i, j, Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return m


def real_mol(ch):
    """RDKit molecule of the target chain with bond orders (for functional-group patterns)."""
    rw = Chem.RWMol()
    for e in ch["elem"]:
        a = Chem.Atom(e)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    order = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for i, j, o in ch["bonds"]:
        rw.AddBond(i, j, order[o])
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


def match_molecule(st, atoms, ch, flat_t, rank_t):
    """Map target chain index -> atom id for one molecule, or (None, reason)."""
    if len(atoms) != len(ch["elem"]):
        return None, f"{len(atoms)} atoms, target chain has {len(ch['elem'])}"
    if Counter(st.elem[i] for i in atoms) != Counter(ch["elem"]):
        return None, "composition differs from the target chain"
    loc = {i: k for k, i in enumerate(atoms)}
    bonds = [(loc[i], loc[j]) for i in atoms for j in st.nb[i] if i < j]
    if len(bonds) != len(ch["bonds"]):
        return None, f"{len(bonds)} bonds, target chain has {len(ch['bonds'])}"
    fm = flat_mol([st.elem[i] for i in atoms], bonds)
    rank_m = list(Chem.CanonicalRankAtoms(fm, breakTies=True))
    order_t = sorted(range(len(rank_t)), key=lambda i: rank_t[i])
    order_m = sorted(range(len(rank_m)), key=lambda i: rank_m[i])
    mp = dict(zip(order_t, order_m))

    def good(mp):
        if any(ch["elem"][t] != st.elem[atoms[k]] for t, k in mp.items()):
            return False
        bs = set(bonds) | {(j, i) for i, j in bonds}
        return all((mp[i], mp[j]) in bs for i, j, _ in ch["bonds"])

    if not good(mp):                                 # canonical ranks failed: explicit search
        hit = fm.GetSubstructMatch(flat_t)
        if not hit:
            return None, "connectivity differs from the target chain (not head-to-tail cap-(unit)n-cap)"
        mp = dict(enumerate(hit))
        if not good(mp):
            return None, "connectivity differs from the target chain"
    return {t: atoms[k] for t, k in mp.items()}, ""


# ------------------------------------------------------------------------------ measurements on mapped chains
def measure(st, tg, ch, maps, cls):
    """Double bonds, stereocenters and acyl torsions of every mapped chain."""
    n = ch["n"]
    out = {"double_bonds": [], "stereocenters": [], "acyl": []}
    for k, e in enumerate(tg.bonds):
        inst = []
        for c, mp in enumerate(maps):
            for u in range(n):
                a, b = tg.resolve(ch, u, e["a"]), tg.resolve(ch, u, e["b"])
                ra, rb = tg.resolve(ch, u, e["ref_a"]), tg.resolve(ch, u, e["ref_b"])
                if not _stereogenic_end(tg, ch, cls, u, e["a"], e["b"]) or \
                        not _stereogenic_end(tg, ch, cls, u, e["b"], e["a"]):
                    continue
                A, B, RA, RB = mp[a], mp[b], mp[ra], mp[rb]
                phi = dihedral_deg(st.d(RA, A), st.d(A, B), st.d(B, RB))
                inst.append({"chain": c, "unit": u, "atoms": [A, B], "torsion": [RA, A, B, RB], "angle": phi,
                             "state": "cis" if abs(phi) < 90 else "trans",
                             "twisted": 45 < abs(phi) < 135})
        out["double_bonds"].append({"index": k, "where": e["where"], "atoms": e["atoms"], "target": e["target"],
                                    "instances": inst})
    for k, e in enumerate(tg.centers):
        inst = []
        for c, mp in enumerate(maps):
            for u in range(n):
                cen = tg.resolve(ch, u, e["c"])
                nbs = [tg.resolve(ch, u, r) for r in e["roles"]]
                if len({cls[x] for x in nbs}) < 4:      # two equivalent substituents (chain end)
                    continue
                v = [st.d(mp[cen], mp[x]) for x in nbs]
                vol = neighbor_volume(*v)
                inst.append({"chain": c, "unit": u, "atom": mp[cen], "volume": vol,
                             "sign": 1 if vol < 0 else -1,      # ideal: volume = -4 v1.(v2 x v3)
                             "flat": abs(vol) < FLAT_VOLUME})
        out["stereocenters"].append({"index": k, "where": e["where"], "atom": e["atom"], "target": e["target"],
                                     "instances": inst})
    return out


def _stereogenic_end(tg, ch, cls, u, e, other):
    """False when the two substituents on double-bond atom e are equivalent in the finite chain."""
    cand = [tg.resolve(ch, u, x) for x in tg._nbrs(e) if x != other]
    return len(cand) < 2 or cls[cand[0]] != cls[cand[1]]


ACYL_KIND = {(0, 0): "ketone", (1, 0): "amide", (0, 1): "ester", (0, 2): "carbonate", (1, 1): "carbamate",
             (2, 0): "urea"}


def acyl_sites(ch):
    """O=C-X-R sites (X = N or O) of a target chain: a list of (label, O, C, X, R, target, (normal,
    other)) in chain indices. Sites in rings smaller than eight atoms carry None for the atoms.
    Raises when the chain cannot be sanitized."""
    m = real_mol(ch)
    ri = m.GetRingInfo()
    sites = []
    for c in m.GetAtoms():
        if c.GetSymbol() != "C" or c.GetDegree() != 3:
            continue
        oxo = [b.GetOtherAtom(c) for b in c.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
               and b.GetOtherAtom(c).GetSymbol() == "O" and b.GetOtherAtom(c).GetDegree() == 1]
        if not oxo:
            continue
        xs = [b.GetOtherAtom(c) for b in c.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE
              and b.GetOtherAtom(c).GetSymbol() in ("N", "O")]
        kind = ACYL_KIND.get((sum(x.GetSymbol() == "N" for x in xs), sum(x.GetSymbol() == "O" for x in xs)), "acyl")
        # a C=O bonded to the methyl end of the chain is a different group from the one in the polymer
        at_end = any(ch["unit"][y.GetIdx()] in (-1, ch["n"]) for y in c.GetNeighbors())
        for x in xs:
            bond = m.GetBondBetweenAtoms(c.GetIdx(), x.GetIdx())
            in_ring = bond.IsInRing() and min(len(r) for r in ri.BondRings() if bond.GetIdx() in r) < 8
            subs = [y for y in x.GetNeighbors() if y.GetIdx() != c.GetIdx()]
            heavy = [y for y in subs if y.GetSymbol() != "H"]
            if x.GetSymbol() == "N":
                label = {0: "primary amide N", 1: "secondary amide", 2: "tertiary amide"}[len(heavy)] \
                    if kind == "amide" else f"{kind} N"
                if len(heavy) == 2 or not heavy:
                    label_target = None
                else:
                    label_target = "trans"
                normal, other = "trans", "cis"
            else:
                label = kind if kind != "amide" else "ester"
                label_target, normal, other = "Z", "Z", "E"
                if not heavy and subs:                # acid O-H
                    heavy, label = subs, "carboxylic acid"
            if at_end:
                label += " (chain end)"
            if in_ring:
                sites.append((label + " (in a ring, not measured)", None, None, None, None, None, None))
                continue
            for r in heavy:
                sites.append((label, oxo[0].GetIdx(), c.GetIdx(), x.GetIdx(), r.GetIdx(), label_target,
                              (normal, other)))
    return sites


def acyl_torsions(st, ch, maps):
    """O=C-X-R dihedrals for X = N or O outside small rings, on every mapped chain."""
    try:
        sites = acyl_sites(ch)
    except Exception as exc:                          # unusual valence: skip this part, say so
        return {"error": f"target chain could not be sanitized: {exc}", "groups": []}
    groups = defaultdict(lambda: {"target": None, "instances": [], "n_ring_skipped": 0})
    for label, o, c, x, r, tgt, names in sites:
        g = groups[label]
        if o is None:
            g["n_ring_skipped"] += len(maps)
            continue
        g["target"] = tgt
        for k, mp in enumerate(maps):
            O, C, X, R = mp[o], mp[c], mp[x], mp[r]
            phi = dihedral_deg(st.d(O, C), st.d(C, X), st.d(X, R))
            g["instances"].append({"chain": k, "unit": ch["unit"][c], "atoms": [O, C, X, R], "angle": phi,
                                   "state": names[0] if abs(phi) < 90 else names[1],
                                   "twisted": 45 < abs(phi) < 135})
    return {"groups": [dict(label=k, **v) for k, v in groups.items()]}


# ------------------------------------------------------------------------------ summaries
def summarize_bonds(meas):
    out = []
    for e in meas["double_bonds"]:
        st_ = Counter(i["state"] for i in e["instances"])
        n = len(e["instances"])
        rec = {"index": e["index"], "where": e["where"], "atoms": e["atoms"], "target": e["target"], "n": n,
               "n_cis": st_["cis"], "n_trans": st_["trans"], "n_twisted": sum(i["twisted"] for i in e["instances"]),
               "fraction_cis": st_["cis"] / n if n else None,
               "n_wrong": None if e["target"] is None else n - st_[e["target"]]}
        per = defaultdict(Counter)
        for i in e["instances"]:
            per[i["chain"]][i["state"]] += 1
        rec["cis_by_chain"] = [per[c]["cis"] for c in sorted(per)]
        out.append(rec)
    return out


def summarize_centers(meas, tacticity):
    out = []
    for e in meas["stereocenters"]:
        seq = defaultdict(dict)
        for i in e["instances"]:
            seq[i["chain"]][i["unit"]] = i["sign"]
        n = len(e["instances"])
        rec = {"index": e["index"], "where": e["where"], "atom": e["atom"],
               "target": {None: None, 1: "+", -1: "-"}[e["target"]], "n": n,
               "n_plus": sum(i["sign"] > 0 for i in e["instances"]),
               "n_minus": sum(i["sign"] < 0 for i in e["instances"]),
               "n_flat": sum(i["flat"] for i in e["instances"]),
               "n_wrong": None if e["target"] is None else sum(i["sign"] != e["target"] for i in e["instances"])}
        chains = []
        distinct = {}
        for c in sorted(seq):
            s = seq[c]
            dy = [(s[u] == s[u + 1]) for u in sorted(s) if u + 1 in s]
            tr = Counter()
            for u in sorted(s):
                if u + 1 in s and u + 2 in s:
                    a, b = s[u] == s[u + 1], s[u + 1] == s[u + 2]
                    tr["mm" if a and b else "rr" if not a and not b else "mr"] += 1
            chains.append({"chain": c, "n_dyads": len(dy), "n_meso": sum(dy), "triads": dict(tr),
                           "sequence": "".join("+" if s[u] > 0 else "-" for u in sorted(s))})
            distinct.setdefault(chains[-1]["sequence"], chains[-1])
        nd = sum(c["n_dyads"] for c in distinct.values())
        nm = sum(c["n_meso"] for c in distinct.values())
        tri = Counter()
        for c in distinct.values():
            tri.update(c["triads"])
        rec.update({"n_chains": len(chains), "n_distinct_chains": len(distinct), "n_dyads": nd, "n_meso": nm,
                    "meso_fraction": nm / nd if nd else None, "meso_ci95": wilson(nm, nd),
                    "triads": dict(tri), "chains": chains})
        # tacticity verdict for centers the SMILES leaves open
        rec["tacticity_target"] = None
        rec["tacticity_ok"] = None
        if e["target"] is None and nd:
            rec["tacticity_target"] = tacticity
            f = nm / nd
            if tacticity == "atactic":
                rec["p_value"] = binom_p(nm, nd, 0.5)
                rec["tacticity_ok"] = rec["p_value"] >= TACTICITY_P
            elif tacticity == "isotactic":
                rec["tacticity_ok"] = f >= TACTIC_PURE
            elif tacticity == "syndiotactic":
                rec["tacticity_ok"] = f <= 1 - TACTIC_PURE
            elif tacticity != "any":
                rec["p_value"] = binom_p(nm, nd, float(tacticity))
                rec["tacticity_ok"] = rec["p_value"] >= TACTICITY_P
        out.append(rec)
    return out


def summarize_acyl(acyl):
    out = []
    for g in acyl.get("groups", []):
        st_ = Counter(i["state"] for i in g["instances"])
        n = len(g["instances"])
        rec = {"group": g["label"], "target": g["target"], "n": n, "states": dict(st_),
               "n_twisted": sum(i["twisted"] for i in g["instances"]), "n_ring_skipped": g["n_ring_skipped"]}
        if g["target"] is not None and n:
            rec["n_abnormal"] = n - st_[g["target"]]
            rec["fraction_abnormal"] = rec["n_abnormal"] / n
        out.append(rec)
    return out


# ------------------------------------------------------------------------------ the check
def analyze(smiles, st, tacticity="atactic", cap="auto", maps_from=None):
    """Parts (a) to (c) for one structure. Returns (report dict, internals for comparisons)."""
    rep, keep = {}, {}
    tg = Target(smiles)
    sizes = Counter(len(m) for m in st.molecules)
    caps = ["CH3", "H"] if cap == "auto" else [cap]
    ch, problems = None, []
    for cp in caps:
        ncap = 4 if cp == "CH3" else 1
        ns = {(s - 2 * ncap) / tg.nat for s in sizes}
        if all(x >= 1 and abs(x - round(x)) < 1e-9 for x in ns) and len(ns) == 1:
            cand = tg.chain(int(round(ns.pop())), cp)
            if Counter(cand["elem"]) == Counter(st.elem[i] for i in st.molecules[0]):
                ch = cand
                break
        problems.append(f"cap {cp}: molecule sizes {dict(sizes)} do not give one whole number of {tg.nat}-atom units")
    topo = {"n_molecules": len(st.molecules), "molecule_sizes": {str(k): v for k, v in sizes.items()},
            "repeat_unit_atoms": tg.nat, "ok": False}
    rep["topology"] = topo
    if ch is None:
        topo["problem"] = "; ".join(problems) or "composition differs from cap-(unit)n-cap"
        return rep, keep
    topo.update({"n_units": ch["n"], "cap": ch["cap"]})
    flat_t = flat_mol(ch["elem"], [(i, j) for i, j, _ in ch["bonds"]])
    rank_t = list(Chem.CanonicalRankAtoms(flat_t, breakTies=True))
    cls = list(Chem.CanonicalRankAtoms(flat_t, breakTies=False))
    maps, bad = [], []
    for k, atoms in enumerate(st.molecules):
        if maps_from is not None:
            mp = maps_from[k]
            ok = all(st.elem[mp[t]] == ch["elem"][t] for t in mp) and \
                all(mp[j] in st.nb[mp[i]] for i, j, _ in ch["bonds"])
            if ok:
                maps.append(mp)
                continue
        mp, why = match_molecule(st, atoms, ch, flat_t, rank_t)
        if mp is None:
            bad.append(f"molecule {k + 1}: {why}")
        else:
            maps.append(mp)
    if bad:
        topo["problem"] = "; ".join(bad[:5])
        return rep, keep
    topo["ok"] = True
    meas = measure(st, tg, ch, maps, cls)
    acyl = acyl_torsions(st, ch, maps)
    rep["double_bonds"] = summarize_bonds(meas)
    rep["stereocenters"] = summarize_centers(meas, tacticity)
    rep["acyl_torsions"] = summarize_acyl(acyl)
    if "error" in acyl:
        rep["acyl_error"] = acyl["error"]
    keep.update({"maps": maps, "meas": meas, "acyl": acyl, "target": tg, "chain": ch})
    return rep, keep


def compare(keep, keep_ref):
    """Elements whose state differs between two structures of the same system (same atom ids)."""
    out = {}
    def table(k, key, field):
        t = {}
        for e in k["meas"][key]:
            for i in e["instances"]:
                t[(e["index"], i["chain"], i["unit"])] = i[field]
        return t
    for name, key, field in (("double_bonds_changed", "double_bonds", "state"),
                             ("stereocenters_inverted", "stereocenters", "sign")):
        a, b = table(keep, key, field), table(keep_ref, key, field)
        common = set(a) & set(b)
        out[name] = {"n": len(common), "n_changed": sum(a[x] != b[x] for x in common)}
    def acyl_table(k):
        t = {}
        for g in k["acyl"].get("groups", []):
            for i in g["instances"]:
                t[(g["label"], tuple(i["atoms"]))] = i["state"]
        return t
    a, b = acyl_table(keep), acyl_table(keep_ref)
    per = defaultdict(lambda: [0, 0])
    for x in set(a) & set(b):
        per[x[0]][0] += 1
        per[x[0]][1] += a[x] != b[x]
    out["acyl_changed"] = {g: {"n": v[0], "n_changed": v[1]} for g, v in per.items()}
    return out


def acyl_limit(group):
    """Allowed fraction of the less stable form of an O=C-X-R group, or None when the group has no limit."""
    if "amide" in group:
        return AMIDE_CIS_MAX
    if group.startswith(("ester", "carboxylic acid")):
        return ESTER_E_MAX
    return CARBONATE_E_MAX


def verdict(rep, hot=False):
    """(failures, warnings) of a report. hot: the cell is at the anneal temperature, where the amide and
    ester populations are not those of the material; they are then reported and never fail the cell."""
    fails, warns = [], []
    topo = rep.get("topology")
    if topo is not None and not topo["ok"]:
        fails.append("topology: " + topo.get("problem", "does not match the target chain"))
    for e in rep.get("double_bonds", []):
        if e["n_wrong"]:
            fails.append(f"double bond {e['atoms']} ({e['where']}): {e['n_wrong']} of {e['n']} are not {e['target']}")
        if e["target"] is None and e["n"]:
            warns.append(f"double bond {e['atoms']} ({e['where']}) has no geometry in the SMILES: "
                         f"{e['n_cis']} cis, {e['n_trans']} trans")
        if e["n_twisted"]:
            warns.append(f"double bond {e['atoms']}: {e['n_twisted']} twisted by more than 45 degrees")
    for e in rep.get("stereocenters", []):
        if e["n_wrong"]:
            fails.append(f"stereocenter {e['atom']} ({e['where']}): {e['n_wrong']} of {e['n']} have the wrong configuration")
        if e["tacticity_ok"] is False:
            fails.append(f"tacticity of {e['atom']} ({e['where']}): meso fraction {e['meso_fraction']:.2f} "
                         f"({e['n_meso']} of {e['n_dyads']} dyads) is not {e['tacticity_target']}")
        if e["n_flat"]:
            warns.append(f"stereocenter {e['atom']}: {e['n_flat']} flattened")
    for g in rep.get("acyl_torsions", []):
        if g.get("n_abnormal"):
            lim = acyl_limit(g["group"])
            msg = f"{g['group']}: {g['n_abnormal']} of {g['n']} not {g['target']} ({100 * g['fraction_abnormal']:.1f}%)"
            end = "(chain end)" in g["group"]          # one group per chain: reported, never a failure
            over = lim is not None and g["fraction_abnormal"] > lim and not end
            if over and hot:
                msg += f", above the {100 * lim:g}% limit for a cell at room temperature (hot cell: reported only)"
            (fails if over and not hot else warns).append(msg)
    sp = rep.get("ring_spearing", {})
    if sp.get("n_speared"):
        fails.append(f"ring spearing: {sp['n_speared']} bond(s) pass through a ring")
    sa = rep.get("sanity", {})
    if sa:
        if abs(sa["net_charge"]) > CHARGE_TOL:
            fails.append(f"net charge {sa['net_charge']:+.4f} e")
        n_far = sa["bonds"]["n_dev_gt_fail"]
        n_far_hot = sa["bonds"].get("n_dev_gt_fail_hot", n_far)
        if hot and n_far_hot:
            fails.append(f"{n_far_hot} bond(s) more than {BOND_DEV_FAIL_HOT} A from the force-field length")
        elif hot and n_far:
            warns.append(f"{n_far} bond(s) more than {BOND_DEV_FAIL} A from the force-field length "
                         f"(hot cell: fails above {BOND_DEV_FAIL_HOT} A)")
        elif n_far:
            fails.append(f"{n_far} bond(s) more than {BOND_DEV_FAIL} A from the force-field length")
        elif sa["bonds"]["n_dev_gt_warn"]:
            warns.append(f"{sa['bonds']['n_dev_gt_warn']} bond(s) more than {BOND_DEV_WARN} A from the force-field length")
        if sa["contacts"]["n_below_fail"]:
            fails.append(f"{sa['contacts']['n_below_fail']} close contact(s) below {CONTACT_FAIL} A")
        if sa["sp2_carbons"]["n_pyramidal"]:
            warns.append(f"{sa['sp2_carbons']['n_pyramidal']} pyramidal sp2 carbon(s)")
    return fails, warns


def restraint_terms(keep, kinds=None):
    """Dihedrals that hold the elements with a high barrier in the form the SMILES gives them:
    a list of (kind, (i, j, k, l), phi) with atom ids of the data file and phi the dihedral angle to
    hold (cis = 0, trans = 180; write_restraints turns it into LAMMPS terms). Double bonds with a cis or
    trans mark, secondary amides (trans) and esters (Z) by default. Carbonates, carbamates and
    ureas are left free: both forms of them are populated at room temperature."""
    kinds = RESTRAIN_KINDS if kinds is None else kinds
    out = []
    if "double bond" in kinds:
        for e in keep.get("meas", {}).get("double_bonds", []):
            if e["target"] is None:
                continue
            for i in e["instances"]:
                out.append(("double bond", tuple(i["torsion"]), 0.0 if e["target"] == "cis" else 180.0))
    for g in keep.get("acyl", {}).get("groups", []):
        base = g["label"].replace(" (chain end)", "")
        if g["target"] is None or base not in kinds:
            continue
        for i in g["instances"]:
            out.append((base, tuple(i["atoms"]), 0.0))      # O=C-X-R near 0 degrees: trans amide, Z ester
    return out


# The restraints are ordinary dihedral terms of the topology (dihedral_style fourier), added by LAMMPS at the
# start of eq1 with create_bonds and removed with delete_bonds before the 300 K hold. One term is
# E = K[1 + cos(phi - d)]; with the LAMMPS convention (cis = 0, trans = 180) its minimum is at d - 180, so
# d = (angle to hold) + 180: d = 180 holds cis, d = 0 holds trans (measured with four atoms, see
# docs/verification/structure_control.md, and tested again at the start of every eq1 by the check file).
# They were first written as "fix restrain dihedral". In the LAMMPS of the container (22 Jul 2025 Update 4)
# that fix drops the force on every atom that is a ghost atom of the processor owning the second atom, so on
# more than one processor its forces do not sum to zero and it heats the chains (section 5.5 of the record).
# Dihedral terms of the topology are computed by the dihedral style, whose forces are complete in parallel.
RESTRAIN_SHIFT = 180.0
RESTRAIN_EXTRA_TYPES = 2       # one dihedral type that holds 0 degrees, one that holds 180
RESTRAIN_EXTRA_PER_ATOM = 6    # room LAMMPS needs per atom for the added dihedrals (read_data extra/dihedral/per/atom)


def dihedral_types_of(data):
    """Number of dihedral types in the header of a LAMMPS data file (0 when the line is missing)."""
    with open(data) as fh:
        for n, raw in enumerate(fh):
            s = raw.split("#")[0].strip()
            if s.endswith("dihedral types"):
                return int(s.split()[0])
            if n > 60 or (s and s.split()[0] in ("Masses", "Atoms")):
                break
    return 0


def write_restraints(terms, path, k=None, n_dihedral_types=None):
    """LAMMPS include files that hold the terms as dihedral terms of the topology; comments only when
    there are none. terms: (kind, atoms, phi) with phi the dihedral angle to hold (cis = 0, trans = 180).
    Energy of one term: K[1 - cos(angle - phi)], zero in the target form and 2K in the opposite one.
    n_dihedral_types: dihedral types of the cell the terms belong to; with it, every file first checks
    that LAMMPS has exactly these types plus the two restraint types.

      <path>         included once, at the start of eq1, right after read_data (which needs
                     "extra/dihedral/types 2 extra/dihedral/per/atom 6"): the two restraint types and one
                     create_bonds line per term. Restart and data files written later carry the terms.
      <path>.check   included right after <path>: evaluates the restraint energy of the built cell and
                     stops LAMMPS when it is above K per dihedral (on average). In the built cell every
                     restrained dihedral is in its target form, so the energy is near zero; an energy
                     near 2K per dihedral means the terms would drive the structure into the opposite
                     form (wrong angle convention, or a file that belongs to another cell).
      <path>.guard   included at the start of every later chunk that runs with the restraints: stops
                     LAMMPS when the restart or data file does not have the restraint types.
      <path>.remove  included at the start of the 300 K hold of eq2: removes the terms."""
    k = RESTRAIN_K if k is None else k
    by = Counter(t[0] for t in terms)
    path = str(path)
    head = ["# Written by 3.Analysis/check_structure.py. Dihedral terms that hold double bonds, amides and esters",
            "# in the form given by the SMILES while the cell is hot (dihedral_style fourier; added to the topology).",
            f"# {len(terms)} dihedrals ({', '.join(f'{v} {n}' for n, v in sorted(by.items())) or 'none'}); "
            f"K = {k:g} kcal/mol"]
    nt = None if n_dihedral_types is None else int(n_dihedral_types) + RESTRAIN_EXTRA_TYPES
    types = ["variable structT0 equal extract_setting(ndihedraltypes)-1",
             "variable structT1 equal extract_setting(ndihedraltypes)"]
    guard = []
    if nt is not None:
        guard = [f'if "$(extract_setting(ndihedraltypes)) != {nt}" then &',
                 f'  "print \'ERROR: structure restraints: LAMMPS has $(extract_setting(ndihedraltypes)) dihedral '
                 f'types, expected {nt} (the {nt - RESTRAIN_EXTRA_TYPES} of the cell and {RESTRAIN_EXTRA_TYPES} '
                 f'restraint types); this file does not belong to the structure that was read\'" &',
                 '  "quit 1"']
    coeff = [f"dihedral_coeff ${{structT0}} 1 {k:g} 1 {RESTRAIN_SHIFT:g}    # holds 0 degrees (cis, Z, trans amide)",
             f"dihedral_coeff ${{structT1}} 1 {k:g} 1 {(180.0 + RESTRAIN_SHIFT) % 360.0:g}      # holds 180 degrees (trans)"]
    lines = list(head)
    if terms:
        lines += guard + types + coeff
        for _kind, (a, b, c, d), phi in terms:
            if abs(phi) > 1e-6 and abs(phi - 180.0) > 1e-6:
                raise ValueError(f"restraint angle {phi}: only 0 and 180 degrees are supported")
            t = "${structT0}" if abs(phi) < 1e-6 else "${structT1}"
            lines.append(f"create_bonds single/dihedral {t} {a} {b} {c} {d} special no")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    emax = k * len(terms)
    chk = ["# Written by 3.Analysis/check_structure.py with the restraint file. Included once, at the start of eq1,",
           "# right after the restraints: the built cell must be in the form the restraints hold."]
    if terms:
        zero = [c.split("#")[0].rstrip().replace(f" 1 {k:g} 1 ", " 1 0.0 1 ") for c in coeff]
        chk += guard + types + zero + ["run 0", "variable structE0 equal $(edihed)"] \
            + [c.split("#")[0].rstrip() for c in coeff] + ["run 0", "variable structE equal $(edihed)-${structE0}",
               f'print "[STRUCT] restraint energy of the built cell: ${{structE}} kcal/mol for {len(terms)} dihedrals '
               f'(stop above {emax:g})"',
               f'if "${{structE}} > {emax:g}" then &',
               f'  "print \'ERROR: the structure restraints do not fit the built cell (energy ${{structE}} kcal/mol, '
               f'limit {emax:g}): they would turn the restrained groups into the opposite form\'" &',
               '  "quit 1"']
    with open(path + ".check", "w") as fh:
        fh.write("\n".join(chk) + "\n")
    grd = ["# Written by 3.Analysis/check_structure.py with the restraint file. Included at the start of every chunk",
           "# after the first that runs with the restraints: the structure read must carry the restraint types."]
    rem = ["# Written by 3.Analysis/check_structure.py with the restraint file. Included at the start of the 300 K",
           "# hold of eq2: removes the restraint terms from the topology (their two types stay, unused)."]
    if terms:
        grd += guard + types + [c.split("#")[0].rstrip() for c in coeff]
        rem += guard + types + ["delete_bonds all dihedral ${structT0}*${structT1} remove"]
    with open(path + ".guard", "w") as fh:
        fh.write("\n".join(grd) + "\n")
    with open(path + ".remove", "w") as fh:
        fh.write("\n".join(rem) + "\n")
    return {"file": path, "check_file": path + ".check", "guard_file": path + ".guard", "remove_file": path + ".remove",
            "n": len(terms), "by_kind": dict(by), "k": k, "mechanism": "dihedral terms of the topology (fourier)",
            "coeff_shift": RESTRAIN_SHIFT, "n_dihedral_types_cell": n_dihedral_types,
            "energy_limit_built_cell": emax}


def check(smiles, data, reference=None, tacticity="atactic", cap="auto", periodic="auto", name="",
          restraints=None, hot=False):
    """Run the whole check on one data file. Returns the report (a JSON-ready dict).
    restraints: path of a LAMMPS include file to write (see write_restraints).
    hot: the cell is at the anneal temperature (see verdict)."""
    st = Structure(data, periodic)
    rep = {"schema": SCHEMA, "name": name, "data": str(data), "smiles": smiles or "",
           "rdkit": Chem is not None, "tacticity_rule": tacticity}
    rep["sanity"] = sanity(st)
    rep["ring_spearing"] = ring_spearing(st)
    keep = {}
    if smiles and Chem is not None:
        part, keep = analyze(smiles, st, tacticity, cap)
        rep.update(part)
    if reference and keep.get("maps"):
        st_ref = Structure(reference, periodic)
        part_ref, keep_ref = analyze(smiles, st_ref, tacticity, cap, maps_from=keep["maps"])
        if keep_ref.get("maps"):
            rep["reference"] = {"data": str(reference), "changes": compare(keep, keep_ref),
                                "ring_spearing_reference": ring_spearing(st_ref)["n_speared"]}
        else:
            rep["reference"] = {"data": str(reference), "problem": part_ref["topology"].get("problem", "")}
    fails, warns = verdict(rep, hot)
    rep["failures"], rep["warnings"], rep["hot"] = fails, warns, bool(hot)
    rep["status"] = "FAIL" if fails else ("PASS" if (smiles and Chem is not None) else "PARTIAL")
    if restraints:
        rep["restraints"] = write_restraints(restraint_terms(keep), restraints,
                                             n_dihedral_types=dihedral_types_of(data))
    return rep


# ------------------------------------------------------------------------------ text report
def text_report(rep):
    L = [f"Structure check  {rep['name']}  {rep['data']}", f"  SMILES   {rep['smiles'] or '(none given)'}"]
    sa = rep["sanity"]
    t = rep.get("topology")
    if t:
        if t["ok"]:
            L.append(f"  topology OK: {t['n_molecules']} chains x {t['n_units']} units, {t['cap']} ends, head to tail")
        else:
            L.append(f"  topology MISMATCH: {t.get('problem', '')}")
    elif not rep["rdkit"]:
        L.append("  topology, double bonds, stereocenters, acyl torsions: skipped (RDKit not available)")
    for e in rep.get("double_bonds", []):
        L.append(f"  (a) double bond {e['atoms']} {e['where']}: target {e['target'] or 'none'}; "
                 f"{e['n_cis']} cis, {e['n_trans']} trans of {e['n']}"
                 + (f"; {e['n_wrong']} wrong" if e["n_wrong"] is not None else "")
                 + (f"; {e['n_twisted']} twisted" if e["n_twisted"] else ""))
    if "double_bonds" in rep and not rep["double_bonds"]:
        L.append("  (a) no double bond with cis/trans geometry")
    for e in rep.get("stereocenters", []):
        s = f"  (b) stereocenter {e['atom']} {e['where']}: target {e['target'] or 'not in SMILES'}; " \
            f"{e['n_plus']} +, {e['n_minus']} - of {e['n']}"
        if e["n_wrong"] is not None:
            s += f"; {e['n_wrong']} wrong"
        if e["n_dyads"]:
            ci = e["meso_ci95"]
            s += f"; meso {e['n_meso']}/{e['n_dyads']} = {e['meso_fraction']:.2f} (95% {ci[0]:.2f}-{ci[1]:.2f}, " \
                 f"{e['n_distinct_chains']} distinct chain(s)); triads {e['triads']}"
            if e["tacticity_target"]:
                s += f"; {e['tacticity_target']}: {'consistent' if e['tacticity_ok'] else 'NOT consistent'}"
                if e.get("p_value") is not None:
                    s += f" (p = {e['p_value']:.2g})"
        L.append(s)
    if "stereocenters" in rep and not rep["stereocenters"]:
        L.append("  (b) no stereocenter in the repeat unit")
    for g in rep.get("acyl_torsions", []):
        s = f"  (c) {g['group']}: "
        s += f"{g['states']} of {g['n']}" if g["n"] else "none measured"
        if g.get("n_abnormal") is not None:
            s += f"; {g['n_abnormal']} not {g['target']} ({100 * g['fraction_abnormal']:.1f}%)"
        if g["n_ring_skipped"]:
            s += f"; {g['n_ring_skipped']} in rings"
        L.append(s)
    if "acyl_torsions" in rep and not rep["acyl_torsions"]:
        L.append("  (c) no amide or ester group")
    sp = rep["ring_spearing"]
    L.append(f"  (d) rings {sp['n_rings']} {sp['ring_sizes'] or ''}: {sp['n_speared']} speared")
    for x in sp["speared"][:5]:
        L.append(f"        {x['ring_size']}-ring {x['ring'][:3]}... by bond {x['bond']} {x['bond_elements']} "
                 f"({'same' if x['same_molecule'] else 'another'} molecule)")
    b, c = sa["bonds"], sa["contacts"]
    L.append(f"  (e) net charge {sa['net_charge']:+.4f} e; bonds: max |r - r0| "
             + (f"{b['max_abs_dev']:.3f} A" if b["max_abs_dev"] is not None else "n/a")
             + f", {b['n_dev_gt_warn']} above {BOND_DEV_WARN}; closest contact "
             + (f"{c['min_distance']:.2f} A" if c["min_distance"] is not None else f"> {c['scan']} A")
             + f"; pyramidal sp2 C {sa['sp2_carbons']['n_pyramidal']} of {sa['sp2_carbons']['n']}")
    if "reference" in rep:
        r = rep["reference"]
        if "changes" in r:
            ch = r["changes"]
            L.append(f"  vs {r['data']}: double bonds changed {ch['double_bonds_changed']['n_changed']}/"
                     f"{ch['double_bonds_changed']['n']}, stereocenters inverted "
                     f"{ch['stereocenters_inverted']['n_changed']}/{ch['stereocenters_inverted']['n']}, acyl "
                     + (", ".join(f"{g} {v['n_changed']}/{v['n']}" for g, v in ch["acyl_changed"].items()) or "none")
                     + f"; speared rings in reference {r['ring_spearing_reference']}")
        else:
            L.append(f"  vs {r['data']}: not comparable ({r.get('problem', '')})")
    for w in rep["warnings"]:
        L.append(f"  note: {w}")
    for f in rep["failures"]:
        L.append(f"  FAIL: {f}")
    L.append(f"  STATUS {rep['status']}")
    return "\n".join(L)


def main(argv=None):
    global AMIDE_CIS_MAX, ESTER_E_MAX, CARBONATE_E_MAX, TACTICITY_P, RESTRAIN_K
    ap = argparse.ArgumentParser(description="Check a built or equilibrated polymer cell against its SMILES.")
    ap.add_argument("--smiles", default="", help="repeat unit with two '*' ends")
    ap.add_argument("--data", required=True, help="LAMMPS data file (atom_style full)")
    ap.add_argument("--reference", default="", help="earlier structure of the same system; changes are counted")
    ap.add_argument("--name", default="")
    ap.add_argument("--tacticity", default="atactic",
                    help="target for stereocenters the SMILES leaves open: atactic (default), isotactic, "
                         "syndiotactic, any, or a meso fraction between 0 and 1")
    ap.add_argument("--cap", default="auto", choices=["auto", "CH3", "H"])
    ap.add_argument("--periodic", default="auto", choices=["auto", "yes", "no"])
    ap.add_argument("--amide-cis-max", type=float, default=AMIDE_CIS_MAX)
    ap.add_argument("--ester-e-max", type=float, default=ESTER_E_MAX)
    ap.add_argument("--carbonate-e-max", type=float, default=CARBONATE_E_MAX,
                    help="allowed fraction of E carbonates, carbamates and ureas (default: no limit, reported only)")
    ap.add_argument("--hot", action="store_true", help="the cell is at the anneal temperature: amide and ester "
                    "populations are reported and do not fail it")
    ap.add_argument("--tacticity-p", type=float, default=TACTICITY_P)
    ap.add_argument("--json", default="", help="write the full report here")
    ap.add_argument("--restraints", default="", help="write a LAMMPS include file with dihedral restraints that "
                    "hold double bonds, secondary amides and esters in their target form")
    ap.add_argument("--restrain-k", type=float, default=RESTRAIN_K, help="restraint constant, kcal/mol")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    AMIDE_CIS_MAX, ESTER_E_MAX, TACTICITY_P = a.amide_cis_max, a.ester_e_max, a.tacticity_p
    CARBONATE_E_MAX = a.carbonate_e_max
    RESTRAIN_K = a.restrain_k
    rep = check(a.smiles, a.data, a.reference or None, a.tacticity, a.cap, a.periodic, a.name,
                restraints=a.restraints or None, hot=a.hot)
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(rep, fh, indent=1)
            fh.write("\n")
    if not a.quiet:
        print(text_report(rep))
    return 1 if rep["status"] == "FAIL" else 0


if __name__ == "__main__":
    sys.exit(main())
