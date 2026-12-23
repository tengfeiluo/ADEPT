#!/usr/bin/env python3
"""Tests of 1.AmorphousGeneration/apg_stereo.py without pysimm or LAMMPS. Needs RDKit and numpy.
Run:  python tests/test_apg_stereo.py     (a few minutes)

The chain growth of the builder is imitated: the module's own placement rule is called unit by unit
exactly as pysimm's random_walk calls it, with stand-in particles. In place of the LAMMPS relaxation
every new unit is shaken a little and, in some tests, its chain-linking atom is turned inside out,
which is what the relaxation does to a carbon with three neighbors. The finished chain gets its CH3
ends from the module, is written as a LAMMPS data file, and is judged by 3.Analysis/check_structure.py,
which shares no placement code with the module.
"""
import copy
import math
import os
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "3.Analysis"))
sys.path.insert(0, str(ROOT / "1.AmorphousGeneration"))
sys.path.insert(0, str(ROOT / "tests"))
import numpy as np  # noqa: E402
import check_structure as CS  # noqa: E402
import apg_stereo as AS  # noqa: E402
import test_check_structure as T  # noqa: E402

FAILS = []


def check(name, cond, info=""):
    if not cond:
        FAILS.append(name)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {info}", flush=True)


class Particle:
    def __init__(self, tag, elem):
        self.tag, self.elem, self.x, self.y, self.z, self.linker, self.bonded_to = tag, elem, 0.0, 0.0, 0.0, None, []


class Monomer:
    def __init__(self, particles):
        self.particles = particles


def builder_monomer(ctl, remove="caps", shuffle=None):
    """Particles of the builder's monomer after two hydrogens are gone: MOL file order, with bonds,
    'tail' on the first linking atom and 'head' on the second. remove='first_h' takes away the first
    hydrogen of each linking atom instead of the cap, as APG_gas.py does. shuffle: a random.Random
    that puts the particles in another order (the control must not depend on the numbering)."""
    tg = ctl.spec.tg
    gone = {tg.d1, tg.d2}
    if remove == "first_h":
        gone = set()
        for link, cap in ((tg.a1, tg.d1), (tg.a2, tg.d2)):
            hs = [j for j in tg._nbrs(link) if j == cap or tg.m.GetAtomWithIdx(j).GetAtomicNum() == 1]
            gone.add(min(hs))
    by = {}
    for a in tg.m.GetAtoms():
        if a.GetIdx() not in gone:
            by[a.GetIdx()] = Particle(a.GetIdx() + 1, "H" if a.GetAtomicNum() == 0 else a.GetSymbol())
    for b in tg.m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in by and j in by:
            by[i].bonded_to.append(by[j])
            by[j].bonded_to.append(by[i])
    by[tg.a1].linker, by[tg.a2].linker = "tail", "head"
    out = list(by.values())
    if shuffle is not None:
        shuffle.shuffle(out)
    return out


def fake_walk(ctl, nmon, rng, jitter=0.03, flip=0.0, remove="caps", shuffle=None):
    """Grow a chain the way random_walk does, with a stand-in for the relaxation."""
    sp = ctl.spec
    mono = builder_monomer(ctl, remove, shuffle)
    ctl.bind(mono)
    ctl.first_unit(mono)
    m = Monomer(mono)
    chain = [copy.copy(p) for p in mono]
    for _ in range(1, nmon):
        ctl.rule(m, chain[-sp.n:])
        new = [copy.copy(p) for p in m.particles]
        for p in new:
            p.x += rng.gauss(0, jitter)
            p.y += rng.gauss(0, jitter)
            p.z += rng.gauss(0, jitter)
        nb = sp.nbr[sp.a2]
        if len(nb) == 3 and rng.random() < flip:           # the open head turns inside out
            a = ctl.positions(new)
            q = AS.reflect_through_plane(a[sp.a2], a[nb[0]], a[nb[1]], a[nb[2]])
            p = new[ctl.inv[sp.a2]]
            p.x, p.y, p.z = (float(v) for v in q)
        chain += new
    return chain


def finish(ctl, chain, name, box=600.0):
    """CH3 ends from the module, then a data file in the order of the target chain."""
    sp, tg = ctl.spec, ctl.spec.tg
    n = sp.n
    nu = len(chain) // n
    allpos = np.array([(p.x, p.y, p.z) for p in chain])
    last, first = chain[(nu - 1) * n:], chain[:n]
    a = ctl.positions(last)
    c2, h2 = ctl.cap_geometry(a, sp.a2, nu - 1, 1, allpos, parts=last)
    a = ctl.positions(first)
    c1, h1 = ctl.cap_geometry(a, sp.a1, 0, -1, allpos, parts=first)
    units = ctl.chain_units(chain)
    ch = tg.chain(nu, "CH3")
    xyz = [None] * len(ch["elem"])
    for u in range(nu):
        for s in range(n):
            xyz[ch["base"][u] + s] = [float(v) for v in units[u][s]]
    for start, c, hs in ((ch["head"], c1, h1), (ch["tail"], c2, h2)):
        xyz[start] = [float(v) for v in c]
        for k in range(3):
            xyz[start + 1 + k] = [float(v) for v in hs[k]]
    bonds = [(i, j) for i, j, _ in ch["bonds"]]
    return T.write_data(name, ch["elem"], xyz, bonds, box=box), units


def grown(smiles, tac, nmon, seed, name, flip=0.0, remove="caps", shuffle=False):
    rng = random.Random(seed)
    ctl = AS.Control("TEST", smiles, AS.parse_tacticity(tac), rng=random.Random(seed + 1))
    for attempt in range(1, ctl.attempts + 1):             # as apg_stereo.grow does
        ctl.new_attempt(nmon, final=attempt == ctl.attempts)
        try:
            chain = fake_walk(ctl, nmon, rng, flip=flip, remove=remove, shuffle=random.Random(seed) if shuffle else None)
            break
        except AS.DeadEnd:
            continue
    ctl.attempts_used = attempt
    path, units = finish(ctl, chain, name)
    rep = CS.check(smiles, str(path), tacticity=AS.tacticity_name(ctl.p_meso))
    return ctl, units, rep


def first(rep, key):
    for e in rep.get(key, []):
        if e.get("n"):
            return e
    return {}


def test_geometry():
    rng = np.random.default_rng(3)
    src = rng.normal(size=(6, 3))
    ang = 0.7
    r0 = np.array([[math.cos(ang), -math.sin(ang), 0], [math.sin(ang), math.cos(ang), 0], [0, 0, 1.0]])
    dst = src @ r0.T + np.array([1.0, -2.0, 0.5])
    r, t = AS.kabsch(src, dst)
    check("kabsch recovers a known rotation and shift", np.allclose(src @ r.T + t, dst, atol=1e-9))
    r, t = AS.kabsch(src, src * np.array([-1.0, 1.0, 1.0]))
    check("kabsch never returns a mirror image", abs(np.linalg.det(r) - 1.0) < 1e-9)
    x = AS.reflect_through_plane(np.array([0.3, 0.2, 0.5]), np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 0.0]))
    check("reflection through the xy plane", np.allclose(x, [0.3, 0.2, -0.5]))
    check("tacticity words and numbers", (AS.parse_tacticity("isotactic"), AS.parse_tacticity("syndiotactic"),
                                           AS.parse_tacticity("atactic"), AS.parse_tacticity("0.2")) == (1.0, 0.0, 0.5, 0.2))
    try:
        AS.parse_tacticity("1.5")
        ok = False
    except ValueError:
        ok = True
    check("tacticity outside [0, 1] is refused", ok)
    try:
        AS.UnitSpec("*C*")
        ok = False
    except AS.ControlUnavailable:
        ok = True
    check("both ends on one atom: reported as not controllable", ok)


def test_double_bonds():
    for smiles, want, label in (("*C/C=C\\C*", "cis", "cis-polybutadiene"), ("*C/C=C/C*", "trans", "trans-polybutadiene"),
                                ("*C/C(C)=C\\C*", "cis", "cis-polyisoprene"), ("*CC(/C)=C/C*", None, "polyisoprene, other notation")):
        ctl, units, rep = grown(smiles, "atactic", 30, 5, "db_" + label.replace(" ", "_").replace(",", ""))
        e = first(rep, "double_bonds")
        tgt = e.get("target")
        check(f"{label}: 30 of 30 double bonds as the SMILES says", rep["status"] == "PASS" and e.get("n") == 30
              and e.get("n_wrong") == 0 and (want is None or tgt == want), f"target {tgt}, cis {e.get('n_cis')}/{e.get('n')}; {rep['failures']}")
        check(f"{label}: chain equals the plan unit by unit", ctl.compare(units) == [])


def test_tacticity():
    for tac, lo, hi in (("isotactic", 1.0, 1.0), ("syndiotactic", 0.0, 0.0)):
        for smiles, label in (("*CC(*)c1ccccc1", "PS"), ("*CC(*)C", "PP"), ("*CC(*)(C)C(=O)OC", "PMMA"),
                              ("*CC(C)O*", "PPOX"), ("*OC(C)C(*)=O", "PLA"), ("*CC(*)Cl", "PVC")):
            ctl, units, rep = grown(smiles, tac, 24, 7, f"tac_{label}_{tac}", flip=0.5)
            e = first(rep, "stereocenters")
            mf = e.get("meso_fraction")
            # the two end units may differ from the plan only where the CH3 end changes what a center is
            check(f"{label} {tac}: every dyad as asked, half of the open heads turned inside out on the way",
                  rep["status"] == "PASS" and mf is not None and lo - 0.05 <= mf <= hi + 0.05 and ctl.compare(units) == [],
                  f"meso {e.get('n_meso')}/{e.get('n_dyads')}, turned back {ctl.reflections}; {rep['failures']}")
    for smiles, label in (("*CC(*)c1ccccc1", "PS"), ("*CC(*)(C)C(=O)OC", "PMMA"), ("*OC(C)C(*)=O", "PLA")):
        for tac in ("atactic", "0.2"):
            ctl, units, rep = grown(smiles, tac, 40, 11, f"tac_{label}_{tac}", flip=0.5)
            planned = sum(a == b for a, b in zip(ctl.f, ctl.f[1:]))
            e = first(rep, "stereocenters")
            # the checker leaves out end units whose center is no stereocenter in the capped chain
            inner = e.get("n_dyads") in (39, 38) and abs(e.get("n_meso") - planned) <= 39 - e.get("n_dyads") + 0
            check(f"{label} tacticity {tac}: dyads found = dyads planned", ctl.compare(units) == [] and inner
                  and rep["status"] == "PASS", f"planned {planned}/39, found {e.get('n_meso')}/{e.get('n_dyads')}; {rep['failures']}")
    ctl, units, rep = grown("*C[C@H](*)C", "atactic", 20, 3, "tac_specified")
    e = first(rep, "stereocenters")
    check("configuration given in the SMILES: all 20 units have it, whatever the tacticity setting",
          rep["status"] == "PASS" and e.get("n_wrong") == 0 and e.get("n") >= 19, f"{e.get('n_wrong')} wrong of {e.get('n')}; {rep['failures']}")
    ctl, units, rep = grown("*CC(*)c1ccccc1", "isotactic", 20, 9, "tac_first_h", remove="first_h", flip=0.5)
    check("builder that removes the first hydrogen instead of the cap: same result", rep["status"] == "PASS"
          and ctl.compare(units) == [], f"{rep['failures']}")
    ctl, units, rep = grown("*CC(*)(C)C(=O)OC", "syndiotactic", 16, 21, "tac_shuffled", flip=0.5, shuffle=True)
    e = first(rep, "stereocenters")
    check("monomer particles in another order than the MOL file: same result", rep["status"] == "PASS"
          and ctl.compare(units) == [] and e.get("n_meso") == 0, f"meso {e.get('n_meso')}/{e.get('n_dyads')}; {rep['failures']}")
    ctl = AS.Control("TEST", "*CC(*)C", 0.5, rng=random.Random(1))
    mono = builder_monomer(ctl)
    for p in mono:
        p.linker = {"tail": "head", "head": "tail"}.get(p.linker)
    try:
        ctl.bind(mono)
        ok = False
    except AS.ControlUnavailable:
        ok = True
    check("head and tail marks the other way round than the SMILES: reported, not built wrongly", ok)


def test_rotamers():
    for smiles, label, group in (("*CCCCCC(=O)N*", "nylon 6", "secondary amide"),
                                 ("*NCCCCCCNC(=O)CCCCC(*)=O", "nylon 6,6", "secondary amide"),
                                 ("*C(=O)c1ccc(cc1)C(=O)OCCO*", "PET", "ester"),
                                 ("*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O", "PC", "carbonate"),
                                 ("*CC(*)OC(C)=O", "PVAc", "ester"), ("*CC(*)C(=O)OC", "PMA", "ester")):
        ctl, units, rep = grown(smiles, "atactic", 12, 13, "rot_" + label.replace(" ", "").replace(",", ""))
        g = [x for x in rep["acyl_torsions"] if x["target"] is not None]
        n_all, n_off = sum(x["n"] for x in g), sum(x.get("n_abnormal", 0) for x in g)
        check(f"{label}: every {group} torsion trans/Z", n_all >= 10 and n_off == 0 and rep["status"] == "PASS"
              and ctl.compare(units) == [], f"{n_off} off of {n_all} in {[x['group'] for x in g]}; "
              f"rejected dimers {dict(ctl.lib.rejected)}; {rep['failures']}")


def test_no_overlap_and_rings():
    for smiles, label in (("*CC(*)c1ccccc1", "PS"), ("*Oc1ccc(cc1)S(=O)(=O)c1ccc(cc1)*", "PES"), ("*CC*", "PE"),
                          ("*[Si](C)(C)O*", "PDMS"), ("*CCO*", "PEO"), ("*C(F)(F)C(*)(F)Cl", "PCTFE")):
        ctl, units, rep = grown(smiles, "atactic", 30, 17, "ring_" + label)
        sa = rep["sanity"]["contacts"]
        check(f"{label}: 30 units, no atoms on top of each other, no bond through a ring",
              rep["status"] == "PASS" and sa["n_below_fail"] == 0 and rep["ring_spearing"]["n_speared"] == 0
              and min(ctl.closest) > 1.0, f"closest at placement {min(ctl.closest):.2f} A; {rep['failures']}")


def test_restraints():
    """The include file with dihedral restraints for the hot stages (check_structure.write_restraints)."""
    for smiles, label, kind, n_want, phi_want in (("*C/C=C\\C*", "cis-polybutadiene", "double bond", 6, 0.0),
                                                   ("*C/C=C/C*", "trans-polybutadiene", "double bond", 6, 180.0),
                                                   ("*CCCCCC(=O)N*", "nylon 6", "secondary amide", 6, 0.0),
                                                   ("*OCCOC(=O)c1ccc(cc1)C(*)=O", "PET", "ester", 11, 0.0),
                                                   ("*Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(*)=O", "PC (carbonates stay free)", "ester", 1, 0.0),
                                                   ("*CC*", "PE", None, 0, None)):
        ctl = AS.Control("TEST", smiles, 0.5, rng=random.Random(3))
        ctl.new_attempt(6)
        path, _units = finish(ctl, fake_walk(ctl, 6, random.Random(4)), "restr_" + label.split()[0])
        inc = Path(T.TMP) / "restr.inc"
        rep = CS.check(smiles, str(path), restraints=str(inc))
        text = inc.read_text()
        rows = [ln.split() for ln in text.splitlines() if ln.startswith("create_bonds single/dihedral")]
        # the two restraint types: E = K[1 + cos(phi - d)] with d = angle to hold + 180 (dihedral_style fourier)
        coeff = {ln.split()[1]: (float(ln.split()[3]), float(ln.split()[5])) for ln in text.splitlines()
                 if ln.startswith("dihedral_coeff")}
        hold = {"${structT0}": 0.0, "${structT1}": 180.0}
        st = CS.Structure(str(path))
        off, e_sum = 0.0, 0.0
        for r in rows:
            i, j, k, l = (int(v) for v in r[3:7])
            phi = CS.dihedral_deg(st.d(i, j), st.d(j, k), st.d(k, l))
            off = max(off, abs((phi - hold[r[2]] + 180.0) % 360.0 - 180.0))
            # energy of the term as LAMMPS computes it, K[1 + cos(phi - d)], in the built chain
            kk, d = coeff[r[2]]
            e_sum = e_sum + kk * (1.0 + math.cos(math.radians(phi - d)))
        ok = rep["restraints"]["n"] == n_want == len(rows) and off < 40.0
        chk = Path(str(inc) + ".check").read_text()
        grd = Path(str(inc) + ".guard").read_text()
        rem = Path(str(inc) + ".remove").read_text()
        nt = CS.dihedral_types_of(str(path)) + 2
        if kind:
            ok = ok and rep["restraints"]["by_kind"] == {kind: n_want} \
                and all(hold[r[2]] == phi_want and r[7:] == ["special", "no"] for r in rows) \
                and coeff == {"${structT0}": (15.0, 180.0), "${structT1}": (15.0, 0.0)} \
                and "fix " not in text and text.index("dihedral_coeff") < text.index("create_bonds")
            ok_chk = chk.count("run 0") == 2 and f"> {15 * n_want:g}" in chk and "quit 1" in chk \
                and " 1 0.0 1 " in chk and e_sum < 0.25 * 15 * n_want
            ok_aux = all(f"!= {nt}" in t and "quit 1" in t for t in (text, chk, grd, rem)) \
                and "delete_bonds all dihedral ${structT0}*${structT1} remove" in rem \
                and "delete_bonds" not in grd and "create_bonds" not in grd + rem + chk
        else:
            ok = ok and "create_bonds" not in text and "dihedral_coeff" not in text
            ok_chk = "run" not in chk and "quit" not in chk
            ok_aux = all(not [ln for ln in t.splitlines() if ln.strip() and not ln.startswith("#")] for t in (grd, rem))
        check(f"restraint file, {label}: {n_want} dihedrals, each already within 40 degrees of its target", ok,
              f"{rep['restraints']['by_kind']}, largest deviation {off:.0f} degrees")
        check(f"restraint check file, {label}: restraint energy of the built chain {e_sum:.1f} kcal/mol, far below "
              f"the stop limit {15 * n_want:g}", ok_chk, chk.splitlines()[-1][:60])
        check(f"restraint guard and remove files, {label}: " + ("stop on a structure without the restraint types; "
              "the remove file deletes the terms" if kind else "comments only"), ok_aux, rem.splitlines()[-1][:70])


class FakeCell:
    def __init__(self, path):
        self.path = path

    def write_lammps(self, out):
        Path(out).write_text(Path(self.path).read_text())


def test_pack():
    # two benzene rings: on top of each other, interlocked by a bond, then well apart
    e, x, b, mol = T.benzene_and_ethane((3.2, 0.0, 0.0))        # ethane 1.05 A from a ring hydrogen
    close = T.write_data("pack_close", e, x, b, mol=mol, box=80.0)
    e, x, b, mol = T.benzene_and_ethane((9.0, 0.0, 0.0))
    apart = T.write_data("pack_apart", e, x, b, mol=mol, box=80.0)
    e, x, b, mol = T.benzene_and_ethane((0.0, 0.0, 0.0))        # C-C bond through the ring
    spear = T.write_data("pack_spear", e, x, b, mol=mol, box=80.0)
    seq = [close, spear, close, apart]
    calls = []

    def replicate(polymer, replica, density=None, rand=True, print_insertions=True):
        calls.append(density)
        return FakeCell(seq[len(calls) - 1])

    AS.CURRENT = AS._Passive("PACKTEST", "", 0.5, "test")
    here = os.getcwd()
    os.chdir(T.TMP)
    try:
        cell = AS.pack(replicate, None, 2, 0.01)
    finally:
        os.chdir(here)
    check("packing: placements with chains in contact or a bond through a ring are thrown away",
          len(calls) == 4 and cell.path == apart and AS.CURRENT.record.get("pack_attempts") == 4,
          f"{len(calls)} placements tried")
    st = CS.Structure(str(close))
    r = AS.interchain_min(st, 2.0)
    check("distance between two chains: found when below the limit", r is not None and 1.0 < r < 1.1, f"{r}")
    check("distance between two chains: none when apart", AS.interchain_min(CS.Structure(str(apart)), 2.0) is None)
    AS.CURRENT = None


def test_input_order():
    """The remove file calls delete_bonds, which initializes the system. A structure read from a restart file has
    the pair style (lj/cut/coul/long) but no kspace style, so in every LAMMPS input the remove file has to be
    included after a kspace_style line (found in OSPool runs: 'Pair style requires a KSpace style')."""
    found = 0
    for f in sorted((ROOT / "2.Simulations").glob("*.in")) + sorted((ROOT / "2.Simulations").glob("*.inc")):
        lines = [ln.split("#")[0] for ln in f.read_text().splitlines()]
        for n, ln in enumerate(lines):
            if "${restr}.remove" not in ln:
                continue
            found += 1
            before = [x.split() for x in lines[:n] if x.strip().startswith("kspace_style")]
            check(f"{f.name}: the restraints are removed after kspace_style is set",
                  bool(before) and before[-1][1] != "none", f"line {n + 1}")
    check("the restraint removal is in both eq2 inputs", found == 2, f"{found} places")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        T.TMP = tmp
        test_geometry()
        test_double_bonds()
        test_tacticity()
        test_rotamers()
        test_no_overlap_and_rings()
        test_restraints()
        test_pack()
        test_input_order()
    print(f"\n{len(FAILS)} failed" if FAILS else "\nall checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
