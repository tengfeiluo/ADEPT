"""Fake pysimm.system for tests: just enough of System for the builder scripts to run."""
import os
import random


class Anything:
    """Stands for any pysimm object the scripts only pass around or print."""

    def __init__(self, name="x"):
        self.name = name

    def __getattr__(self, key):
        if key.startswith("__"):
            raise AttributeError(key)
        return Anything(key)

    def __call__(self, *a, **k):
        return Anything(self.name)

    def __iter__(self):
        return iter(())

    def __repr__(self):
        return f"<fake {self.name}>"


class Particle:
    def __init__(self, tag, elem):
        self.tag, self.elem = tag, elem
        self.charge = 0.0
        self.linker = None
        self.bonds = []
        self.bonded_to = []
        self.type = Anything("c3" if elem == "C" else "hc")
        self.x = self.y = self.z = 0.0


class Bond:
    def __init__(self, a, b):
        self.a, self.b = a, b
        self.order = 1
        self.type = Anything("bond")


class Particles:
    """1-based access by tag, slices, iteration, .count and remove(), as the scripts use them."""

    def __init__(self, items):
        self._items = list(items)

    @property
    def count(self):
        return len(self._items)

    def __iter__(self):
        return iter(list(self._items))

    def __len__(self):
        return len(self._items)

    def __getitem__(self, key):
        if isinstance(key, slice):
            return self._items[key]
        for p in self._items:
            if p.tag == key:
                return p
        raise KeyError(key)

    def remove(self, tag, update=True):
        self._items = [p for p in self._items if p.tag != tag]


class System:
    def __init__(self, particles=(), bonds=(), body=""):
        self.particles = Particles(particles)
        self.bonds = list(bonds)
        self.body = body          # text written into the structure file

    def copy_like(self, body=None):
        ps = [Particle(p.tag, p.elem) for p in self.particles]
        for new, old in zip(ps, self.particles):
            new.charge, new.linker = old.charge, old.linker
        return System(ps, [], self.body if body is None else body)

    def remove_spare_bonding(self):
        pass

    def add_particle_bonding(self):
        pass

    def set_mm_dist(self):
        pass

    def apply_forcefield(self, ff):
        if getattr(ff, "name", "") == "gaff2" and os.environ.get("FAKE_GAFF2_FAIL"):
            raise ValueError("fake: GAFF2 typing failed")

    def apply_charges(self, ff, charges="gasteiger"):
        if os.environ.get("FAKE_CHARGE_FAIL"):
            raise ValueError("fake: no Gasteiger parameters")
        for p in self.particles:
            p.charge = 0.0

    def _write(self, path, kind):
        with open(path, "w") as fh:
            fh.write(f"fake {kind} structure, {self.particles.count} atoms, "
                     f"charge sum {sum(p.charge for p in self.particles):+.4f}\n{self.body}")

    def write_lammps(self, path):
        self._write(path, "lammps")

    def write_xyz(self, path):
        self._write(path, "xyz")


def read_mol(path):
    """Eight atoms: C1-C2 with three H each; atoms 1 and 2 are the linker atoms."""
    ps = [Particle(1, "C"), Particle(2, "C")] + [Particle(i, "H") for i in range(3, 9)]
    bonds = [Bond(ps[0], ps[1])]
    for i in range(2, 5):
        bonds.append(Bond(ps[0], ps[i]))
    for i in range(5, 8):
        bonds.append(Bond(ps[1], ps[i]))
    for b in bonds:
        b.a.bonds.append(b); b.b.bonds.append(b)
        b.a.bonded_to.append(b.b); b.b.bonded_to.append(b.a)
    return System(ps, bonds)


def replicate(ref, nrep, density=0.3, rand=True, print_insertions=True):
    """Like the real replicate(rand=True): six draws from Python's `random` per chain. The draws
    go into the structure file, so the file shows which seed (if any) was in force."""
    draws = [random.random() for _ in range(6 * int(nrep))] if rand else []
    return ref.copy_like(body="packing draws: " + " ".join(f"{d:.12f}" for d in draws) + "\n")
