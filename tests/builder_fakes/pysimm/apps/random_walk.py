"""Fake pysimm.apps.random_walk: returns a copy; the real chain walk draws no random numbers either."""


def random_walk(m, nmon=1, forcefield=None, reassign=False, **kwargs):
    return m.copy_like()


def copolymer(m, nmon=1, forcefield=None, traj=False, **kwargs):
    return m[0].copy_like()
