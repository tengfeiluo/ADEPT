"""Fake rdkit for tests (see ../README.md): importable names only. The functions of the builder
scripts that would call RDKit are replaced in run_real_apg.py."""


class _Anything:
    def __getattr__(self, key):
        if key.startswith("__"):
            raise AttributeError(key)
        return _Anything()

    def __call__(self, *a, **k):
        return _Anything()

    def __iter__(self):
        return iter(())


rdBase = _Anything()
