from .. import _Anything

AllChem = _Anything()
rdPartialCharges = _Anything()
rdchem = _Anything()


def __getattr__(name):
    if name.startswith("__"):
        raise AttributeError(name)
    return _Anything()
