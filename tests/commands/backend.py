"""Skip markers for materials that older openseespy builds do not have."""
from importlib import metadata

import pytest


def openseespy_older_than(version):
    """True if openseespy is the installed backend and older than `version` (a tuple)."""
    try:
        installed = metadata.version('openseespy')
    except metadata.PackageNotFoundError:  # another backend, e.g. opensees
        return False
    return tuple(int(p) for p in installed.split('.')[:len(version)]) < version


needs_openseespy_3_8 = pytest.mark.skipif(openseespy_older_than((3, 8)), reason='Not in openseespy before 3.8')
