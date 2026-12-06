"""nativeFoam - generate OpenFOAM-8 case files from two simple files
(case.py + a Gmsh mesh).  Python 3, standard library only."""

__version__ = "0.2.0"


class NativeFoamError(Exception):
    """User-facing error: bad input, unsupported mesh, out-of-range value."""
