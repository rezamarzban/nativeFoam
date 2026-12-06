"""Read the results of a (serial) OpenFOAM case written as ASCII: time directories, fields, mesh."""
import math
import os
import re

from . import NativeFoamError
from . import polymesh_io, polymesh
from . import mechanism as M
from .thermo import Thermo

DERIVED = ("Umag", "Ux", "Uy", "Uz", "Mach")


def find_case(path):
    """Accept the case directory itself or a directory containing ``foam/``."""
    for cand in (path, os.path.join(path, "foam")):
        if os.path.isdir(os.path.join(cand, "constant", "polyMesh")):
            return cand
    raise NativeFoamError("no OpenFOAM case (constant/polyMesh) in %s or %s/foam; "
                          "run nativefoam on the case first" % (path, path))


def read_field(path):
    """internalField of a volScalarField / volVectorField file -> list of floats or 3-tuples
    (a uniform field returns a one-element list with ``uniform`` True as second result)."""
    with open(path) as f:
        text = f.read()
    text = text.replace("\r", "")
    m = re.search(r"internalField\s+uniform\s+(\(([^)]*)\)|[^;\s]+)\s*;", text)
    if m:
        if m.group(2) is not None:
            return [tuple(float(v) for v in m.group(2).split())], True
        return [float(m.group(1))], True
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", text)
    if not m:
        raise NativeFoamError("cannot read internalField of %s" % path)
    kind, n = m.group(1), int(m.group(2))
    body = text[m.end():]
    if kind == "scalar":
        vals = [float(v) for v in body.split(")")[0].split()]
    else:
        vals = [tuple(float(c) for c in g.split()) for g in re.findall(r"\(([^()]+)\)", body)[:n]]
    if len(vals) != n:
        raise NativeFoamError("%s: expected %d values, found %d" % (path, n, len(vals)))
    return vals, False


class Case(object):
    def __init__(self, path):
        self.dir = find_case(path)
        procs = [d for d in os.listdir(self.dir) if re.match(r"processor\d+$", d)]
        self.parallel = bool(procs)
        self._mesh = self._geom = self._mech = self._th = None
        self._cache = {}
        self.times = self._scan_times()
        if not self.times:
            raise NativeFoamError("no time directories with fields in %s%s" % (
                self.dir, " (processor* directories found: run reconstructPar first)"
                if self.parallel else ""))

    # ---- times and fields
    def _scan_times(self):
        out = []
        for d in os.listdir(self.dir):
            full = os.path.join(self.dir, d)
            if not os.path.isdir(full):
                continue
            try:
                t = float(d)
            except ValueError:
                continue
            if any(os.path.isfile(os.path.join(full, f)) for f in ("p", "T", "U")):
                out.append((t, d))
        out.sort()
        return out

    def time_names(self, tmin=None, tmax=None, every=1, include_zero=True):
        sel = [(t, d) for t, d in self.times
               if (tmin is None or t >= tmin) and (tmax is None or t <= tmax)
               and (include_zero or t > 0)]
        return sel[::max(1, every)]

    def resolve_time(self, spec):
        """Time directory name for 'latest', 'first' or a number (nearest existing time)."""
        if spec in (None, "latest"):
            return self.times[-1][1]
        if spec == "first":
            return self.times[0][1]
        try:
            t = float(spec)
        except ValueError:
            raise NativeFoamError("bad time '%s' (use a number, 'first' or 'latest')" % spec)
        return min(self.times, key=lambda td: abs(td[0] - t))[1]

    def files(self, tname):
        d = os.path.join(self.dir, tname)
        return sorted(f for f in os.listdir(d) if os.path.isfile(os.path.join(d, f)))

    def has(self, name, tname):
        if name in DERIVED:
            return self.has("U", tname) and (name != "Mach" or self.has("T", tname))
        return os.path.isfile(os.path.join(self.dir, tname, name))

    # ---- mesh
    @property
    def mesh(self):
        if self._mesh is None:
            self._mesh = polymesh_io.read(self.dir)
        return self._mesh

    def _geometry(self):
        if self._geom is None:
            self._geom = polymesh.cell_geometry(self.mesh)
        return self._geom

    @property
    def n_cells(self):
        return self.mesh.n_cells

    @property
    def volumes(self):
        return self._geometry()[0]

    @property
    def centres(self):
        return self._geometry()[1]

    def bbox(self):
        pts = self.mesh.points
        return [(min(p[i] for p in pts), max(p[i] for p in pts)) for i in range(3)]

    # ---- chemistry
    @property
    def mech(self):
        if self._mech is None:
            base = os.path.join(self.dir, "constant", "foam")
            self._mech = M.load(dict(species=os.path.join(base, "species.foam"),
                                     reactions=os.path.join(base, "reactions.foam"),
                                     thermo=os.path.join(base, "thermo.foam")), ".")
        return self._mech

    @property
    def thermo(self):
        if self._th is None:
            self._th = Thermo(self.mech)
        return self._th

    @property
    def inert(self):
        path = os.path.join(self.dir, "constant", "thermophysicalProperties")
        if not os.path.isfile(path):
            return None
        with open(path) as f:
            m = re.search(r"inertSpecie\s+(\w+)\s*;", f.read())
        return m.group(1) if m else None

    # ---- fields
    def raw(self, name, tname):
        key = (name, tname)
        if key not in self._cache:
            path = os.path.join(self.dir, tname, name)
            if not os.path.isfile(path):
                raise NativeFoamError("%s has no file '%s'" % (os.path.join(self.dir, tname), name))
            vals, uniform = read_field(path)
            if uniform:
                vals = vals * self.n_cells
            if len(vals) != self.n_cells:
                raise NativeFoamError("%s: %d values for %d cells" % (path, len(vals), self.n_cells))
            if len(self._cache) > 40:
                self._cache.clear()
            self._cache[key] = vals
        return self._cache[key]

    def get(self, name, tname):
        """Scalar field by name; derived: Umag Ux Uy Uz Mach."""
        if name == "Umag":
            return [math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2) for u in self.raw("U", tname)]
        if name in ("Ux", "Uy", "Uz"):
            k = "xyz".index(name[1])
            return [u[k] for u in self.raw("U", tname)]
        if name == "Mach":
            return self._mach(tname)
        vals = self.raw(name, tname)
        if vals and isinstance(vals[0], tuple):
            raise NativeFoamError("'%s' is a vector: use Umag, Ux, Uy or Uz" % name)
        return vals

    def mass_fractions(self, tname):
        th = self.thermo
        cols = []
        for s in th.names:
            cols.append(self.raw(s, tname) if os.path.isfile(os.path.join(self.dir, tname, s)) else None)
        inert = self.inert
        out = []
        for c in range(self.n_cells):
            y = [col[c] if col is not None else 0.0 for col in cols]
            if inert in th.index and cols[th.index[inert]] is None:
                y[th.index[inert]] = max(0.0, 1.0 - sum(y))
            out.append(y)
        return out

    def _mach(self, tname):
        th = self.thermo
        T = self.raw("T", tname)
        U = self.raw("U", tname)
        Ys = self.mass_fractions(tname)
        res = []
        for i in range(self.n_cells):
            c = th.sound_speed(T[i], Ys[i])
            res.append(math.sqrt(U[i][0] ** 2 + U[i][1] ** 2 + U[i][2] ** 2) / c)
        return res

    def field_names(self, tname):
        return [f for f in self.files(tname)
                if f not in ("Ydefault",) and not f.startswith(".")
                and os.path.isfile(os.path.join(self.dir, tname, f))
                and self._is_field(os.path.join(self.dir, tname, f))]

    @staticmethod
    def _is_field(path):
        try:
            with open(path) as f:
                head = f.read(600)
        except (UnicodeDecodeError, OSError):
            return False
        return "volScalarField" in head or "volVectorField" in head
