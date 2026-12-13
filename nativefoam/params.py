"""Reading and validating the user's parameter file (case.py).

The file is *not* executed.  It is parsed with ``ast`` and only literal
values, simple arithmetic, earlier variables and ``dict(key=value, ...)``
are accepted, so a shared case.py can never run arbitrary code.
"""
import ast
import difflib
import math
import os

from . import NativeFoamError
from . import mechanism as mech

SOLVER_TYPES = ("NS_Sutherland", "Euler")
FLUX_SCHEMES = ("Kurganov", "HLL", "HLLC", "HLLCP", "Tadmor", "AUSMPlus", "AUSMPlusUp")
RECONSTRUCTION = {"Minmod": "MinmodV", "vanLeer": "vanLeerV",
                  "vanAlbada": "vanAlbadaV", "linear": "linear"}
CHEMISTRY = ("DLB", "standard", "off")
BC_TYPES = ("wall", "slip", "symmetry", "empty", "inlet", "outlet", "pressureOutlet")
SHAPES = ("box", "sphere", "cylinder")

# name -> (default, required)
SPEC = {
    "mesh": (None, True),
    "scale": (1.0, False),
    "pressure": (None, True),
    "temperature": (None, True),
    "composition": (None, False),     # mole fractions {species: x}
    "phi": (None, False),             # or: phi + fuel + oxidizer
    "fuel": (None, False),
    "oxidizer": (None, False),
    "velocity": ((0.0, 0.0, 0.0), False),
    "mechanism": ("NH3-33", False),   # built-in name or dict(species=..., reactions=..., thermo=...)
    "species": (None, False),         # keep only these species (and the reactions among them)
    "inert": (None, False),
    "solver_type": ("NS_Sutherland", False),
    "flux_scheme": ("Kurganov", False),
    "reconstruction": ("Minmod", False),
    "chemistry": ("DLB", False),
    "regions": ([], False),
    "boundaries": ({}, False),
    "thickness": (None, False),
    "end_time": (None, True),
    "write_every": (None, True),
    "initial_dt": (1e-11, False),
    "max_dt": (1e-6, False),
    "max_co": (0.1, False),
    "max_acoustic_co": (0.1, False),
    "shock_stop_x": (None, False),    # stop when the leading shock passes this x [m]
    "n_procs": (1, False),
}


# ----------------------------------------------------------------- safe eval
_BINOPS = {
    "Add": lambda a, b: a + b,
    "Sub": lambda a, b: a - b,
    "Mult": lambda a, b: a * b,
    "Div": lambda a, b: a / b,
    "Pow": lambda a, b: a ** b,
}
_CONSTS = {"True": True, "False": False, "None": None, "pi": math.pi}


def _eval(node, env, fname):
    kind = type(node).__name__

    def bad(what):
        raise NativeFoamError(
            "%s, line %s: %s is not allowed in a parameter file "
            "(only numbers, strings, tuples, lists, dict(...) and simple "
            "arithmetic)" % (fname, getattr(node, "lineno", "?"), what))

    if kind == "Num":
        return node.n
    if kind == "Str":
        return node.s
    if kind == "Constant":
        return node.value
    if kind == "NameConstant":
        return node.value
    if kind == "Name":
        if node.id in env:
            return env[node.id]
        if node.id in _CONSTS:
            return _CONSTS[node.id]
        raise NativeFoamError("%s, line %s: unknown name '%s'"
                           % (fname, node.lineno, node.id))
    if kind in ("Tuple", "List"):
        vals = [_eval(e, env, fname) for e in node.elts]
        return tuple(vals) if kind == "Tuple" else vals
    if kind == "Dict":
        return dict((_eval(k, env, fname), _eval(v, env, fname))
                    for k, v in zip(node.keys, node.values))
    if kind == "UnaryOp":
        v = _eval(node.operand, env, fname)
        op = type(node.op).__name__
        if op == "USub":
            return -v
        if op == "UAdd":
            return +v
        bad("operator " + op)
    if kind == "BinOp":
        op = type(node.op).__name__
        if op not in _BINOPS:
            bad("operator " + op)
        return _BINOPS[op](_eval(node.left, env, fname),
                           _eval(node.right, env, fname))
    if kind == "Call":
        func = node.func
        if (type(func).__name__ == "Name" and func.id == "dict"
                and not node.args):
            return dict((kw.arg, _eval(kw.value, env, fname))
                        for kw in node.keywords)
        bad("a function call (only dict(key=value, ...))")
    bad("expression of type " + kind)


def _parse_file(path):
    with open(path, "r") as f:
        src = f.read()
    try:
        tree = ast.parse(src, path)
    except SyntaxError as e:
        raise NativeFoamError("%s: syntax error at line %s: %s"
                           % (path, e.lineno, e.msg))
    env = {}
    for stmt in tree.body:
        kind = type(stmt).__name__
        if kind == "Expr" and type(stmt.value).__name__ in ("Str", "Constant"):
            continue  # docstring / stray string
        if kind != "Assign" or len(stmt.targets) != 1 \
                or type(stmt.targets[0]).__name__ != "Name":
            raise NativeFoamError(
                "%s, line %s: only simple 'name = value' lines are allowed"
                % (path, stmt.lineno))
        env[stmt.targets[0].id] = _eval(stmt.value, env, path)
    return env


# ----------------------------------------------------------------- validation
def _num(env, name, positive=False, lo=None, hi=None):
    v = env[name]
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise NativeFoamError("'%s' must be a number, got %r" % (name, v))
    v = float(v)
    if v != v or v in (float("inf"), float("-inf")):
        raise NativeFoamError("'%s' must be finite" % name)
    if positive and v <= 0.0:
        raise NativeFoamError("'%s' must be > 0, got %g" % (name, v))
    if lo is not None and v < lo:
        raise NativeFoamError("'%s' must be >= %g, got %g" % (name, lo, v))
    if hi is not None and v > hi:
        raise NativeFoamError("'%s' must be <= %g, got %g" % (name, hi, v))
    return v


def _vec3(value, name):
    try:
        v = [float(c) for c in value]
    except (TypeError, ValueError):
        v = None
    if v is None or len(v) != 3:
        raise NativeFoamError("'%s' must be three numbers, e.g. (0, 0, 0)" % name)
    return tuple(v)


def _mole_dict(value, name):
    if not isinstance(value, dict) or not value:
        raise NativeFoamError("'%s' must be a non-empty dict of mole fractions, "
                              "e.g. dict(H2=2, O2=1, N2=3.76)" % name)
    out = {}
    for k, v in value.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) or v < 0:
            raise NativeFoamError("'%s': value of %s must be a number >= 0" % (name, k))
        out[str(k)] = float(v)
    if sum(out.values()) <= 0:
        raise NativeFoamError("'%s' must have a positive total" % name)
    return out


def _check_keys(d, allowed, what):
    for k in d:
        if k not in allowed:
            hint = difflib.get_close_matches(k, list(allowed), 1)
            raise NativeFoamError("%s: unknown key '%s'%s (allowed: %s)"
                                  % (what, k, " (closest match: '%s')" % hint[0] if hint else "",
                                     ", ".join(sorted(allowed))))


class Params(object):
    """Validated parameters (plain attributes)."""

    def __init__(self):
        self.case_dir = None
        self.mesh_path = None


def _region(r, i, fnames):
    what = "regions[%d]" % i
    if not isinstance(r, dict):
        raise NativeFoamError("%s must be dict(shape=..., ...)" % what)
    shape = r.get("shape")
    if shape not in SHAPES:
        raise NativeFoamError("%s: shape must be one of %s" % (what, ", ".join(SHAPES)))
    geo = {"box": ("min", "max"), "sphere": ("center", "radius"),
           "cylinder": ("p1", "p2", "radius")}[shape]
    _check_keys(r, set(("shape", "p", "T", "U", "composition") + geo), what)
    out = {"shape": shape}
    for k in geo:
        if k not in r:
            raise NativeFoamError("%s: a %s needs '%s'" % (what, shape, k))
        if k == "radius":
            if not isinstance(r[k], (int, float)) or r[k] <= 0:
                raise NativeFoamError("%s: radius must be > 0" % what)
            out[k] = float(r[k])
        else:
            out[k] = _vec3(r[k], "%s.%s" % (what, k))
    if shape == "box":
        for a, b in zip(out["min"], out["max"]):
            if b < a:
                raise NativeFoamError("%s: 'max' must be >= 'min' in every direction" % what)
    for k in ("p", "T"):
        if k in r:
            if not isinstance(r[k], (int, float)) or r[k] <= 0:
                raise NativeFoamError("%s: %s must be > 0" % (what, k))
            out[k] = float(r[k])
    if "U" in r:
        out["U"] = _vec3(r["U"], what + ".U")
    if "composition" in r:
        out["composition"] = _mole_dict(r["composition"], what + ".composition")
    if not any(k in out for k in ("p", "T", "U", "composition")):
        raise NativeFoamError("%s sets nothing: give p, T, U and/or composition" % what)
    return out


def _boundary(name, b):
    if isinstance(b, str):
        b = {"type": b}
    if not isinstance(b, dict) or "type" not in b:
        raise NativeFoamError("boundaries['%s'] must be a type name or dict(type=..., ...)" % name)
    t = b["type"]
    if t == "zeroGradient":
        t = "outlet"
    if t not in BC_TYPES:
        raise NativeFoamError("boundaries['%s']: unknown type '%s' (allowed: %s, zeroGradient)"
                              % (name, t, ", ".join(BC_TYPES)))
    extra = {"wall": ("T",), "inlet": ("U", "p", "T", "composition"),
             "pressureOutlet": ("p",)}.get(t, ())
    _check_keys(b, set(("type",) + extra), "boundaries['%s']" % name)
    out = {"type": t}
    for k in extra:
        if k not in b:
            continue
        if k == "U":
            out[k] = _vec3(b[k], "boundaries['%s'].U" % name)
        elif k == "composition":
            out[k] = _mole_dict(b[k], "boundaries['%s'].composition" % name)
        else:
            if not isinstance(b[k], (int, float)) or b[k] <= 0:
                raise NativeFoamError("boundaries['%s']: %s must be > 0" % (name, k))
            out[k] = float(b[k])
    return out


def load(path):
    """Load and validate a parameter file; returns a Params object."""
    if os.path.isdir(path):
        path = os.path.join(path, "case.py")
    if not os.path.isfile(path):
        raise NativeFoamError("parameter file not found: %s" % path)
    env = _parse_file(path)

    for k in list(env):
        if k.startswith("_"):
            continue      # private helper variables are allowed
        if k not in SPEC:
            hint = difflib.get_close_matches(k, list(SPEC), 1)
            raise NativeFoamError("unknown parameter '%s'%s. Known parameters: %s"
                                  % (k, " (closest match: '%s')" % hint[0]
                                     if hint else "", ", ".join(sorted(SPEC))))
    for k, (default, required) in SPEC.items():
        if k not in env:
            if required:
                raise NativeFoamError("missing required parameter '%s'" % k)
            env[k] = default

    p = Params()
    p.case_dir = os.path.dirname(os.path.abspath(path))
    if not isinstance(env["mesh"], str):
        raise NativeFoamError("'mesh' must be a file name string")
    p.mesh_path = os.path.join(p.case_dir, env["mesh"])
    if not os.path.isfile(p.mesh_path):
        raise NativeFoamError("mesh file not found: %s" % p.mesh_path)

    p.scale = _num(env, "scale", positive=True)
    p.pressure = _num(env, "pressure", positive=True)
    p.temperature = _num(env, "temperature", positive=True)
    p.end_time = _num(env, "end_time", positive=True)
    p.write_every = _num(env, "write_every", positive=True, lo=1e-12)
    if p.write_every > p.end_time:
        raise NativeFoamError("'write_every' (%g) is larger than 'end_time' (%g)"
                              % (p.write_every, p.end_time))
    p.initial_dt = _num(env, "initial_dt", positive=True)
    p.max_dt = _num(env, "max_dt", positive=True)
    p.max_co = _num(env, "max_co", positive=True, hi=1.0)
    p.max_acoustic_co = _num(env, "max_acoustic_co", positive=True, hi=1.0)
    p.velocity = _vec3(env["velocity"], "velocity")
    p.n_procs = int(_num(env, "n_procs", positive=True))
    p.thickness = None if env["thickness"] is None else _num(env, "thickness", positive=True)
    p.shock_stop_x = None if env["shock_stop_x"] is None else _num(env, "shock_stop_x")
    if p.shock_stop_x is not None and p.pressure > 101425.0:
        raise NativeFoamError(
            "'shock_stop_x' cannot be used with pressure = %g Pa: detonationFoam treats every cell "
            "with p > 101425 Pa as 'shocked', so it would stop at the first step. Remove "
            "'shock_stop_x' (and stop with end_time) or use an ambient pressure <= 101425 Pa"
            % p.pressure)

    for key, allowed in (("solver_type", SOLVER_TYPES), ("flux_scheme", FLUX_SCHEMES),
                         ("chemistry", CHEMISTRY)):
        if env[key] not in allowed:
            raise NativeFoamError("'%s' must be one of: %s (got %r)"
                                  % (key, ", ".join(allowed), env[key]))
        setattr(p, key, env[key])
    if env["reconstruction"] not in RECONSTRUCTION:
        raise NativeFoamError("'reconstruction' must be one of: %s"
                              % ", ".join(sorted(RECONSTRUCTION)))
    p.reconstruction = env["reconstruction"]

    # ---- chemistry and composition
    full = mech.load(env["mechanism"], p.case_dir)
    if env["composition"] is not None:
        if env["phi"] is not None or env["fuel"] is not None or env["oxidizer"] is not None:
            raise NativeFoamError("give either 'composition' or 'phi'+'fuel'+'oxidizer', not both")
        mole = _mole_dict(env["composition"], "composition")
    elif env["phi"] is not None:
        if env["fuel"] is None or env["oxidizer"] is None:
            raise NativeFoamError("'phi' needs 'fuel' and 'oxidizer', e.g. "
                                  "fuel=dict(H2=1), oxidizer=dict(O2=1, N2=3.76)")
        mole = mech.from_phi(full, _num(env, "phi", positive=True),
                             _mole_dict(env["fuel"], "fuel"),
                             _mole_dict(env["oxidizer"], "oxidizer"))
    else:
        raise NativeFoamError("give 'composition' (mole fractions) or 'phi'+'fuel'+'oxidizer'")
    p.mole = mole

    p.regions = []
    if not isinstance(env["regions"], (list, tuple)):
        raise NativeFoamError("'regions' must be a list of dict(shape=..., ...)")
    for i, r in enumerate(env["regions"]):
        p.regions.append(_region(r, i, None))
    p.boundaries = {}
    if not isinstance(env["boundaries"], dict):
        raise NativeFoamError("'boundaries' must be dict(name=type or dict(type=...))")
    for name, b in env["boundaries"].items():
        p.boundaries[name] = _boundary(name, b)

    used = set(mole)
    for r in p.regions:
        used.update(r.get("composition", {}))
    for b in p.boundaries.values():
        used.update(b.get("composition", {}))
    inert = env["inert"]
    if inert is None:
        cands = [s for s in ("AR", "HE", "N2") if s in mole]
        if not cands:
            raise NativeFoamError("cannot choose the inert species: put AR, HE or N2 into "
                                  "'composition' or set inert=\"...\"")
        inert = max(cands, key=lambda s: mole[s])
    if inert not in full.species:
        raise NativeFoamError("inert species '%s' is not in the mechanism" % inert)
    p.inert = inert
    used.add(inert)
    if env["species"] is not None:
        if not isinstance(env["species"], (list, tuple)) or not env["species"]:
            raise NativeFoamError("'species' must be a list of names")
        keep = [str(s) for s in env["species"]]
        missing = sorted(used - set(keep))
        if missing:
            raise NativeFoamError("'species' lacks %s, which the composition/regions/inert use"
                                  % ", ".join(missing))
        p.mech = full.subset(keep)
    else:
        p.mech = full
        p.mech.notes = ["mechanism %s: %d species, %d reactions"
                        % (full.label, len(full.species), full.n_reactions)]
    unknown = sorted(s for s in used if s not in p.mech.species)
    if unknown:
        raise NativeFoamError("species %s are not in the mechanism" % ", ".join(unknown))
    return p
