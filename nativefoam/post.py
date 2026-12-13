"""Post-processing of results written by detonationFoam (ASCII, serial or reconstructed).

    nativefoam post info       CASE                     times, fields, extrema of the latest time
    nativefoam post history    CASE                     extrema and totals versus time
    nativefoam post front      CASE                     leading-front position and speed versus time
    nativefoam post probe      CASE --at x,y,z          time series at the cell nearest to a point
    nativefoam post profile    CASE --from a --to b     values along a line at one time
    nativefoam post integrals  CASE                     mass, species masses, momentum, kinetic energy
    nativefoam post thrust     CASE --patches a,b,..    thrust, impulse and specific impulse from the wall pressure forces
    nativefoam post csv        CASE --time T            all cells of one time as CSV

CASE is the generated case directory (or the directory that contains ``foam/``).  Every command takes
``--csv FILE`` to also write a machine-readable table.
"""
import argparse
import math
import sys

from . import NativeFoamError
from .foamio import Case


# --------------------------------------------------------------------- helpers
def _fmt(v, w=12):
    if v is None:
        return "-".rjust(w)
    if isinstance(v, str):
        return v.rjust(w)
    return ("%.6g" % v).rjust(w)


def table(header, rows, out=None):
    out = out or sys.stdout
    out.write(" ".join(h.rjust(12) for h in header) + "\n")
    for r in rows:
        out.write(" ".join(_fmt(v) for v in r) + "\n")


def write_csv(path, header, rows):
    with open(path, "w") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join("" if v is None else ("%.9g" % v if not isinstance(v, str) else v)
                             for v in r) + "\n")


def parse_point(text, what="point"):
    try:
        v = [float(x) for x in text.split(",")]
    except ValueError:
        raise NativeFoamError("%s must be numbers like 0.05,0.005,0 (got '%s')" % (what, text))
    if not 1 <= len(v) <= 3:
        raise NativeFoamError("%s needs 1 to 3 comma-separated numbers" % what)
    return tuple(v + [0.0] * (3 - len(v)))


class Nearest(object):
    """Nearest-cell search over the cell centres (bucket grid, exact)."""

    def __init__(self, centres):
        self.c = centres
        n = len(centres)
        lo = [min(p[i] for p in centres) for i in range(3)]
        hi = [max(p[i] for p in centres) for i in range(3)]
        ext = [hi[i] - lo[i] for i in range(3)]
        live = [i for i in range(3) if ext[i] > 1e-12 * max(ext + [1e-300])]
        per = max(1, int(round(n ** (1.0 / max(1, len(live))))))
        self.lo = lo
        self.nb = [per if i in live else 1 for i in range(3)]
        self.h = [ext[i] / self.nb[i] if self.nb[i] > 1 else 1.0 for i in range(3)]
        self.grid = {}
        for k, p in enumerate(centres):
            self.grid.setdefault(self._key(p), []).append(k)

    def _key(self, p):
        return tuple(min(self.nb[i] - 1, max(0, int((p[i] - self.lo[i]) / self.h[i])))
                     if self.nb[i] > 1 else 0 for i in range(3))

    def find(self, q):
        k0 = self._key(q)
        best, bd = -1, 1e300
        for ring in range(0, max(self.nb) + 1):
            for dx in range(-ring, ring + 1):
                for dy in range(-ring, ring + 1):
                    for dz in range(-ring, ring + 1):
                        if max(abs(dx), abs(dy), abs(dz)) != ring:
                            continue
                        key = (k0[0] + dx, k0[1] + dy, k0[2] + dz)
                        for k in self.grid.get(key, ()):
                            p = self.c[k]
                            d = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2
                            if d < bd:
                                best, bd = k, d
            reach = min(self.h[i] for i in range(3) if self.nb[i] > 1) * ring if any(
                n > 1 for n in self.nb) else 1e300
            if best >= 0 and bd <= reach * reach:
                break
        return best, math.sqrt(bd)


def _times(case, args):
    sel = case.time_names(getattr(args, "tmin", None), getattr(args, "tmax", None),
                          getattr(args, "every", 1))
    if not sel:
        raise NativeFoamError("no time directory in the requested range")
    return sel


def _fields_arg(case, text, default):
    names = [s for s in (text.split(",") if text else default) if s]
    return names


# -------------------------------------------------------------------- commands
def cmd_info(case, args):
    out = sys.stdout
    bb = case.bbox()
    out.write("case      : %s\n" % case.dir)
    out.write("cells     : %d\n" % case.n_cells)
    out.write("bounds [m]: x %.6g..%.6g  y %.6g..%.6g  z %.6g..%.6g\n" % tuple(v for b in bb for v in b))
    out.write("patches   : %s\n" % ", ".join("%s(%s)" % (n, t) for n, t, _, _ in case.mesh.patches))
    names = [d for _, d in case.times]
    out.write("times     : %d  (%s .. %s)\n" % (len(names), names[0], names[-1]))
    last = case.resolve_time(args.time)
    out.write("fields in %s: %s\n" % (last, " ".join(case.field_names(last))))
    out.write("\nextrema at t = %s\n" % last)
    rows = []
    for name in ["p", "T", "rho", "Umag", "magGradrho", "maxp", "Qdot"]:
        if case.has(name, last):
            v = case.get(name, last)
            imax = max(range(len(v)), key=lambda i: v[i])
            rows.append((name, min(v), max(v), case.centres[imax][0]))
    table(["field", "min", "max", "x of max"], rows)
    return 0


def cmd_history(case, args):
    rows = []
    for t, d in _times(case, args):
        r = [t]
        for name in ("p", "T"):
            if case.has(name, d):
                v = case.get(name, d)
                im = max(range(len(v)), key=lambda i: v[i])
                r += [max(v), case.centres[im][0]] if name == "p" else [max(v), min(v)]
            else:
                r += [None, None]
        if case.has("U", d):
            r.append(max(case.get("Umag", d)))
        else:
            r.append(None)
        if case.has("Qdot", d):
            r.append(max(case.get("Qdot", d)))
        else:
            r.append(None)
        rows.append(r)
    header = ["time", "p_max", "x(p_max)", "T_max", "T_min", "|U|_max", "Qdot_max"]
    table(header, rows)
    if args.csv:
        write_csv(args.csv, header, rows)
        print("wrote %s" % args.csv)
    return 0


def cmd_front(case, args):
    axis = "xyz".index(args.axis)
    sel = _times(case, args)
    first = sel[0][1]
    field = args.field
    cen = case.centres
    far = max(range(case.n_cells), key=lambda i: cen[i][axis])
    base = case.get(field, first)[far]
    thr = args.threshold if args.threshold is not None else base * args.rise
    rows, pos = [], []
    for t, d in sel:
        v = case.get(field, d)
        hit = [cen[i][axis] for i in range(case.n_cells) if v[i] > thr]
        x = max(hit) if hit else None
        rows.append([t, x])
        pos.append((t, x))
    # speed between outputs and a least-squares speed over the chosen window
    out = []
    for k, (t, x) in enumerate(pos):
        s = None
        if k > 0 and x is not None and pos[k - 1][1] is not None and t > pos[k - 1][0]:
            s = (x - pos[k - 1][1]) / (t - pos[k - 1][0])
        out.append([t, x, s])
    print("front = largest %s of cells with %s > %.6g (%s of the far-end value %.6g at t = %s)"
          % (args.axis, field, thr, "%.3g x" % args.rise if args.threshold is None else "given",
             base, first))
    header = ["time", "front_" + args.axis, "speed"]
    table(header, out)
    pts = [(t, x) for t, x in pos if x is not None]
    lo = int(len(pts) * args.window)
    win = pts[lo:]
    result = None
    if len(win) >= 3 and win[-1][0] > win[0][0]:
        n = len(win)
        mt = sum(t for t, _ in win) / n
        mx = sum(x for _, x in win) / n
        den = sum((t - mt) ** 2 for t, _ in win)
        if den > 0:
            result = sum((t - mt) * (x - mx) for t, x in win) / den
    if result is None:
        print("\nspeed: fewer than 3 usable outputs in the window (use --window 0)")
    else:
        print("\nmean front speed over the last %d outputs (t = %.6g .. %.6g): %.1f m/s"
              % (len(win), win[0][0], win[-1][0], result))
        if args.cj:
            from . import calc
            D = calc.cj_speed_of_case(case, first, far)
            print("CJ speed of the initial mixture at the far end: %.1f m/s  ->  front speed / D_CJ = %.3f"
                  % (D, result / D))
    if args.csv:
        write_csv(args.csv, header, out)
        print("wrote %s" % args.csv)
    return 0


def cmd_probe(case, args):
    pt = parse_point(args.at, "--at")
    k, dist = Nearest(case.centres).find(pt)
    names = _fields_arg(case, args.fields, ["p", "T", "Umag"])
    rows = []
    for t, d in _times(case, args):
        row = [t]
        for n in names:
            row.append(case.get(n, d)[k] if case.has(n, d) else None)
        rows.append(row)
    c = case.centres[k]
    print("nearest cell %d at (%.6g, %.6g, %.6g), distance %.3g m from the requested point"
          % (k, c[0], c[1], c[2], dist))
    header = ["time"] + names
    table(header, rows)
    if args.csv:
        write_csv(args.csv, header, rows)
        print("wrote %s" % args.csv)
    return 0


def cmd_profile(case, args):
    a, b = parse_point(args.start, "--from"), parse_point(args.end, "--to")
    d = case.resolve_time(args.time)
    names = _fields_arg(case, args.fields, ["p", "T", "Umag"])
    near = Nearest(case.centres)
    data = [case.get(n, d) for n in names]
    n = max(2, args.n)
    L = math.sqrt(sum((b[i] - a[i]) ** 2 for i in range(3)))
    rows = []
    for j in range(n):
        f = j / (n - 1.0)
        q = tuple(a[i] + f * (b[i] - a[i]) for i in range(3))
        k, _ = near.find(q)
        rows.append([f * L] + [col[k] for col in data])
    print("profile at t = %s, %d points along (%g,%g,%g) -> (%g,%g,%g) (nearest-cell values)"
          % (d, n, a[0], a[1], a[2], b[0], b[1], b[2]))
    header = ["s [m]"] + names
    table(header, rows[::max(1, n // 40)])
    if args.csv:
        write_csv(args.csv, header, rows)
        print("wrote %s (%d rows)" % (args.csv, n))
    return 0


def cmd_integrals(case, args):
    vol = case.volumes
    rows = []
    header = ["time", "mass", "momX", "momY", "momZ", "kinetic_E"]
    species = []
    sel = _times(case, args)
    if args.species and case.has("rho", sel[0][1]):
        species = [s for s in case.thermo.names if case.has(s, sel[-1][1])]
        header += ["m_" + s for s in species]
    for t, d in sel:
        if not case.has("rho", d) or not case.has("U", d):
            rows.append([t] + [None] * (len(header) - 1))
            continue
        rho, U = case.get("rho", d), case.raw("U", d)
        mass = sum(rho[i] * vol[i] for i in range(case.n_cells))
        mom = [sum(rho[i] * vol[i] * U[i][k] for i in range(case.n_cells)) for k in range(3)]
        ke = sum(0.5 * rho[i] * vol[i] * (U[i][0] ** 2 + U[i][1] ** 2 + U[i][2] ** 2)
                 for i in range(case.n_cells))
        row = [t, mass] + mom + [ke]
        for s in species:
            if case.has(s, d):
                y = case.get(s, d)
                row.append(sum(rho[i] * y[i] * vol[i] for i in range(case.n_cells)))
            else:
                row.append(None)
        rows.append(row)
    table(header, rows)
    good = [r[1] for r in rows if r[1] is not None]
    if len(good) >= 2:
        print("\nmass change first -> last: %.3g %%  (closed domain: ~0; open outlets change it)"
              % (100.0 * (good[-1] - good[0]) / good[0]))
    print("volumes come from the mesh (2-D cases: one cell thick, see 'thickness')")
    if args.csv:
        write_csv(args.csv, header, rows)
        print("wrote %s" % args.csv)
    return 0


def _patch_forces(case, names):
    """Outward area vector [m2] of every face of each named boundary patch: {patch: [(owner cell, (Sx, Sy, Sz))]}."""
    mesh = case.mesh
    pts = mesh.points
    out = {}
    avail = dict((n, (sf, nf)) for n, _, sf, nf in mesh.patches)
    for name in names:
        if name not in avail:
            raise NativeFoamError("no patch '%s' (patches: %s)" % (name, ", ".join(sorted(avail))))
        sf, nf = avail[name]
        faces = []
        for f in range(sf, sf + nf):
            ids = mesh.faces[f]
            p0 = pts[ids[0]]
            sx = sy = sz = 0.0
            for k in range(1, len(ids) - 1):
                a, b = pts[ids[k]], pts[ids[k + 1]]
                ux, uy, uz = a[0] - p0[0], a[1] - p0[1], a[2] - p0[2]
                vx, vy, vz = b[0] - p0[0], b[1] - p0[1], b[2] - p0[2]
                sx += 0.5 * (uy * vz - uz * vy)
                sy += 0.5 * (uz * vx - ux * vz)
                sz += 0.5 * (ux * vy - uy * vx)
            faces.append((mesh.owner[f], (sx, sy, sz)))
        out[name] = faces
    return out


def cmd_thrust(case, args):
    """Axial force of the pressure on the listed wall patches, integrated over time.
    Thrust = -(force of the gas on the walls) projected on the exhaust direction; p_owner-cell is used as the face pressure."""
    names = [n for n in args.patches.split(",") if n]
    forces = _patch_forces(case, names)
    ax = "xyz".index(args.exhaust)
    sign = -1.0 if args.reverse else 1.0
    direction = ("-" if args.reverse else "+") + args.exhaust
    sel = _times(case, args)
    p0, scale = args.p0, args.scale
    header = ["time", "thrust"] + ["F_" + n for n in names] + ["impulse"]
    rows, imp, prev = [], 0.0, None
    for t, d in sel:
        p = case.get("p", d)
        per = []
        for n in names:
            fx = sum((p[c] - p0) * S[ax] for c, S in forces[n])
            per.append(-sign * fx * scale)            # force on the engine along the exhaust-opposite direction
        thr = sum(per)
        if prev is not None:
            imp += 0.5 * (thr + prev[1]) * (t - prev[0])
        prev = (t, thr)
        rows.append([t, thr] + per + [imp])
    table(header, rows)
    peak = max(rows, key=lambda r: r[1])
    print("\npatches %s; exhaust direction %s; ambient pressure %g Pa; scale factor %g (a half-section model: use 2, a mesh of thickness t for depth H: H / t)"
          % (", ".join(names), direction, p0, scale))
    print("peak thrust %.6g N at t = %.6g s;  impulse (trapezoid rule, t = %s .. %s) = %.6g N s"
          % (peak[1], peak[0], rows[0][0], rows[-1][0], imp))
    areas = dict((n, sum(math.sqrt(S[0] ** 2 + S[1] ** 2 + S[2] ** 2) for _, S in forces[n])) for n in names)
    print("wetted areas [m2]: %s" % ", ".join("%s %.5g" % (n, a) for n, a in areas.items()))
    mass = args.charge_mass
    th = None
    t0 = sel[0][1]
    Yf = None
    if mass is None:
        try:
            th = case.thermo
            p_0, T_0 = case.get("p", t0), case.get("T", t0)
            Ys = case.mass_fractions(t0)
            vol = case.volumes
            m_tot, m_fuel = 0.0, 0.0
            fuel = [f for f in (args.fuel or "").split(",") if f]
            for i in range(case.n_cells):
                rho = p_0[i] * th.mean_W(Ys[i]) / (8314.462618 * T_0[i])
                m_tot += rho * vol[i]
                m_fuel += rho * vol[i] * sum(Ys[i][th.index[f]] for f in fuel if f in th.index)
            mass = m_tot * scale
            Yf = m_fuel * scale if fuel else None
            print("charge in the mesh at t = %s: %.6g kg%s" % (t0, mass, (" (of which %s: %.6g kg)" % (args.fuel, Yf)) if Yf else ""))
        except NativeFoamError as e:
            print("charge mass not available (%s): give --charge-mass kg" % e)
            mass = None
    elif args.fuel:
        print("charge mass given: %.6g kg (--fuel needs the mesh fields to find the fuel mass: not used)" % mass)
    if mass:
        print("specific impulse (whole charge) Isp = I / (m g0) = %.1f s" % (imp / (mass * 9.80665)))
        if Yf:
            print("specific impulse (fuel only)   Isp = %.1f s" % (imp / (Yf * 9.80665)))
    if sel[-1][0] < 1e-300 or abs(rows[-1][1]) > 0.05 * abs(peak[1]):
        print("NOTE: the thrust at the last time is still %.0f %% of the peak: the pulse is not finished, so the impulse is a lower bound"
              % (100.0 * abs(rows[-1][1]) / max(abs(peak[1]), 1e-300)))
    if args.csv:
        write_csv(args.csv, header, rows)
        print("wrote %s" % args.csv)
    return 0


def cmd_csv(case, args):
    d = case.resolve_time(args.time)
    names = _fields_arg(case, args.fields, [f for f in case.field_names(d)
                                           if not isinstance(case.raw(f, d)[0], tuple)])
    cols = [case.get(n, d) for n in names]
    header = ["x", "y", "z"] + names
    rows = [[c[0], c[1], c[2]] + [col[i] for col in cols] for i, c in enumerate(case.centres)]
    path = args.output or "cells_%s.csv" % d
    write_csv(path, header, rows)
    print("wrote %s: %d cells, fields %s (t = %s)" % (path, len(rows), " ".join(names), d))
    return 0


# ------------------------------------------------------------------------- CLI
def build_parser():
    ap = argparse.ArgumentParser(prog="nativefoam post", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    sub.required = True

    def common(p, times=True):
        p.add_argument("case", help="case directory (with constant/polyMesh and time directories)")
        p.add_argument("--csv", help="also write the table to this CSV file")
        if times:
            p.add_argument("--tmin", type=float, help="first time to use")
            p.add_argument("--tmax", type=float, help="last time to use")
            p.add_argument("--every", type=int, default=1, help="use every n-th time (default 1)")
        return p
    p = common(sub.add_parser("info", help="summary of the case and its latest results"), False)
    p.add_argument("--time", default="latest", help="time for the extrema (default latest)")
    p.set_defaults(fn=cmd_info)
    p = common(sub.add_parser("history", help="extrema versus time"))
    p.set_defaults(fn=cmd_history)
    p = common(sub.add_parser("front", help="leading front position and speed"))
    p.add_argument("--field", default="p", help="field that defines the front (default p)")
    p.add_argument("--axis", default="x", choices=["x", "y", "z"], help="direction of travel")
    p.add_argument("--threshold", type=float, help="front = cells above this value")
    p.add_argument("--rise", type=float, default=1.2,
                   help="threshold as a multiple of the far-end value at the first time (default 1.2)")
    p.add_argument("--window", type=float, default=0.5,
                   help="fraction of the outputs skipped before the speed fit (default 0.5)")
    p.add_argument("--cj", action="store_true",
                   help="also compute D_CJ of the far-end mixture and print the ratio")
    p.set_defaults(fn=cmd_front)
    p = common(sub.add_parser("probe", help="time series at a point"))
    p.add_argument("--at", required=True, help="x,y,z of the point")
    p.add_argument("--fields", help="comma list (default p,T,Umag)")
    p.set_defaults(fn=cmd_probe)
    p = common(sub.add_parser("profile", help="values along a line at one time"), False)
    p.add_argument("--from", dest="start", required=True, help="x,y,z of the start")
    p.add_argument("--to", dest="end", required=True, help="x,y,z of the end")
    p.add_argument("--time", default="latest")
    p.add_argument("--fields", help="comma list (default p,T,Umag)")
    p.add_argument("-n", type=int, default=200, help="number of points (default 200)")
    p.set_defaults(fn=cmd_profile)
    p = common(sub.add_parser("integrals", help="mass, momentum, kinetic energy, species masses"))
    p.add_argument("--species", action="store_true", help="also the mass of every species")
    p.set_defaults(fn=cmd_integrals)
    p = common(sub.add_parser("thrust", help="thrust, impulse and Isp from the pressure on wall patches"))
    p.add_argument("--patches", required=True, help="comma list of wall patches that carry the engine thrust (e.g. head,convWall,bellWall)")
    p.add_argument("--p0", type=float, default=101325.0, help="ambient pressure acting on the outside [Pa] (default 101325)")
    p.add_argument("--exhaust", default="x", choices=["x", "y", "z"], help="axis along which the gas leaves (default x); thrust points the other way")
    p.add_argument("--reverse", action="store_true", help="the gas leaves towards the NEGATIVE direction of --exhaust")
    p.add_argument("--scale", type=float, default=1.0, help="multiplier for the forces (half-section model: 2; depth H of a 2-D mesh of thickness t: H / t)")
    p.add_argument("--charge-mass", type=float, help="propellant mass [kg] for Isp (default: the mass in the mesh at the first time x --scale)")
    p.add_argument("--fuel", help="fuel species (comma list): also the fuel-only Isp")
    p.set_defaults(fn=cmd_thrust)
    p = common(sub.add_parser("csv", help="export every cell of one time"), False)
    p.add_argument("--time", default="latest")
    p.add_argument("--fields", help="comma list (default: all scalar fields)")
    p.add_argument("-o", "--output", help="output file (default cells_<time>.csv)")
    p.set_defaults(fn=cmd_csv)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        return args.fn(Case(args.case), args)
    except NativeFoamError as e:
        sys.stderr.write("nativefoam post: error: %s\n" % e)
        return 2
