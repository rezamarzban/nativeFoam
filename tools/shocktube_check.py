#!/usr/bin/env python3
"""Compare the output of examples/shocktube_air with the exact Riemann solution.

    python3 tools/shocktube_check.py examples/shocktube_air/foam            # latest time
    python3 tools/shocktube_check.py examples/shocktube_air/foam 6e-04 --csv profile.csv

Reads <case>/<time>/{p,T,rho,U} (ASCII), assumes the cells run along x in order (true for the
tube meshes written by nativeFoam: x = (i + 0.5) * L / N) and prints measured vs exact positions
and plateau values.  Standard library only.  Defaults describe the shipped example.
"""
import argparse
import math
import os
import re
import sys


def read_field(path):
    """internalField of a volScalarField/volVectorField as a list (floats or 3-tuples)."""
    with open(path) as f:
        text = f.read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if m:
        raise SystemExit("%s is 'uniform': nothing to compare" % path)
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(", text)
    if not m:
        raise SystemExit("cannot find a nonuniform internalField in %s" % path)
    kind, n = m.group(1), int(m.group(2))
    body = text[m.end():]
    if kind == "scalar":
        vals = [float(v) for v in body.split(")")[0].split()[:n]]
    else:
        vals = [tuple(float(c) for c in g.split())
                for g in re.findall(r"\(([^()]+)\)", body)[:n]]
    if len(vals) != n:
        raise SystemExit("%s: expected %d values, read %d" % (path, n, len(vals)))
    return vals


class Exact(object):
    """Exact Riemann solution of a 1-D shock tube for a calorically perfect gas."""

    def __init__(self, pl, tl, pr, tr, x0, t, gamma, rgas):
        g = self.g = gamma
        self.R, self.x0, self.t = rgas, x0, t
        self.pl, self.pr = pl, pr
        self.rl, self.rr = pl / (rgas * tl), pr / (rgas * tr)
        self.cl, self.cr = math.sqrt(g * pl / self.rl), math.sqrt(g * pr / self.rr)

        def f(p, rk, pk, ck):
            if p > pk:
                return (p - pk) * math.sqrt(2 / ((g + 1) * rk) / (p + (g - 1) / (g + 1) * pk))
            return 2 * ck / (g - 1) * ((p / pk) ** ((g - 1) / (2 * g)) - 1)
        lo, hi = min(pl, pr), max(pl, pr)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid, self.rl, pl, self.cl) + f(mid, self.rr, pr, self.cr) > 0:
                hi = mid
            else:
                lo = mid
        self.ps = 0.5 * (lo + hi)
        self.us = 0.5 * (f(self.ps, self.rr, pr, self.cr) - f(self.ps, self.rl, pl, self.cl))
        self.rsr = self.rr * ((self.ps / pr + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * self.ps / pr + 1))
        self.rsl = self.rl * (self.ps / pl) ** (1 / g)
        self.csl = math.sqrt(g * self.ps / self.rsl)
        self.shock_speed = self.us * self.rsr / (self.rsr - self.rr)
        self.x_head = x0 - self.cl * t
        self.x_tail = x0 + (self.us - self.csl) * t
        self.x_contact = x0 + self.us * t
        self.x_shock = x0 + self.shock_speed * t
        self.Tsl, self.Tsr = self.ps / (self.rsl * rgas), self.ps / (self.rsr * rgas)

    def at(self, x):
        """(p, T, rho, u) at x."""
        g, t = self.g, self.t
        if x < self.x_head:
            p, r, u = self.pl, self.rl, 0.0
        elif x < self.x_tail:
            u = 2 / (g + 1) * (self.cl + (x - self.x0) / t)
            c = self.cl - (g - 1) / 2 * u
            r = self.rl * (c / self.cl) ** (2 / (g - 1))
            p = self.pl * (c / self.cl) ** (2 * g / (g - 1))
        elif x < self.x_contact:
            p, r, u = self.ps, self.rsl, self.us
        elif x < self.x_shock:
            p, r, u = self.ps, self.rsr, self.us
        else:
            p, r, u = self.pr, self.rr, 0.0
        return p, p / (r * self.R), r, u


def crossing(xs, ys, level, start, stop, direction):
    """First x in [start, stop] where ys crosses level (direction +1 rising, -1 falling), interpolated."""
    for i in range(len(xs) - 1):
        if xs[i] < start or xs[i + 1] > stop:
            continue
        a, b = ys[i] - level, ys[i + 1] - level
        if (direction > 0 and a < 0 <= b) or (direction < 0 and a > 0 >= b):
            return xs[i] + (xs[i + 1] - xs[i]) * a / (a - b)
    return None


def mean_between(xs, ys, x1, x2):
    v = [y for x, y in zip(xs, ys) if x1 <= x <= x2]
    return sum(v) / len(v) if v else None


def latest_time(case):
    times = []
    for d in os.listdir(case):
        try:
            times.append((float(d), d))
        except ValueError:
            pass
    if not times:
        raise SystemExit("no time directories in %s" % case)
    return max(times)[1]


def check(case, tdir=None, length=1.0, pl=1e5, tl=348.4, pr=1e4, tr=278.7, x0=0.5,
          gamma=1.4, molar_mass=0.21 * 31.998 + 0.79 * 28.014, csv=None, out=sys.stdout):
    tdir = tdir or latest_time(case)
    t = float(tdir)
    p = read_field(os.path.join(case, tdir, "p"))
    T = read_field(os.path.join(case, tdir, "T"))
    rho = read_field(os.path.join(case, tdir, "rho"))
    U = [v[0] for v in read_field(os.path.join(case, tdir, "U"))]
    n = len(p)
    xs = [(i + 0.5) * length / n for i in range(n)]
    ex = Exact(pl, tl, pr, tr, x0, t, gamma, 8314.462 / molar_mass)
    dx = length / n

    shock = crossing(xs, p, 0.5 * (ex.ps + pr), ex.x_contact, length, -1)
    contact = crossing(xs, rho, 0.5 * (ex.rsl + ex.rsr), ex.x_tail, ex.x_shock - 5 * dx, -1)
    head = crossing(xs, p, 0.99 * pl, 0.0, x0, -1)
    rows = [("rarefaction head x [m]", ex.x_head, head),
            ("contact x [m]", ex.x_contact, contact),
            ("shock x [m]", ex.x_shock, shock)]
    if contact is not None and shock is not None:
        w = 0.03 * length
        rows += [("p between contact and shock [Pa]", ex.ps, mean_between(xs, p, contact + w, shock - w)),
                 ("u between contact and shock [m/s]", ex.us, mean_between(xs, U, contact + w, shock - w)),
                 ("T left of contact [K]", ex.Tsl, mean_between(xs, T, ex.x_tail + w, contact - w)),
                 ("T right of contact [K]", ex.Tsr, mean_between(xs, T, contact + w, shock - w)),
                 ("rho left of contact [kg/m3]", ex.rsl, mean_between(xs, rho, ex.x_tail + w, contact - w)),
                 ("rho right of contact [kg/m3]", ex.rsr, mean_between(xs, rho, contact + w, shock - w))]
    out.write("%s  t = %g s  (%d cells, dx = %.3g m, exact: gamma %.2f)\n" % (case, t, n, dx, gamma))
    out.write("%-38s %12s %12s %9s\n" % ("quantity", "exact", "measured", "diff"))
    worst, ok = 0.0, True
    for name, e, m in rows:
        if m is None:
            out.write("%-38s %12.5g %12s\n" % (name, e, "not found"))
            ok = False
            continue
        if name.endswith("x [m]"):
            d = (m - e) / dx
            out.write("%-38s %12.5g %12.5g %7.1f cells\n" % (name, e, m, d))
            tol_ok = abs(d) <= 8
        else:
            d = (m - e) / e * 100
            out.write("%-38s %12.5g %12.5g %8.2f %%\n" % (name, e, m, d))
            tol_ok = abs(d) <= 3
        ok = ok and tol_ok
        worst = max(worst, abs(d))
    out.write("min/max p = %.6g, %.6g   min/max T = %.6g, %.6g\n" % (min(p), max(p), min(T), max(T)))
    out.write("%s\n" % ("OK: positions within 8 cells and plateaus within 3 % of the exact solution"
                        if ok else "CHECK: some values are outside 8 cells / 3 % (see the table)"))
    if csv:
        with open(csv, "w") as f:
            f.write("x,p,T,rho,U,p_exact,T_exact,rho_exact,U_exact\n")
            for i, x in enumerate(xs):
                e = ex.at(x)
                f.write("%.6g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n"
                        % ((x, p[i], T[i], rho[i], U[i]) + e))
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("case", help="the generated case directory (contains the time directories)")
    ap.add_argument("time", nargs="?", help="time directory name (default: the latest)")
    ap.add_argument("--length", type=float, default=1.0, help="tube length [m] (default 1)")
    ap.add_argument("--csv", help="also write x, numerical and exact profiles to this file")
    a = ap.parse_args(argv)
    return 0 if check(a.case, a.time, a.length, csv=a.csv) else 1


if __name__ == "__main__":
    sys.exit(main())
