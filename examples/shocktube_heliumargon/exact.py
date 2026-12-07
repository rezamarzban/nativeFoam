#!/usr/bin/env python3
"""Exact Riemann solution of the helium/argon shock tube of this example (pure standard library).

    python3 examples/shocktube_heliumargon/exact.py                 # table of the waves at t = 4e-4 s
    python3 examples/shocktube_heliumargon/exact.py 2e-4            # another time
    python3 examples/shocktube_heliumargon/exact.py 4e-4 --csv exact.csv     # x, p, T, rho, Ux in the cell centres

Both gases are monatomic (gamma = 5/3), so the classical single-gamma Riemann solution holds; only the
gas constant differs left and right of the contact (He: R = Ru/4.0026, Ar: R = Ru/39.948).  The initial
states are those of case.py: helium 1e6 Pa / 300 K for x < 0.5 m, argon 1e5 Pa / 300 K for x > 0.5 m.
Compare with the solver output, e.g.
    python3 bin/nativefoam post profile examples/shocktube_heliumargon/foam --time 4e-04 \
        --from 0,0.01,0 --to 1,0.01,0 --fields p,T,rho,Ux -n 100 --csv numerical.csv
"""
import math
import sys

RU = 8314.462          # J/(kmol K)
G = 5.0 / 3.0
R_HE = RU / 4.002602
R_AR = RU / 39.948
X0, LENGTH, NCELLS = 0.5, 1.0, 500
PL, TL, PR, TR = 1e6, 300.0, 1e5, 300.0


def solve(t):
    rl, rr = PL / (R_HE * TL), PR / (R_AR * TR)
    cl, cr = math.sqrt(G * PL / rl), math.sqrt(G * PR / rr)

    def f(p, pk, rk, ck):
        if p > pk:
            return (p - pk) * math.sqrt(2 / ((G + 1) * rk) / (p + (G - 1) / (G + 1) * pk))
        return 2 * ck / (G - 1) * ((p / pk) ** ((G - 1) / (2 * G)) - 1)
    lo, hi = PR, PL
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid, PL, rl, cl) + f(mid, PR, rr, cr) > 0:
            hi = mid
        else:
            lo = mid
    ps = 0.5 * (lo + hi)
    us = 0.5 * (f(ps, PR, rr, cr) - f(ps, PL, rl, cl))
    rsr = rr * ((ps / PR + (G - 1) / (G + 1)) / ((G - 1) / (G + 1) * ps / PR + 1))
    rsl = rl * (ps / PL) ** (1 / G)
    s_shock = us * rsr / (rsr - rr)
    csl = math.sqrt(G * ps / rsl)
    return dict(rl=rl, rr=rr, cl=cl, cr=cr, ps=ps, us=us, rsl=rsl, rsr=rsr, s_shock=s_shock,
                head=X0 - cl * t, tail=X0 + (us - csl) * t, contact=X0 + us * t, shock=X0 + s_shock * t, t=t)


def at(s, x):
    """(p, T, rho, u) at position x."""
    t = s["t"]
    xi = (x - X0) / t
    if xi < -s["cl"]:
        return PL, TL, s["rl"], 0.0
    if x < s["tail"]:                                    # inside the rarefaction fan (helium)
        u = 2 / (G + 1) * (s["cl"] + xi)
        c = s["cl"] - (G - 1) / 2 * u
        p = PL * (c / s["cl"]) ** (2 * G / (G - 1))
        rho = G * p / (c * c)
        return p, p / (rho * R_HE), rho, u
    if x < s["contact"]:
        return s["ps"], s["ps"] / (s["rsl"] * R_HE), s["rsl"], s["us"]
    if x < s["shock"]:
        return s["ps"], s["ps"] / (s["rsr"] * R_AR), s["rsr"], s["us"]
    return PR, TR, s["rr"], 0.0


def main(argv):
    csv = None
    args = list(argv)
    if "--csv" in args:
        i = args.index("--csv")
        csv = args[i + 1]
        del args[i:i + 2]
    t = float(args[0]) if args else 4e-4
    s = solve(t)
    print("exact solution at t = %g s (He 1e6 Pa / 300 K | Ar 1e5 Pa / 300 K, gamma = 5/3)" % t)
    print("  p*  between rarefaction and shock : %.4g Pa" % s["ps"])
    print("  u*  (contact and gas velocity)    : %.4g m/s" % s["us"])
    print("  shock speed                       : %.4g m/s (Mach %.3f in argon)" % (s["s_shock"], s["s_shock"] / s["cr"]))
    print("  rarefaction head / tail           : x = %.4f m / %.4f m" % (s["head"], s["tail"]))
    print("  contact discontinuity             : x = %.4f m" % s["contact"])
    print("  shock                             : x = %.4f m" % s["shock"])
    print("  rho left of / right of the contact: %.4g / %.4g kg/m3 (He / Ar)" % (s["rsl"], s["rsr"]))
    print("  T   left of / right of the contact: %.4g / %.4g K" % (s["ps"] / (s["rsl"] * R_HE), s["ps"] / (s["rsr"] * R_AR)))
    if s["head"] < 0.0 or s["shock"] > LENGTH:
        print("  WARNING: a wave has reached the end of the tube at this time; the formulas no longer apply")
    if csv:
        with open(csv, "w") as f:
            f.write("x,p,T,rho,Ux\n")
            for i in range(NCELLS):
                x = (i + 0.5) * LENGTH / NCELLS
                f.write("%.6g,%.6g,%.6g,%.6g,%.6g\n" % ((x,) + at(s, x)))
        print("wrote %s" % csv)


if __name__ == "__main__":
    main(sys.argv[1:])
