#!/usr/bin/env python3
"""Convert a Cantera mechanism (YAML) into the three OpenFOAM files nativeFoam reads: species.foam, reactions.foam, thermo.foam.

    pip install cantera                                   # only this tool needs it, nativeFoam itself does not
    python3 tools/cantera_to_foam.py gri30_highT.yaml nativefoam/data/mechanisms/GRI30 --rename "CH2(S)=CH2S"

What is written (the format of the shipped NH3-33 files, which come from OpenFOAM's chemkinToFoam):
  species.foam    the species names, in the order of the YAML file
  thermo.foam     per species: molWeight, NASA-7 janaf coefficients, elements, and a transport block:
                  Sutherland constants As, Ts (fitted by least squares to the Cantera viscosity, 300-3000 K, mu = As sqrt(T)/(1+Ts/T))
                  and the four polynomial fits of the shipped files (muLogCoeffs, muCoeffs, kappaLogCoeffs, kappaCoeffs; degree 3,
                  fitted over 300-3000 K to the Cantera viscosity and thermal conductivity of the pure species)
  reactions.foam  Arrhenius and third-body (reversible / irreversible), Lindemann and Troe fall-off reactions with the rate constants in
                  kmol, m3, s (what OpenFOAM uses) and Ta = Ea/R; third-body and fall-off efficiency lists cover all species

Species names that OpenFOAM-style dictionaries cannot hold in nativeFoam's parser (parentheses) are renamed with --rename
OLD=NEW (repeatable).  Reactions with explicit orders, negative pre-exponential factors, or types other than the four above are
refused rather than converted wrongly.
"""
import argparse
import math
import os
import sys

import numpy as np

import cantera as ct

R_KMOL = 8314.462618            # J/(kmol K), the value of Cantera's gas constant
TRANSPORT_T = np.linspace(300.0, 3000.0, 28)
HIGH_FALLBACK = 4.503599627e15  # what chemkinToFoam writes for an absent Troe T** (exp(-T**/T) -> 0)


def g(x):
    return repr(float(x)) if float(x) != int(float(x)) or abs(float(x)) >= 1e15 else str(int(float(x)))


def num(x):
    return "%.10g" % float(x)


def fit_transport(sol, name):
    """-> (As, Ts, mu log fit, mu poly fit, kappa log fit, kappa poly fit) for the pure species."""
    mu, kap = [], []
    for T in TRANSPORT_T:
        sol.TPX = T, 1e5, {name: 1.0}
        mu.append(sol.viscosity)
        kap.append(sol.thermal_conductivity)
    mu, kap = np.array(mu), np.array(kap)
    # Sutherland: sqrt(T)/mu = 1/As + (Ts/As) / T  (linear in 1/T)
    inv = 1.0 / TRANSPORT_T
    b, a = np.polyfit(inv, np.sqrt(TRANSPORT_T) / mu, 1)
    As, Ts = 1.0 / a, b / a
    lnT = np.log(TRANSPORT_T)
    mu_log = np.polyfit(lnT, np.log(mu), 3)[::-1]
    kap_log = np.polyfit(lnT, np.log(kap), 3)[::-1]
    mu_poly = np.polyfit(TRANSPORT_T, mu, 3)[::-1]
    kap_poly = np.polyfit(TRANSPORT_T, kap, 3)[::-1]
    return As, Ts, mu_log, mu_poly, kap_log, kap_poly


def coeff8(c):
    return " ".join(num(v) for v in list(c) + [0.0] * (8 - len(c)))


def thermo_text(sol, names, rename):
    out = []
    for sp in sol.species():
        nm = rename.get(sp.name, sp.name)
        th = sp.thermo
        if type(th).__name__ != "NasaPoly2":
            raise SystemExit("species %s: only NASA-7 (two temperature ranges) is supported, found %s" % (sp.name, type(th).__name__))
        c = th.coeffs                                       # [Tmid, high a1..a7, low a1..a7]
        As, Ts, ml, mp, kl, kp = fit_transport(sol, sp.name)
        el = "".join("\t\t%s\t%s;\n" % (e, g(n)) for e, n in sp.composition.items())
        out.append(
            "%s\n{\n\tspecie\n\t{\n\t\tnMoles \t 1;\n\t\tmolWeight \t%s;\n\t}\n\n"
            "\tthermodynamics\n\t{\n\t\tTlow\t\t%s;\n\t\tThigh\t\t%s;\n\t\tTcommon\t\t%s;\n"
            "\t\tlowCpCoeffs\t(\t%s  );\n\t\thighCpCoeffs\t(\t%s  );\n\t}\n\n"
            "\ttransport \n\t{\n\t\tAs\t%s;\n\t\tTs\t%s;\n\t\tmuLogCoeffs<8>\t(\t%s  );\n\t\tmuCoeffs<8>\t(\t%s  );\n"
            "\t\tkappaLogCoeffs<8>\t(\t%s  );\n\t\tkappaCoeffs<8>\t(\t%s  );\n\t}\n\n"
            "\telements\n\t{\n%s\t}\n}\n\n" % (
                nm, num(sp.molecular_weight), g(th.min_temp), g(th.max_temp), g(c[0]),
                " ".join(num(v) for v in c[8:15]), " ".join(num(v) for v in c[1:8]),
                num(As), num(Ts), coeff8(ml), coeff8(mp), coeff8(kl), coeff8(kp), el))
    return "".join(out)


def eq_text(rxn, rename):
    def side(d):
        terms = []
        for s, n in d.items():
            if abs(n - round(n)) > 1e-12:
                raise SystemExit("reaction %s: non-integer stoichiometric coefficient" % rxn.equation)
            terms += [rename.get(s, s)] * int(round(n))
        return " + ".join(terms)
    return "%s = %s" % (side(rxn.reactants), side(rxn.products))


def arrhenius(rate, indent):
    if rate.pre_exponential_factor <= 0:
        raise SystemExit("negative or zero pre-exponential factor not supported")
    return ("%sA               %s;\n%sbeta            %s;\n%sTa              %s;\n" % (
        indent, num(rate.pre_exponential_factor), indent, num(rate.temperature_exponent), indent,
        num(rate.activation_energy / R_KMOL)))


def efficiencies(sol, rxn, rename, indent):
    tb = rxn.third_body
    default = tb.default_efficiency
    effs = tb.efficiencies
    pairs = "".join("(%s %s)\n" % (rename.get(n, n), num(effs.get(n, default))) for n in sol.species_names)
    return "%scoeffs          \n%d\n(\n%s)\n;\n" % (indent, sol.n_species, pairs)


def reactions_text(sol, rename):
    out = ["reactions\n{\n"]
    kinds = {}
    for i, rxn in enumerate(sol.reactions()):
        if getattr(rxn, "orders", None):
            raise SystemExit("reaction %s has explicit orders" % rxn.equation)
        head = "    un-named-reaction-%d\n    {\n" % i
        eq = "        reaction        \"%s\";\n" % eq_text(rxn, rename)
        rev = "reversible" if rxn.reversible else "irreversible"
        rtype = rxn.reaction_type
        if rtype.startswith("falloff"):
            rate = rxn.rate
            kind = type(rate).__name__
            if kind == "TroeRate":
                coeffs = list(rate.falloff_coeffs)
                a, t3, t1 = coeffs[:3]
                t2 = coeffs[3] if len(coeffs) > 3 else 0.0
                tss = HIGH_FALLBACK if abs(t2) < 1e-300 else t2
                f = ("        F\n        {\n            alpha           %s;\n            Tsss            %s;\n"
                     "            Ts              %s;\n            Tss             %s;\n        }\n" % (num(a), num(t3), num(t1), num(tss)))
                typ = "reversibleArrheniusTroeFallOff"
            elif kind == "LindemannRate":
                f = "        F\n        {\n        }\n"
                typ = "reversibleArrheniusLindemannFallOff"
            else:
                raise SystemExit("falloff type %s not supported" % kind)
            if not rxn.reversible:
                raise SystemExit("irreversible fall-off reaction %s not supported" % rxn.equation)
            out.append(head + "        type            %s;\n" % typ + eq
                       + "        k0\n        {\n" + arrhenius(rate.low_rate, "            ") + "        }\n"
                       + "        kInf\n        {\n" + arrhenius(rate.high_rate, "            ") + "        }\n"
                       + f + "        thirdBodyEfficiencies\n        {\n" + efficiencies(sol, rxn, rename, "            ")
                       + "        }\n    }\n")
        elif rtype == "three-body-Arrhenius":
            out.append(head + "        type            %sThirdBodyArrhenius;\n" % rev + eq + arrhenius(rxn.rate, "        ")
                       + efficiencies(sol, rxn, rename, "        ") + "    }\n")
        elif rtype == "Arrhenius":
            out.append(head + "        type            %sArrhenius;\n" % rev + eq + arrhenius(rxn.rate, "        ") + "    }\n")
        else:
            raise SystemExit("reaction %d (%s): type %s not supported" % (i, rxn.equation, rtype))
        kinds[rev + "/" + rtype] = kinds.get(rev + "/" + rtype, 0) + 1
    out.append("}\nTlow            200;\nThigh           6000;\n\n")
    return "".join(out), kinds


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("yaml", help="Cantera mechanism file (e.g. gri30_highT.yaml)")
    ap.add_argument("outdir", help="folder for species.foam, reactions.foam, thermo.foam")
    ap.add_argument("--rename", action="append", default=[], metavar="OLD=NEW")
    a = ap.parse_args(argv)
    rename = dict(r.split("=", 1) for r in a.rename)
    sol = ct.Solution(a.yaml)
    os.makedirs(a.outdir, exist_ok=True)
    names = [rename.get(n, n) for n in sol.species_names]
    with open(os.path.join(a.outdir, "species.foam"), "w") as f:
        f.write("species         \n%d \n( \n%s)\n;\n" % (len(names), "".join(n + " \n" for n in names)))
    with open(os.path.join(a.outdir, "thermo.foam"), "w") as f:
        f.write(thermo_text(sol, names, rename))
    text, kinds = reactions_text(sol, rename)
    with open(os.path.join(a.outdir, "reactions.foam"), "w") as f:
        f.write(text)
    print("%s: %d species, %d reactions (%s) -> %s" % (a.yaml, sol.n_species, sol.n_reactions, kinds, a.outdir))


if __name__ == "__main__":
    main(sys.argv[1:])
