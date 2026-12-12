"""Flammability limits (LEL / UEL) of fuel-air mixtures: Le Chatelier's rule, Jones's rule of thumb, and the temperature and
pressure corrections of Burgess-Wheeler / Zabetakis.  Used by `nativefoam calc flammability` and by `calc mixing`.

All limits are volume (= mole) per cent of fuel in the fuel + air mixture, for air at 25 C and 1 atm unless corrected.  They are
screening values from handbook data and textbook correlations, not a substitute for a tested limit of your mixture.
Standard library only.
"""
import math

from . import NativeFoamError

# Typical lower / upper flammability limits in air, vol %, 25 C, 1 atm (handbook values: NFPA 325, Zabetakis 1965, Coward & Jones 1952).
FLAMMABILITY = {
    "H2": (4.0, 75.0), "CH4": (5.0, 15.0), "C2H6": (3.0, 12.4), "C3H8": (2.1, 9.5), "C2H4": (2.7, 36.0),
    "C2H2": (2.5, 100.0), "CO": (12.5, 74.0), "NH3": (15.0, 28.0), "CH3OH": (6.0, 36.0),
}
P_ATM = 101325.0
RU = 8314.462618
CAL = 4184.0                    # J per kcal
O2_IN_AIR = 0.21


def limits_of(fuel):
    """(LEL, UEL) of a fuel species in air [vol %]; None if it is not tabulated."""
    return FLAMMABILITY.get(fuel)


def stoichiometric_percent(nO2_per_fuel, o2_in_air=O2_IN_AIR):
    """Stoichiometric fuel concentration in air, vol %: 100 / (1 + nO2 / 0.21)."""
    return 100.0 / (1.0 + nO2_per_fuel / o2_in_air)


def jones_limits(cst):
    """Jones (1938) rules of thumb for hydrocarbons: LEL = 0.55 C_st, UEL = 3.5 C_st (vol %)."""
    return 0.55 * cst, 3.5 * cst


def le_chatelier(fractions, limits):
    """Mixture limit by Le Chatelier's rule: 1/L = sum(y_i / L_i), y_i the mole fractions of the combustibles (normalised here)."""
    tot = float(sum(fractions.values()))
    if tot <= 0.0:
        raise NativeFoamError("no combustible in the mixture")
    return 1.0 / sum((y / tot) / limits[k] for k, y in fractions.items())


def limits_at_temperature(lel, uel, dHc_kcal_mol, T_C):
    """Zabetakis (1965) / Burgess-Wheeler temperature correction, reference 25 C, limits in vol %:
    LEL_T = LEL - 0.75 (T - 25)/dHc,  UEL_T = UEL + 0.75 (T - 25)/dHc,  dHc the net heat of combustion in kcal/mol, T in C.
    (It follows from a constant limit-mixture heat release and a mean heat capacity of 7.5 cal/(mol K) of the gas: 100 x 0.0075 = 0.75;
    for hydrocarbons it gives about -7e-4 (T - 25) of the LEL per K.)  A linear rule: use it for moderate temperature changes."""
    f = 0.75 * (T_C - 25.0) / dHc_kcal_mol
    return lel - f, uel + f


def uel_at_pressure(uel, p_MPa):
    """Zabetakis pressure correction of the upper limit: UEL_p = UEL + 20.6 (log10 p + 1), p in MPa absolute (hydrocarbons, p > 0.1 MPa)."""
    return uel + 20.6 * (math.log10(p_MPa) + 1.0)


def heat_of_combustion(fuel, mech_names=("GRI30", "NH3-33")):
    """Net (lower) heat of combustion of one fuel species [J/mol] at 298.15 K to CO2, H2O(g), N2, from the NASA data of the first built-in
    mechanism that holds the fuel and its products.  Returns (value, mechanism name)."""
    from . import mechanism as M
    from . import thermo as TH
    for name in mech_names:
        mech = M.load(name)
        if fuel not in mech.species:
            continue
        elems = mech.elements(fuel)
        need = ["O2", "H2O", "N2"] + (["CO2"] if elems.get("C") else [])
        if any(n not in mech.species for n in need):
            continue
        th = TH.Thermo(mech)

        def h(n):                    # J/mol at 298.15 K
            return th.sp[th.index[n]].h_RT(298.15) * TH.RU * 298.15 / 1000.0
        a, b, c, d = elems.get("C", 0), elems.get("H", 0), elems.get("N", 0), elems.get("O", 0)
        nO2 = a + b / 4.0 - d / 2.0
        prods = b / 2.0 * h("H2O") + c / 2.0 * h("N2") + (a * h("CO2") if a else 0.0)
        return h(fuel) + nO2 * h("O2") - prods, name
    raise NativeFoamError("cannot compute the heat of combustion of %s: not in the built-in mechanisms" % fuel)


def flammability(mole, nO2_of, T=298.15, p=P_ATM):
    """Flammable range of a mixture given by mole fractions `mole` (any units; the oxidiser may be present).

    `nO2_of(species)` gives the O2 moles needed per mole of a fuel species.  Returns a dict: the combustible mole fractions,
    their vol % in the mixture, Le Chatelier limits at 25 C, Jones limits, the corrected limits at (T, p) and the verdict."""
    fuels = dict((k, v) for k, v in mole.items() if k in FLAMMABILITY and v > 0.0)
    total = float(sum(mole.values()))
    out = {"fuels": fuels, "fuel_percent": 100.0 * sum(fuels.values()) / total if total > 0 else 0.0}
    if not fuels:
        out["error"] = "no fuel with tabulated limits (%s) in the mixture" % " ".join(sorted(FLAMMABILITY))
        return out
    lel = le_chatelier(fuels, dict((k, FLAMMABILITY[k][0]) for k in fuels))
    uel = le_chatelier(fuels, dict((k, FLAMMABILITY[k][1]) for k in fuels))
    tot = sum(fuels.values())
    nO2 = sum(y / tot * nO2_of(k) for k, y in fuels.items())
    cst = stoichiometric_percent(nO2)
    dHc = sum(y / tot * heat_of_combustion(k)[0] for k, y in fuels.items()) / CAL              # J/mol -> kcal/mol
    corrected = abs(T - 298.15) > 2.5            # 300 K, the default state of the calculators, counts as the 25 C reference
    lo, hi = limits_at_temperature(lel, uel, dHc, T - 273.15) if corrected else (lel, uel)
    if p > 1.01 * P_ATM:
        hi = uel_at_pressure(hi, p / 1e6)
    lo, hi = max(lo, 0.0), min(hi, 100.0)
    out.update(lel25=lel, uel25=uel, cst=cst, nO2=nO2, jones=jones_limits(cst), dHc_kcal=dHc, lel=lo, uel=hi, corrected=corrected)
    out["inside"] = lo <= out["fuel_percent"] <= hi
    return out
