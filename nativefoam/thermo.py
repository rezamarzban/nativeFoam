"""Thermodynamics of an ideal-gas mixture from OpenFOAM 'janaf' (NASA-7) data.

Uses exactly the numbers of ``constant/foam/thermo.foam``: lowCpCoeffs / highCpCoeffs are the NASA-7
coefficients a0..a6 (Cp/R polynomial, a5 = H/R offset in K, a6 = S/R offset), the standard state is
1e5 Pa as in OpenFOAM, enthalpies are *absolute* (include the heat of formation).
Units: SI per kg unless the name ends in ``_mol`` (per kmol).
"""
import math
import re

from . import NativeFoamError

RU = 8314.462618          # J/(kmol K)  OpenFOAM-8 RR
PSTD = 1.0e5              # Pa          OpenFOAM standard pressure


class Species(object):
    def __init__(self, name, text):
        self.name = name

        def num(key):
            m = re.search(r"\b%s\s+([-+0-9.eE]+)\s*;" % key, text)
            if not m:
                raise NativeFoamError("species %s: no '%s' in the thermo file" % (name, key))
            return float(m.group(1))

        def vec(key):
            m = re.search(r"%s\s*\(([^)]*)\)" % key, text)
            v = [float(x) for x in m.group(1).split()] if m else []
            if len(v) != 7:
                raise NativeFoamError("species %s: %s must hold 7 NASA coefficients" % (name, key))
            return v
        self.W = num("molWeight")
        self.tlow, self.thigh, self.tcommon = num("Tlow"), num("Thigh"), num("Tcommon")
        self.lo, self.hi = vec("lowCpCoeffs"), vec("highCpCoeffs")
        self.elements = {}
        em = re.search(r"elements\s*\{([^}]*)\}", text)
        if em:
            for e, c in re.findall(r"(\w+)\s+([0-9.]+)\s*;", em.group(1)):
                self.elements[e.upper()] = float(c)

    def _c(self, T):
        return self.lo if T < self.tcommon else self.hi

    def cp_R(self, T):
        a = self._c(T)
        return a[0] + T * (a[1] + T * (a[2] + T * (a[3] + T * a[4])))

    def h_RT(self, T):
        a = self._c(T)
        return a[0] + T * (a[1] / 2 + T * (a[2] / 3 + T * (a[3] / 4 + T * a[4] / 5))) + a[5] / T

    def s_R(self, T):
        a = self._c(T)
        return a[0] * math.log(T) + T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * a[4] / 4))) + a[6]

    def g_RT(self, T):
        return self.h_RT(T) - self.s_R(T)


class Thermo(object):
    """All species of a mechanism; mixture functions take mass fractions Y (list in species order)."""

    def __init__(self, mech):
        self.names = list(mech.species)
        self.index = dict((s, i) for i, s in enumerate(self.names))
        self.sp = [Species(s, mech.thermo[s]) for s in self.names]
        self.W = [s.W for s in self.sp]
        self.n = len(self.names)
        self.elements = sorted(set(e for s in self.sp for e in s.elements))

    # ---- composition conversions
    def X_to_Y(self, X):
        m = [X[i] * self.W[i] for i in range(self.n)]
        t = sum(m)
        return [v / t for v in m]

    def Y_to_X(self, Y):
        n = [Y[i] / self.W[i] for i in range(self.n)]
        t = sum(n)
        return [v / t for v in n]

    def dict_to_Y(self, mole):
        for s in mole:
            if s not in self.index:
                raise NativeFoamError("species '%s' is not in the mechanism (%s)"
                                      % (s, " ".join(self.names)))
        X = [float(mole.get(s, 0.0)) for s in self.names]
        if sum(X) <= 0:
            raise NativeFoamError("composition must be positive")
        return self.X_to_Y(X)

    def mean_W(self, Y):
        return 1.0 / sum(Y[i] / self.W[i] for i in range(self.n))

    def R_mix(self, Y):
        return RU / self.mean_W(Y)

    # ---- mass-based mixture properties
    def cp(self, T, Y):
        return RU * sum(Y[i] * self.sp[i].cp_R(T) / self.W[i] for i in range(self.n) if Y[i] != 0.0)

    def h(self, T, Y):
        """Absolute enthalpy [J/kg]."""
        return RU * T * sum(Y[i] * self.sp[i].h_RT(T) / self.W[i] for i in range(self.n) if Y[i] != 0.0)

    def h_species(self, T):
        """Absolute enthalpy of every species [J/kg of that species]."""
        return [RU * T * self.sp[i].h_RT(T) / self.W[i] for i in range(self.n)]

    def hf(self, Y):
        """Chemical energy content: absolute enthalpy at 298.15 K [J/kg] (the elements are zero there)."""
        return self.h(298.15, Y)

    def cv(self, T, Y):
        return self.cp(T, Y) - self.R_mix(Y)

    def gamma(self, T, Y):
        cp = self.cp(T, Y)
        return cp / (cp - self.R_mix(Y))

    def sound_speed(self, T, Y):
        return math.sqrt(self.gamma(T, Y) * self.R_mix(Y) * T)

    def rho(self, T, p, Y):
        return p * self.mean_W(Y) / (RU * T)

    def T_from_h(self, h0, Y, T0=1000.0):
        """Temperature with absolute enthalpy h0 at fixed composition (Newton on cp)."""
        T = T0
        for _ in range(100):
            f = self.h(T, Y) - h0
            dT = -f / self.cp(T, Y)
            dT = max(-0.3 * T, min(0.3 * T, dT))
            T += dT
            if abs(dT) < 1e-9 * T:
                return T
        raise NativeFoamError("temperature iteration did not converge")
