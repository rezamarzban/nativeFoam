"""Reaction rates from OpenFOAM reaction files (``reactions.foam``).

Supported reaction types (what the shipped mechanism uses):
reversible/irreversible Arrhenius, ThirdBodyArrhenius, ArrheniusLindemannFallOff, ArrheniusTroeFallOff.
Concentrations are in kmol/m3 and A in the OpenFOAM units (m3, kmol, s), as in the solver.
"""
import math
import re

from . import NativeFoamError
from . import mechanism as M
from .thermo import RU, PSTD

_TYPE = re.compile(r"^(reversible|irreversible)(Arrhenius|ThirdBodyArrhenius|"
                   r"ArrheniusLindemannFallOff|ArrheniusTroeFallOff)$")
_TERM = re.compile(r"^\s*([0-9.]*)\s*([A-Za-z][^\s^]*?)(?:\^([0-9.eE+-]+))?\s*$")


def _scalars(text):
    return dict((k, float(v)) for k, v in re.findall(r"\b(\w+)\s+([-+0-9.eE]+)\s*;", text))


def _side(text, index):
    out = {}
    for term in text.split("+"):
        m = _TERM.match(term)
        if not m:
            raise NativeFoamError("cannot read reaction term '%s'" % term)
        coef = float(m.group(1)) if m.group(1) else 1.0
        sp = m.group(2)
        if sp not in index:
            raise NativeFoamError("reaction uses species '%s' which is not in the mechanism" % sp)
        exp = float(m.group(3)) if m.group(3) else coef
        c0, e0 = out.get(sp, (0.0, 0.0))
        out[sp] = (c0 + coef, e0 + exp)
    return out


class Reaction(object):
    pass


class Kinetics(object):
    def __init__(self, mech, thermo):
        self.th = thermo
        self.n = thermo.n
        idx = thermo.index
        self.reactions = []
        body = mech._reaction_body()
        for name, inner in M._blocks(body)[0]:
            blocks, rest = M._blocks(inner)
            top = dict((k, v) for k, v in re.findall(r"\b(\w+)\s+(\S+?)\s*;", rest))
            tm = _TYPE.match(top.get("type", ""))
            if not tm:
                raise NativeFoamError("reaction %s: type '%s' is not supported by the calculators "
                                      "(supported: reversible/irreversible Arrhenius, ThirdBody, "
                                      "Lindemann and Troe fall-off)" % (name, top.get("type")))
            eq = re.search(r'reaction\s+"([^"]+)"', rest).group(1)
            left, right = eq.split("=")
            r = Reaction()
            r.name, r.equation = name, eq
            r.reversible = tm.group(1) == "reversible"
            r.kind = tm.group(2)
            lf, rt = _side(left, idx), _side(right, idx)
            r.reac = [(idx[s], c, e) for s, (c, e) in lf.items()]
            r.prod = [(idx[s], c, e) for s, (c, e) in rt.items()]
            nu = {}
            for i, c, _ in r.reac:
                nu[i] = nu.get(i, 0.0) - c
            for i, c, _ in r.prod:
                nu[i] = nu.get(i, 0.0) + c
            r.nu = [(i, v) for i, v in nu.items() if v != 0.0]
            r.dnu = sum(v for _, v in r.nu)
            sub = dict(blocks)
            if r.kind in ("Arrhenius", "ThirdBodyArrhenius"):
                s = _scalars(rest)
                r.A, r.beta, r.Ta = s["A"], s["beta"], s["Ta"]
            else:
                k0, kinf = _scalars(sub["k0"]), _scalars(sub["kInf"])
                r.A0, r.b0, r.T0 = k0["A"], k0["beta"], k0["Ta"]
                r.A, r.beta, r.Ta = kinf["A"], kinf["beta"], kinf["Ta"]
                f = _scalars(sub["F"]) if "F" in sub else {}
                if f and not all(k in f for k in ("alpha", "Tsss", "Ts", "Tss")):
                    raise NativeFoamError("reaction %s: Troe block needs alpha, Tsss, Ts and Tss" % name)
                r.troe = f or None          # empty F {} = Lindemann
            r.eff = None
            holder = None
            if r.kind == "ThirdBodyArrhenius":
                holder = rest
            elif r.kind.endswith("FallOff"):
                holder = sub["thirdBodyEfficiencies"]
            if holder is not None:
                eff = [1.0] * thermo.n
                m = M._EFF.search(holder)
                if m:
                    for sp, v in M._PAIR.findall(m.group(2)):
                        if sp in idx:
                            eff[idx[sp]] = float(v)
                r.eff = eff
            self.reactions.append(r)

    def _kf(self, r, T, C):
        if r.kind == "Arrhenius":
            return r.A * T ** r.beta * math.exp(-r.Ta / T)
        M_ = sum(r.eff[i] * C[i] for i in range(self.n))
        if r.kind == "ThirdBodyArrhenius":
            return M_ * r.A * T ** r.beta * math.exp(-r.Ta / T)
        k0 = r.A0 * T ** r.b0 * math.exp(-r.T0 / T)
        kinf = r.A * T ** r.beta * math.exp(-r.Ta / T)
        pr = k0 * M_ / kinf
        F = 1.0
        if r.troe is not None:
            t = r.troe
            fc = (1 - t["alpha"]) * math.exp(-T / t["Tsss"]) + t["alpha"] * math.exp(-T / t["Ts"]) \
                + math.exp(-t["Tss"] / T)
            lfc = math.log10(max(fc, 1e-300))
            c = -0.4 - 0.67 * lfc
            n = 0.75 - 1.27 * lfc
            lpr = math.log10(max(pr, 1e-300))
            F = 10.0 ** (lfc / (1.0 + ((lpr + c) / (n - 0.14 * (lpr + c))) ** 2))
        return kinf * (pr / (1.0 + pr)) * F

    def Kc(self, r, T, g):
        """Equilibrium constant in concentration units [kmol/m3]^dnu; g = g_i/RT of all species."""
        dg = sum(v * g[i] for i, v in r.nu)
        return math.exp(-dg) * (PSTD / (RU * T)) ** r.dnu

    def production_rates(self, T, C):
        """Net molar production rates [kmol/(m3 s)] for concentrations C [kmol/m3] at T."""
        g = [s.g_RT(T) for s in self.th.sp]
        w = [0.0] * self.n
        for r in self.reactions:
            kf = self._kf(r, T, C)
            q = kf
            for i, _, e in r.reac:
                ci = C[i]
                q *= ci ** e if e != 1.0 else ci
            if r.reversible:
                kr = kf / self.Kc(r, T, g)
                qr = kr
                for i, _, e in r.prod:
                    ci = C[i]
                    qr *= ci ** e if e != 1.0 else ci
                q -= qr
            for i, v in r.nu:
                w[i] += v * q
        return w

    def mass_rates(self, T, rho, Y):
        """d(Y_i)/dt due to chemistry [1/s] at density rho, temperature T."""
        C = [rho * Y[i] / self.th.W[i] for i in range(self.n)]
        w = self.production_rates(T, C)
        return [w[i] * self.th.W[i] / rho for i in range(self.n)]
