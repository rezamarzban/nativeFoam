"""Rocket / pulse-detonation propulsion estimates for `nativefoam calc nozzle | rocket | oxfuel | pde` and `post thrust`.

* Ideal nozzle (constant gamma and R): the isentropic relations of the NASA "rocket thrust summary":
  choked mass flow, exit Mach from the area ratio, F = mdot V_e + (p_e - p_0) A_e.
* Real-gas nozzle: the expansion is done at constant entropy with the thermodynamic data of the mechanism, either with the
  composition **frozen** at the chamber state or in **shifting equilibrium** (Equilibrium.tp at every step).  The throat is
  the point of maximum mass flux, V = sqrt(2 (h_c - h)).
* Nozzle geometry (conical / 80 % bell), divergence efficiency, rocket equation, stoichiometric O/F by mass.

Units: SI.  Estimates for design studies, not validated engine performance.
"""
import math
import re

from . import NativeFoamError
from .linalg import brent
from .thermo import RU, PSTD

G0 = 9.80665                       # m/s2 (9.81 is also common: a 0.03 % difference in Isp)


# ------------------------------------------------------------------ ideal (constant gamma) nozzle
def _gexp(g):
    return (g + 1.0) / (2.0 * (g - 1.0))


def area_ratio(M, g):
    """A / A* of isentropic flow at Mach M."""
    t = (g + 1.0) / 2.0
    return t ** (-_gexp(g)) * (1.0 + (g - 1.0) / 2.0 * M * M) ** _gexp(g) / M


def mach_from_area_ratio(eps, g, supersonic=True):
    """Mach number at A/A* = eps on the supersonic (default) or subsonic branch (bisection on the monotonic branch)."""
    if eps < 1.0:
        raise NativeFoamError("area ratio must be >= 1")
    if eps == 1.0:
        return 1.0
    lo, hi = (1.0, 60.0) if supersonic else (1e-4, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        r = area_ratio(mid, g)
        if (r < eps) == supersonic:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def pressure_ratio(M, g):
    """p / p_t."""
    return (1.0 + (g - 1.0) / 2.0 * M * M) ** (-g / (g - 1.0))


def mach_from_pressure_ratio(pr, g):
    """Mach number at p / p_t = pr (< 1)."""
    if not 0.0 < pr < 1.0:
        raise NativeFoamError("pressure ratio p / p_t must lie between 0 and 1")
    return math.sqrt(2.0 / (g - 1.0) * (pr ** (-(g - 1.0) / g) - 1.0))


def characteristic_velocity(Tt, g, R):
    """c* = p_t A* / mdot = sqrt(R T_t / gamma) ((gamma + 1) / 2)^((gamma + 1) / (2 (gamma - 1)))."""
    return math.sqrt(R * Tt / g) * ((g + 1.0) / 2.0) ** _gexp(g)


def ideal_nozzle(pt, Tt, p0, g, R, eps=None, pe=None):
    """Ideal-gas nozzle.  Give the area ratio `eps` = Ae/A* or the exit pressure `pe`.  Returns a dict per unit throat area
    (A* = 1 m2): mdot [kg/s], Ve, Me, Te, pe, eps, F [N], CF, c*, Isp [s], Isp_vac [s], c_eff."""
    if not (g > 1.0 and pt > 0 and Tt > 0 and R > 0 and p0 >= 0):
        raise NativeFoamError("ideal nozzle: needs gamma > 1, p_t > 0, T_t > 0, R > 0 and p_0 >= 0")
    if eps is not None:
        Me = mach_from_area_ratio(eps, g)
        pe_ = pt * pressure_ratio(Me, g)
    elif pe is not None:
        if pe >= pt:
            raise NativeFoamError("exit pressure must be below the chamber pressure")
        Me = mach_from_pressure_ratio(pe / pt, g)
        pe_, eps = pe, area_ratio(Me, g)
    else:
        raise NativeFoamError("give the area ratio or the exit pressure")
    Te = Tt / (1.0 + (g - 1.0) / 2.0 * Me * Me)
    Ve = Me * math.sqrt(g * R * Te)
    cstar = characteristic_velocity(Tt, g, R)
    mdot = pt / cstar
    F = mdot * Ve + (pe_ - p0) * eps
    Fv = mdot * Ve + pe_ * eps
    return dict(mdot=mdot, Ve=Ve, Me=Me, Te=Te, pe=pe_, eps=eps, F=F, CF=F / pt, cstar=cstar,
                Isp=F / (mdot * G0), Isp_vac=Fv / (mdot * G0), c_eff=F / mdot, F_vac=Fv, CF_vac=Fv / pt)


def optimum_area_ratio(pt, pa, g):
    """Area ratio at which the exit pressure equals the ambient pressure pa (maximum thrust for that ambient)."""
    return area_ratio(mach_from_pressure_ratio(pa / pt, g), g)


# ------------------------------------------------------- real-gas expansion (frozen / shifting equilibrium)
def entropy(th, T, p, X):
    """Mixture entropy [J/(kg K)] at T, p and mole fractions X (ideal gas, standard state 1e5 Pa)."""
    s = 0.0
    for i, x in enumerate(X):
        if x > 1e-300:
            s += x * (th.sp[i].s_R(T) - math.log(x))
    s -= math.log(p / PSTD)
    W = sum(X[i] * th.W[i] for i in range(th.n))
    return RU * s / W


class Chamber(object):
    """Chamber state of a real-gas nozzle: composition of the reactants Y0 at T0 burnt adiabatically at pc."""

    def __init__(self, th, eq, Y0, T0, pc, equilibrium=True):
        self.th, self.eq, self.Y0, self.pc = th, eq, Y0, pc
        self.h0 = th.h(T0, Y0)
        self.b = eq.element_amounts(Y0)
        self.state = eq.hp(self.h0, pc, Y0)
        self.Tc = self.state.T
        self.Yc = list(self.state.Y)
        self.Xc = list(self.state.X)
        self.sc = entropy(th, self.Tc, pc, self.Xc)
        self.equilibrium = equilibrium
        self._guess = self.state.u

    def _tp(self, T, p):
        st = self.eq.tp(T, p, self.b, guess=self._guess, y0=self.Y0)
        self._guess = st.u
        return st

    def at(self, p):
        """State after isentropic expansion to pressure p: dict(T, h, rho, V, Y, X, W, gamma_s)."""
        th = self.th
        def frozen_solve(X, lo):
            def f(T):
                return entropy(th, T, p, X) - self.sc
            hi = self.Tc * 1.0000001
            flo, fhi = f(lo), f(hi)
            if flo > 0:
                raise NativeFoamError("expansion to %.4g Pa needs a temperature below %g K" % (p, lo))
            return brent(f, lo, hi, flo, fhi, tol=1e-9)
        if self.equilibrium:
            def f(T):
                st = self._tp(T, p)
                return entropy(th, T, p, st.X) - self.sc
            lo, hi = 400.0, self.Tc * 1.0000001
            flo, fhi = f(lo), f(hi)
            if flo > 0:
                # below 400 K the equilibrium solver is not used: the composition of the 400 K state is kept (frozen)
                st = self._tp(400.0, p)
                X, Y = st.X, st.Y
                T = frozen_solve(X, 200.0)
            else:
                T = brent(f, lo, hi, flo, fhi, tol=1e-9)
                st = self._tp(T, p)
                X, Y = st.X, st.Y
        else:
            X, Y = self.Xc, self.Yc
            T = frozen_solve(X, 200.0)
        h = th.h(T, Y)
        W = th.mean_W(Y)
        rho = p * W / (RU * T)
        V = math.sqrt(max(0.0, 2.0 * (self.state.h - h)))
        return dict(T=T, h=h, rho=rho, V=V, Y=list(Y), X=list(X), W=W, p=p)

    def throat(self):
        """State of maximum mass flux rho V (golden-section on the pressure ratio)."""
        pc = self.pc
        a, b = 0.30, 0.9999
        gr = (math.sqrt(5.0) - 1.0) / 2.0

        def flux(r):
            st = self.at(r * pc)
            return st["rho"] * st["V"]
        c, d = b - gr * (b - a), a + gr * (b - a)
        fc, fd = flux(c), flux(d)
        for _ in range(40):
            if fc > fd:
                b, d, fd = d, c, fc
                c = b - gr * (b - a)
                fc = flux(c)
            else:
                a, c, fc = c, d, fd
                d = a + gr * (b - a)
                fd = flux(d)
            if b - a < 1e-6:
                break
        r = 0.5 * (a + b)
        st = self.at(r * pc)
        st["flux"] = st["rho"] * st["V"]
        return st


def real_nozzle(ch, p0, eps=None, pe=None):
    """Performance of a real-gas nozzle for the chamber `ch` (per unit throat area).  Give the area ratio eps or the exit pressure."""
    th = ch.th
    t = ch.throat()
    flux_t = t["flux"]
    cstar = ch.pc / flux_t

    def exit_state(p):
        e = ch.at(p)
        return e, flux_t / (e["rho"] * e["V"])
    if eps is not None:
        lo, hi = 1e-6 * ch.pc, t["p"] * 0.999999

        def f(lp):
            return exit_state(math.exp(lp))[1] - eps
        while True:                    # the lowest pressure the thermodynamic data allow (T >= 200 K)
            try:
                exit_state(lo)
                break
            except NativeFoamError:
                lo *= 3.0
                if lo >= hi:
                    raise NativeFoamError("no exit pressure below the throat is reachable above 200 K")
        a, b = math.log(lo), math.log(hi)
        fa, fb = f(a), f(b)
        if fb > 0:
            raise NativeFoamError("area ratio below 1")
        if fa < 0:
            raise NativeFoamError("area ratio %g needs an exit pressure below %.3g Pa: the gas would be colder than 200 K "
                                  "(limit of the thermodynamic data); use a smaller area ratio" % (eps, lo))
        pe = math.exp(brent(f, a, b, fa, fb, tol=1e-9))
    elif pe is None:
        raise NativeFoamError("give the area ratio or the exit pressure")
    e, eps_ = exit_state(pe)
    mdot = flux_t
    F = mdot * e["V"] + (pe - p0) * eps_
    Fv = mdot * e["V"] + pe * eps_
    ae = math.sqrt(th.gamma(e["T"], e["Y"]) * (RU / e["W"]) * e["T"])
    return dict(mdot=mdot, Ve=e["V"], Me=e["V"] / ae, Te=e["T"], pe=pe, eps=eps_, F=F, CF=F / ch.pc, cstar=cstar,
                Isp=F / (mdot * G0), Isp_vac=Fv / (mdot * G0), c_eff=F / mdot, F_vac=Fv, CF_vac=Fv / ch.pc,
                throat=t, exit=e, chamber=ch)


# ------------------------------------------------------------------------------ nozzle geometry
def divergence_efficiency(alpha_deg):
    """lambda = (1 + cos alpha) / 2: thrust of a conical nozzle of half angle alpha relative to the 1-D value (Malina)."""
    return 0.5 * (1.0 + math.cos(math.radians(alpha_deg)))


def angle_for_efficiency(lam):
    """Half angle [deg] with divergence efficiency lam."""
    if not 0.5 < lam <= 1.0:
        raise NativeFoamError("divergence efficiency must lie between 0.5 and 1")
    return math.degrees(math.acos(2.0 * lam - 1.0))


def conical_length(Rt, Re, alpha_deg):
    return (Re - Rt) / math.tan(math.radians(alpha_deg))


def bell_length(Rt, Re, fraction=0.8, ref_deg=15.0):
    """Length of a bell (Rao) nozzle as a fraction of a 15-degree cone of the same area ratio."""
    return fraction * conical_length(Rt, Re, ref_deg)


def convergent_length(Rc, Rt, beta_deg):
    return (Rc - Rt) / math.tan(math.radians(beta_deg))


def convergent_volume(Rc, Rt, beta_deg):
    """Volume of the truncated cone between chamber and throat."""
    return math.pi / 3.0 * convergent_length(Rc, Rt, beta_deg) * (Rc * Rc + Rc * Rt + Rt * Rt)


def chamber_length(Lstar, At, Ac, Rc, Rt, beta_deg):
    """Cylindrical chamber length for a characteristic length L* = Vc / At (Vc includes the convergent part)."""
    Vc = Lstar * At
    Vconv = convergent_volume(Rc, Rt, beta_deg)
    if Vc <= Vconv:
        raise NativeFoamError("L* is too small: the convergent section alone holds more than L* A* (raise L* or the contraction ratio)")
    return (Vc - Vconv) / Ac, Vc


def diameter(area):
    return 2.0 * math.sqrt(area / math.pi)


# ------------------------------------------------------------------------------- rocket equation
def delta_v(Isp, m0, mf, g0=G0):
    return Isp * g0 * math.log(m0 / mf)


def mass_ratio(dv, Isp, g0=G0):
    return math.exp(dv / (Isp * g0))


def final_mass(m0, dv, Isp, g0=G0):
    return m0 / mass_ratio(dv, Isp, g0)


def payload_fraction(dv, Isp, structure_fraction, g0=G0):
    """Payload / m0 of a single stage whose structure is `structure_fraction` of (structure + propellant)."""
    e = structure_fraction
    return math.exp(-dv / (Isp * g0)) - e * (1.0 - math.exp(-dv / (Isp * g0)))


# ----------------------------------------------------------------------- stoichiometric O/F by mass
ATOMIC_MASS = dict(H=1.00794, C=12.0107, N=14.0067, O=15.9994, S=32.065, F=18.9984, CL=35.453)


def parse_formula(text):
    """'C2H5OH' -> {'C': 2, 'H': 6, 'O': 1};  numbers may be fractional ('CH1.85')."""
    out = {}
    pos = 0
    for m in re.finditer(r"([A-Z][a-z]?)([0-9]*\.?[0-9]*)", text):
        if m.start() != pos:
            raise NativeFoamError("cannot read the formula '%s'" % text)
        pos = m.end()
        el = m.group(1).upper()
        if el not in ATOMIC_MASS:
            raise NativeFoamError("element '%s' of '%s' is not known (%s)" % (m.group(1), text, " ".join(sorted(ATOMIC_MASS))))
        out[el] = out.get(el, 0.0) + (float(m.group(2)) if m.group(2) else 1.0)
    if pos != len(text) or not out:
        raise NativeFoamError("cannot read the formula '%s'" % text)
    return out


def molar_mass(formula):
    return sum(ATOMIC_MASS[e] * n for e, n in parse_formula(formula).items())


def o2_per_fuel(formula):
    """kmol of O2 for complete oxidation to CO2, H2O (and SO2) of one kmol of fuel; N is released as N2."""
    el = parse_formula(formula)
    return el.get("C", 0.0) + el.get("H", 0.0) / 4.0 + el.get("S", 0.0) - el.get("O", 0.0) / 2.0


def stoichiometric_of(fuel, oxidiser="O2", phi=1.0):
    """Mass ratios for the fuel: dict(O2_per_fuel, OF_O2, AF_air, OF, phi).  oxidiser 'O2' (LOX) or 'air' (O2 + 3.76 N2)."""
    a = o2_per_fuel(fuel)
    if a <= 0:
        raise NativeFoamError("%s needs no oxygen: not a fuel" % fuel)
    Mf = molar_mass(fuel)
    MO2 = molar_mass("O2")
    Mair = MO2 + 3.76 * molar_mass("N2")
    of_o2 = a * MO2 / Mf
    af = a * Mair / Mf
    return dict(a=a, Mf=Mf, OF_O2=of_o2, AF_air=af, OF=(of_o2 if oxidiser == "O2" else af) / phi, phi=phi)


# --------------------------------------------------------------------- pulse-detonation bookkeeping
def pde_cycle(rho0, D, L, fill_fraction, D_cj, fill_velocity=None, blowdown_time=None):
    """Charge mass and time scales of a straight pulse-detonation tube (round, diameter D, length L).
    Returns dict(volume, mass, t_det, t_fill, period, frequency); period/frequency only when both the fill velocity and the
    blow-down time are given (their sum with t_det is the cycle time)."""
    V = math.pi / 4.0 * D * D * L
    out = dict(volume=V, mass=rho0 * V * fill_fraction, t_det=L * fill_fraction / D_cj if D_cj else None)
    if fill_velocity:
        out["t_fill"] = L / fill_velocity
        if blowdown_time is not None:
            out["period"] = out["t_det"] + blowdown_time + out["t_fill"]
            out["frequency"] = 1.0 / out["period"]
    return out
