"""Single-cycle impulse of a straight pulse-detonation tube: the analytical model of Wintenberger, Austin, Cooper, Jackson and
Shepherd (J. Propulsion and Power 19(1), 22-38, 2003), with the equilibrium-isentrope procedure of the erratum
(J. Propulsion and Power 20(4), 765-767, 2004).  Used by `nativefoam calc pde --model`.

Model (tube of length L and area A closed at the thrust end, open at the other, completely filled, detonation initiated at the
thrust surface, ideal Chapman-Jouguet detonation followed by a Taylor wave):

    I = A dP3 [ L / U_CJ + (alpha + beta) L / c3 ]                                       (Eq. 8)
    dP3 = P3 - P0,    P3: pressure of the plateau behind the Taylor wave, c3: sound speed there
    alpha = (c3 / U_CJ) [ 2 ( (g-1)/(g+1) ((c3 - u2)/c2 + 2/(g-1)) )^(-(g+1)/(2(g-1))) - 1 ]   (Eq. 19)
    beta = 0.53 (empirical: the integral of the pressure decay, fitted to experiments; 0.53 ... 0.66)
    u2 = U_CJ - c2 (flow velocity behind the CJ front), c2: equilibrium sound speed behind the front

Plateau state: the erratum integrates the Riemann invariant along the equilibrium isentrope of the products,
    integral from P3 to P2 of dP / (rho c) = u2,
and uses the equilibrium exponent g_e at the CJ state in Eq. 19; the original paper used a constant (frozen) gamma with
    c3 = c2 - (g-1)/2 u2,   P3 = P2 (c3/c2)^(2g/(g-1)).
Both are implemented.  Also: I_sp = I / (rho1 V g), the quick formula I = K dP3 V / U_CJ with K = 1 + (alpha + beta) U_CJ / c3 (about 4.3),
the effective energy release q = g R T1 / (2 (g^2 - 1)) (M_CJ - 1/M_CJ)^2 and I_sp ~ 0.058 sqrt(q) (erratum).

Limits stated by the authors: ideal planar detonation, direct initiation, no losses, completely filled tube, the open-end reflection
must be an expansion (a reflected shock appears for H2/O2 at phi > 0.8 and H2/air at phi > 2.2: the model is then less reliable),
agreement with experiments about +-15 %.
"""
import math

from . import NativeFoamError
from .linalg import brent
from .propulsion import entropy

G0 = 9.80665
BETA = 0.53


# ----------------------------------------------------------------------------- the closed forms
def frozen_plateau(gamma, c2, u_cj, p2):
    """(P3, c3) from the constant-gamma Taylor wave: c3 = c2 - (g-1)/2 u2, P3 = P2 (c3/c2)^(2g/(g-1)), u2 = U_CJ - c2."""
    u2 = u_cj - c2
    c3 = c2 - 0.5 * (gamma - 1.0) * u2
    if c3 <= 0:
        raise NativeFoamError("the Taylor wave brings the gas to rest only below c = 0: check gamma and the CJ state")
    return p2 * (c3 / c2) ** (2.0 * gamma / (gamma - 1.0)), c3


def alpha_parameter(gamma, c2, c3, u_cj):
    """alpha of Eq. 19 (the time t2 = alpha L / c3 for the first reflected characteristic to cross the Taylor wave)."""
    u2 = u_cj - c2
    inner = (gamma - 1.0) / (gamma + 1.0) * ((c3 - u2) / c2 + 2.0 / (gamma - 1.0))
    if inner <= 0:
        raise NativeFoamError("alpha: negative argument (the CJ state is not consistent with gamma)")
    return c3 / u_cj * (2.0 * inner ** (-(gamma + 1.0) / (2.0 * (gamma - 1.0))) - 1.0)


def alpha_one_gamma(gamma, mach_cj):
    """alpha(gamma, M_CJ) of the one-gamma detonation model (Eq. 20 of the paper, written through the CJ state)."""
    M2 = mach_cj * mach_cj
    u_cj = mach_cj                               # in units of c1
    c2 = u_cj * (1.0 + gamma * M2) / ((gamma + 1.0) * M2)        # wave-frame speed behind a CJ wave = sound speed
    _, c3 = frozen_plateau(gamma, c2, u_cj, 1.0)
    return alpha_parameter(gamma, c2, c3, u_cj)


def impulse(area, length, p0, p3, u_cj, c3, alpha, beta=BETA):
    """Single-cycle impulse [N s] of Eq. 8."""
    return area * (p3 - p0) * (length / u_cj + (alpha + beta) * length / c3)


def k_factor(u_cj, c3, alpha, beta=BETA):
    """K of I = K dP3 V / U_CJ (about 4.3 for fuel-oxygen-nitrogen mixtures)."""
    return 1.0 + (alpha + beta) * u_cj / c3


def effective_energy(gamma, R, T1, mach_cj):
    """q [J/kg] of Eq. 45 from the one-gamma model (R based on the reactant molar mass)."""
    return gamma * R * T1 / (2.0 * (gamma * gamma - 1.0)) * (mach_cj - 1.0 / mach_cj) ** 2


def isp_from_energy(q, coefficient=0.058):
    """Isp ~ 0.058 sqrt(q) [s] for q in J/kg (erratum; 0.065 in the original paper)."""
    return coefficient * math.sqrt(q)


# ------------------------------------------------------------------ the equilibrium isentrope of the products
class ProductIsentrope(object):
    """Equilibrium isentrope through the CJ state: Equilibrium.tp at every pressure, T found from the entropy of the CJ state."""

    def __init__(self, th, eq, Y1, cj):
        self.th, self.eq, self.cj = th, eq, cj
        self.b = eq.element_amounts(Y1)
        self.Y1 = Y1
        self.s = entropy(th, cj.T, cj.p, cj.X)
        self._guess = None

    def _tp(self, T, p):
        st = self.eq.tp(T, p, self.b, guess=self._guess, y0=self.Y1)
        self._guess = st.u
        return st

    def state(self, p, T_hint):
        """(T, rho) on the isentrope at pressure p; T_hint starts the bracket."""
        th = self.th

        def f(T):
            return entropy(th, T, p, self._tp(T, p).X) - self.s
        lo, hi = 0.97 * T_hint, 1.03 * T_hint
        flo, fhi = f(lo), f(hi)
        for _ in range(12):
            if flo <= 0.0 <= fhi:
                break
            if flo > 0.0:                       # too much entropy at the low end: lower T
                hi, fhi = lo, flo
                lo = 0.9 * lo
                if lo < 400.0:
                    raise NativeFoamError("the isentrope leaves the range of the equilibrium solver (T < 400 K)")
                flo = f(lo)
            else:
                lo, flo = hi, fhi
                hi = 1.1 * hi
                fhi = f(hi)
        T = brent(f, lo, hi, flo, fhi, tol=1e-9)
        st = self._tp(T, p)
        rho = p * th.mean_W(st.Y) / (8314.462618 * T)
        return T, rho

    def plateau(self, u2, step=0.97):
        """Integrate dP / (rho c) from P2 down until it equals u2 (Eq. 1 of the erratum).
        Per pressure step the increment is sqrt(dp d rho) / rho_mid (c^2 = dp / d rho along the isentrope; dp, d rho > 0).
        Returns dict(p3, c3, T3, gamma_e, steps)."""
        p, T = self.cj.p, self.cj.T
        rho = self.cj.rho
        total, rows = 0.0, []
        gamma_e = None
        for k in range(400):
            p_new = p * step
            T_new, rho_new = self.state(p_new, T * step ** 0.15)
            dp, dr = p - p_new, rho - rho_new
            rho_mid = 0.5 * (rho + rho_new)
            if dr <= 0.0:
                raise NativeFoamError("the density does not fall along the isentrope: check the equilibrium solution")
            du = math.sqrt(dp * dr) / rho_mid
            c_mid = math.sqrt(dp / dr)
            if gamma_e is None:
                gamma_e = math.log(p / p_new) / math.log(rho / rho_new)
            rows.append((p_new, T_new, rho_new, c_mid))
            if total + du >= u2:
                frac = (u2 - total) / du                     # linear in the step
                p3 = p * (p_new / p) ** frac
                return dict(p3=p3, c3=c_mid, T3=T + frac * (T_new - T), gamma_e=gamma_e, steps=k + 1)
            total += du
            p, T, rho = p_new, T_new, rho_new
        raise NativeFoamError("the Riemann integral did not reach u2: check the CJ state")


# -------------------------------------------------------------------- cycle bookkeeping of the design guidance
def cycle_time(length, u_cj, fill_velocity, dead_time=0.0, exhaust_factor=10.0, purge_factor=0.0):
    """Cycle time [s]: detonation + exhaust (the paper estimates about 10 t1, t1 = L / U_CJ), fill L / u_fill, purge, fixed dead time."""
    t = exhaust_factor * length / u_cj + dead_time
    if fill_velocity:
        t += length / fill_velocity * (1.0 + purge_factor)
    return t


def length_for_thrust_fraction(fraction, u_cj, fill_velocity, dead_time, exhaust_factor=10.0, purge_factor=0.0):
    """Tube length at which the thrust T = I_V A L / (k L + t_dead) reaches `fraction` of its limit I_V A / k,
    k = exhaust_factor / U_CJ + (1 + purge) / u_fill  ->  L = fraction / (1 - fraction) t_dead / k."""
    if not 0.0 < fraction < 1.0:
        raise NativeFoamError("the thrust fraction must lie between 0 and 1")
    k = exhaust_factor / u_cj + ((1.0 + purge_factor) / fill_velocity if fill_velocity else 0.0)
    return fraction / (1.0 - fraction) * dead_time / k


# ------------------------------------------------------------------------------------ design search
def tube_performance(iv, diameter, length, u_cj, fill_velocity, dead_time=0.0, exhaust_factor=10.0, purge_factor=0.0):
    """Impulse, frequency and thrust of a round tube whose impulse per volume is `iv` [N s/m3]."""
    area = math.pi / 4.0 * diameter * diameter
    volume = area * length
    impulse_ = iv * volume
    tau = cycle_time(length, u_cj, fill_velocity, dead_time, exhaust_factor, purge_factor)
    f = 1.0 / tau
    return dict(D=diameter, L=length, V=volume, I=impulse_, f=f, T=impulse_ * f, tau=tau)


def _geometric(lo, hi, n):
    if n < 2 or hi <= lo:
        return [lo]
    r = (hi / lo) ** (1.0 / (n - 1))
    return [lo * r ** i for i in range(n)]


def search_designs(iv, u_cj, fill_velocity, d_range, l_range, dead_time=0.0, exhaust_factor=10.0, purge_factor=0.0,
                   objective="thrust", target=None, n=25, min_ld=None):
    """Trial-and-error search (log-spaced grid of n x n tubes) over diameter and length with the impulse model.
    Objectives: 'thrust' (largest T), 'volume' (smallest V that reaches `target`), 'thrust-per-volume' (largest T/V, T >= target if given).
    Returns (grid, feasible, best) where best is the chosen design (or None when no tube reaches the target).
    Because the model's impulse per volume does not depend on the size, the search only trades area and length through the cycle time;
    `min_ld` (smallest L/D) is an optional extra constraint."""
    if objective not in ("thrust", "volume", "thrust-per-volume"):
        raise NativeFoamError("objective: thrust, volume or thrust-per-volume")
    if objective == "volume" and not target:
        raise NativeFoamError("objective 'volume' needs a target thrust")
    grid = []
    for D in _geometric(d_range[0], d_range[1], n):
        for L in _geometric(l_range[0], l_range[1], n):
            if min_ld and L < min_ld * D:
                continue
            grid.append(tube_performance(iv, D, L, u_cj, fill_velocity, dead_time, exhaust_factor, purge_factor))
    feas = [g for g in grid if (target is None or g["T"] >= target)]
    if not feas:
        return grid, feas, None
    if objective == "thrust":
        best = max(feas, key=lambda g: (g["T"], -g["V"]))
    elif objective == "volume":
        best = min(feas, key=lambda g: (g["V"], -g["T"]))
    else:
        best = max(feas, key=lambda g: g["T"] / g["V"])
    return grid, feas, best


def smallest_tube_for_thrust(iv, target, u_cj, fill_velocity, d_range, l_range, dead_time=0.0, exhaust_factor=10.0, purge_factor=0.0):
    """Exact smallest-volume tube that reaches `target` thrust: T = iv A L / tau(L), so for a length L the area is A = T tau(L) / (iv L)
    (clipped to the diameter limits) and the volume T tau(L) / iv grows with L: the shortest admissible length that keeps D <= d_max is optimal.
    Returns the design or None when even the longest tube at the largest diameter falls short."""
    def need(L):
        tau = cycle_time(L, u_cj, fill_velocity, dead_time, exhaust_factor, purge_factor)
        return math.sqrt(4.0 * target * tau / (math.pi * iv * L))
    lo, hi = l_range
    if need(hi) > d_range[1]:
        return None                                             # the required diameter falls with L: even L_max is not enough
    L = lo
    if need(lo) > d_range[1]:                                   # find the shortest L with need(L) <= d_max by bisection
        a, b = lo, hi
        for _ in range(200):
            m = math.sqrt(a * b)
            if need(m) > d_range[1]:
                a = m
            else:
                b = m
        L = b
    D = max(need(L), d_range[0])
    return tube_performance(iv, D, L, u_cj, fill_velocity, dead_time, exhaust_factor, purge_factor)
