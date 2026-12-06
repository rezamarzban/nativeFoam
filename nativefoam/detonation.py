"""Shock, Chapman-Jouguet (CJ) and ZND calculations for a gaseous detonation.

All states are in the frame of the wave; velocities w are relative to it.  Lab-frame particle velocity
is u = D - w.  Mixture thermodynamics: thermally perfect gas from the mechanism's NASA data; CJ uses
chemical equilibrium (element-potential method), the shocked state is frozen.
"""
import math

from . import NativeFoamError
from .linalg import brent
from .thermo import RU
from . import reactor


class State(object):
    """Plain container for a gas state."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def frozen_shock(th, Y, T1, p1, D):
    """Post-shock state of a frozen-composition normal shock moving at speed D into gas (T1, p1, Y)."""
    rho1 = th.rho(T1, p1, Y)
    h1 = th.h(T1, Y)
    W = th.mean_W(Y)
    c1 = th.sound_speed(T1, Y)
    if D <= c1:
        raise NativeFoamError("shock speed %.1f m/s is not above the sound speed %.1f m/s" % (D, c1))
    m, Pm, H0 = rho1 * D, p1 + rho1 * D * D, h1 + 0.5 * D * D

    def F(rho2):
        T = (Pm - m * m / rho2) * W / (rho2 * RU)
        if T <= 50.0:
            return -1e30
        return th.h(T, Y) + 0.5 * (m / rho2) ** 2 - H0
    r_prev, f_prev = 1.0005, None
    lo = hi = None
    r = 1.0005
    while r < 60.0:
        f = F(rho1 * r)
        if f_prev is not None and f_prev > 0.0 >= f:
            lo, hi = rho1 * r_prev, rho1 * r
        if f_prev is None and f <= 0.0:
            r_prev, f_prev = r, f
            r *= 1.02
            continue
        r_prev, f_prev = r, f
        r *= 1.02
    if lo is None:
        raise NativeFoamError("no shocked state found for D = %.1f m/s" % D)
    rho2 = brent(F, lo, hi, tol=1e-10 * rho1)
    p2 = Pm - m * m / rho2
    T2 = p2 * W / (rho2 * RU)
    return State(D=D, rho=rho2, p=p2, T=T2, w=m / rho2, u=D - m / rho2, Y=list(Y),
                 h=th.h(T2, Y), rho1=rho1, p1=p1, T1=T1, m=m, Pm=Pm, H0=H0)


def _eq_hugoniot_D(th, eq, b, Y1, y0, T1, p1, p2, hint):
    """Detonation speed and equilibrium state on the Hugoniot at pressure p2 (None if not found)."""
    rho1 = th.rho(T1, p1, Y1)
    h1 = th.h(T1, Y1)
    cache = {}

    def state(T):
        st = eq.tp(T, p2, b, guess=cache.get("u"), y0=y0)
        cache["u"] = st.u
        return st

    def G(T):
        st = state(T)
        if st.rho <= rho1 * 1.0001:
            return None
        D2 = (p2 - p1) / (rho1 * (1.0 - rho1 / st.rho))
        w2 = rho1 * math.sqrt(D2) / st.rho
        return st.h + 0.5 * w2 * w2 - h1 - 0.5 * D2

    grid = [hint * f for f in (1.0, 0.97, 1.03, 0.9, 1.1, 0.8, 1.25, 0.65, 1.5)] if hint else \
        [1200 + 150 * k for k in range(0, 34)]
    prev = None
    pts = []
    for T in sorted(set(grid)):
        if T < 500 or T > 6000:
            continue
        g = G(T)
        if g is not None:
            pts.append((T, g))
    pts.sort()
    for (Ta, ga), (Tb, gb) in zip(pts, pts[1:]):
        if ga * gb < 0:
            T = brent(lambda x: (G(x) if G(x) is not None else 1e30), Ta, Tb, ga, gb, tol=1e-6)
            st = state(T)
            D2 = (p2 - p1) / (rho1 * (1.0 - rho1 / st.rho))
            return math.sqrt(D2), st
    if hint:           # retry with the wide scan
        return _eq_hugoniot_D(th, eq, b, Y1, y0, T1, p1, p2, None)
    return None


def chapman_jouguet(th, eq, Y1, T1, p1):
    """CJ detonation: minimum of the equilibrium Hugoniot speed.  Returns (cj_state, vN_state)."""
    b = eq.element_amounts(Y1)
    rho1 = th.rho(T1, p1, Y1)
    try:
        burnt = eq.hp(th.h(T1, Y1), p1, Y1)
    except NativeFoamError as e:
        if "below the equilibrium enthalpy" in str(e):      # colder than any equilibrium product state
            raise NativeFoamError("this mixture releases no chemical energy: no detonation (CJ state) exists")
        burnt = None
    if burnt is not None and burnt.T - T1 < 100.0:
        raise NativeFoamError("this mixture releases (almost) no chemical energy (adiabatic equilibrium "
                              "temperature rise %.0f K): no detonation (CJ state) exists" % (burnt.T - T1))
    best = None
    hint = None
    results = []
    for ratio in (2, 3, 5, 8, 12, 16, 24, 36, 60, 100):
        r = _eq_hugoniot_D(th, eq, b, Y1, Y1, T1, p1, ratio * p1, hint)
        if r is not None:
            results.append((ratio * p1, r[0], r[1]))
            hint = r[1].T
    if len(results) < 3:
        raise NativeFoamError("could not trace the equilibrium Hugoniot (too few states found)")
    k = min(range(len(results)), key=lambda i: results[i][1])
    if k == 0 or k == len(results) - 1:
        raise NativeFoamError("CJ point is outside the searched pressure range (%g..%g x p1)"
                              % (results[0][0] / p1, results[-1][0] / p1))
    a, c = results[k - 1][0], results[k + 1][0]
    cache = {"hint": results[k][2].T}

    def Dof(p2):
        r = _eq_hugoniot_D(th, eq, b, Y1, Y1, T1, p1, p2, cache["hint"])
        if r is None:
            return 1e30
        cache["hint"] = r[1].T
        return r[0]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    x1, x2 = c - gr * (c - a), a + gr * (c - a)
    f1, f2 = Dof(x1), Dof(x2)
    while abs(c - a) > 1e-6 * a:
        if f1 < f2:
            c, x2, f2 = x2, x1, f1
            x1 = c - gr * (c - a)
            f1 = Dof(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + gr * (c - a)
            f2 = Dof(x2)
    p2 = 0.5 * (a + c)
    D, st = _eq_hugoniot_D(th, eq, b, Y1, Y1, T1, p1, p2, cache["hint"])
    w2 = rho1 * D / st.rho
    cj = State(D=D, p=st.p, T=st.T, rho=st.rho, w=w2, u=D - w2, Y=st.Y, X=st.X, eq=st,
               gamma_frozen=th.gamma(st.T, st.Y), c_frozen=th.sound_speed(st.T, st.Y),
               rho1=rho1, T1=T1, p1=p1)
    vn = frozen_shock(th, Y1, T1, p1, D)
    return cj, vn


class ZND(object):
    pass


def znd(th, kin, Y1, T1, p1, D, cj=None, xi_end=0.98, t_max=1e-2, rtol=2e-3):
    """Steady 1-D ZND structure behind a shock of speed D (use the CJ speed or higher).

    Progress variable xi = (q_vN - q) / (q_vN - q_eq) with q = enthalpy of formation of the mixture
    and q_eq its value at the CJ equilibrium state (needs ``cj``).  Returns ZND with profile lists and
    the induction length (position of the maximum dxi/dx), x10/x50/x90 (xi = 0.1/0.5/0.9) and the
    corresponding times.  The integration stops at xi_end or when the sonic point is reached."""
    vn = frozen_shock(th, Y1, T1, p1, D)
    m, Pm, H0 = vn.m, vn.Pm, vn.H0
    n = th.n
    q_vn = th.hf(vn.Y)
    if cj is None:
        raise NativeFoamError("znd() needs the CJ state (for the final heat release)")
    q_eq = th.hf(cj.Y)
    if q_vn - q_eq <= 0:
        raise NativeFoamError("this mixture does not release chemical energy")
    holder = {"rho": vn.rho}

    def closure(Y):
        W = th.mean_W(Y)

        def F(rho):
            T = (Pm - m * m / rho) * W / (rho * RU)
            if T <= 50.0:
                return -1e30
            return th.h(T, Y) + 0.5 * (m / rho) ** 2 - H0
        rp = holder["rho"]
        hi = rp * 1.0005
        k = 0
        while F(hi) > 0.0 and k < 60:
            hi *= 1.01
            k += 1
        lo = rp * 0.998
        k = 0
        while F(lo) <= 0.0 and k < 800:
            lo *= 0.995
            k += 1
        if F(lo) <= 0.0 or F(hi) > 0.0:
            raise NativeFoamError("ZND closure lost (sonic point)")
        rho = brent(F, lo, hi, tol=1e-11 * rp)
        holder["rho"] = rho
        T = (Pm - m * m / rho) * W / (rho * RU)
        return rho, T

    def f(Yv):
        Y = [v if v > 0.0 else 0.0 for v in Yv]
        rho, T = closure(Y)
        return kin.mass_rates(T, rho, Y)

    prof = {"t": [0.0], "x": [0.0], "T": [vn.T], "p": [vn.p], "rho": [vn.rho], "w": [vn.w],
            "xi": [0.0], "Y": [list(vn.Y)]}
    state = {"x": 0.0, "t": 0.0}

    def cb(t, Yv, fy):
        Y = [v if v > 0.0 else 0.0 for v in Yv]
        rho, T = closure(Y)
        w = m / rho
        state["x"] += 0.5 * (w + prof["w"][-1]) * (t - state["t"])
        state["t"] = t
        xi = (q_vn - th.hf(Y)) / (q_vn - q_eq)
        for k, v in (("t", t), ("x", state["x"]), ("T", T), ("p", Pm - m * m / rho), ("rho", rho),
                     ("w", w), ("xi", xi)):
            prof[k].append(v)
        prof["Y"].append(Y)
        return xi >= xi_end
    atol = [1e-10] * n
    try:
        reactor.integrate(f, list(vn.Y), t_max, 1e-10, atol, rtol, cb, positive=list(range(n)))
    except NativeFoamError as e:
        if len(prof["t"]) < 10:
            raise
    out = ZND()
    out.vn, out.D, out.profile = vn, D, prof
    xs, xi, ts = prof["x"], prof["xi"], prof["t"]
    out.reached = xi[-1]

    def at(level, arr):
        for i in range(1, len(xi)):
            if xi[i - 1] < level <= xi[i]:
                a = (level - xi[i - 1]) / (xi[i] - xi[i - 1])
                return arr[i - 1] + a * (arr[i] - arr[i - 1])
        return None
    out.x10, out.x50, out.x90 = at(0.1, xs), at(0.5, xs), at(0.9, xs)
    out.t10, out.t50, out.t90 = at(0.1, ts), at(0.5, ts), at(0.9, ts)
    best, bi = 0.0, None
    for i in range(1, len(xs)):
        dx = xs[i] - xs[i - 1]
        if dx > 0:
            s = (xi[i] - xi[i - 1]) / dx
            if s > best:
                best, bi = s, i
    out.x_ind = 0.5 * (xs[bi] + xs[bi - 1]) if bi else None
    out.t_ind = 0.5 * (ts[bi] + ts[bi - 1]) if bi else None
    return out
