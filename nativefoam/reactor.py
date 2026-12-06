"""Stiff time integration (linearly implicit Euler with step doubling) and 0-D ignition.

``integrate`` is a small general-purpose stiff solver used by the ignition-delay calculator and by the
ZND solver.  Accuracy is controlled with ``rtol`` / per-variable ``atol`` by step doubling plus Richardson
extrapolation; the Jacobian is formed numerically.
"""
import math

from . import NativeFoamError
from .linalg import solve


def _jac(f, y, fy, scale):
    n = len(y)
    J = [[0.0] * n for _ in range(n)]
    for k in range(n):
        d = max(1e-6 * abs(y[k]), 1e-3 * scale[k], 1e-14)
        yp = list(y)
        yp[k] += d
        fp = f(yp)
        for i in range(n):
            J[i][k] = (fp[i] - fy[i]) / d
    return J


def _step(y, fy, J, dt):
    n = len(y)
    A = [[(1.0 if i == j else 0.0) - dt * J[i][j] for j in range(n)] for i in range(n)]
    d = solve(A, [dt * v for v in fy])
    return [y[i] + d[i] for i in range(n)]


def integrate(f, y0, t_end, dt0, atol, rtol=1e-3, callback=None, dt_max=None, max_steps=100000,
              positive=None):
    """Integrate dy/dt = f(y) from t=0 to t_end.  callback(t, y, fy) -> True stops early.
    positive: indices of variables that must stay >= 0 (mass fractions)."""
    t, y = 0.0, list(y0)
    fy = f(y)
    dt = dt0
    pos = list(positive or [])
    steps = 0
    scale = [max(abs(v), a / rtol) for v, a in zip(y, atol)]
    while t < t_end and steps < max_steps:
        steps += 1
        dt = min(dt, t_end - t, dt_max or dt)
        J = _jac(f, y, fy, scale)
        for _try in range(40):
            try:
                y1 = _step(y, fy, J, dt)
                ym = _step(y, fy, J, 0.5 * dt)
                fm = f(ym)
                y2 = _step(ym, fm, J, 0.5 * dt)
            except (NativeFoamError, ValueError, OverflowError, ZeroDivisionError):
                dt *= 0.25
                continue
            err = max(abs(y2[k] - y1[k]) / (atol[k] + rtol * abs(y2[k])) for k in range(len(y)))
            yn = [2.0 * y2[k] - y1[k] for k in range(len(y))]
            if any(yn[k] < -1e-9 for k in pos):
                dt *= 0.3
                continue
            for k in pos:
                if yn[k] < 0.0:
                    yn[k] = 0.0
            if err <= 1.0:
                try:
                    fn = f(yn)
                except (NativeFoamError, ValueError, OverflowError, ZeroDivisionError):
                    dt *= 0.3
                    continue
                break
            dt *= max(0.2, 0.9 / math.sqrt(err))
        else:
            raise NativeFoamError("stiff integrator: step size collapsed at t = %g s" % t)
        t += dt
        y, fy = yn, fn
        scale = [max(abs(v), a / rtol) for v, a in zip(y, atol)]
        if callback is not None and callback(t, y, fy):
            return t, y, steps
        dt *= min(4.0, max(0.2, 0.9 / math.sqrt(max(err, 1e-12))))
    return t, y, steps


# ------------------------------------------------------------------ 0-D reactor
class IgnitionResult(object):
    pass


def ignition(thermo, kin, T0, p, Y0, t_max=1.0, dT_ignite=None, rtol=1e-4):
    """Adiabatic constant-pressure reactor.  Ignition delay = time of the maximum dT/dt.
    Returns IgnitionResult(tau, T_final, t, T, converged, steps).  If the mixture does not ignite
    before t_max, tau is None."""
    n = thermo.n
    W = thermo.W

    def f(y):
        T, Y = y[0], y[1:]
        Y = [v if v > 0.0 else 0.0 for v in Y]
        rho = thermo.rho(T, p, Y)
        dY = kin.mass_rates(T, rho, Y)
        hs = thermo.h_species(T)
        dT = -sum(hs[i] * dY[i] for i in range(n)) / thermo.cp(T, Y)
        return [dT] + dY

    y0 = [T0] + list(Y0)
    atol = [1e-3] + [1e-12] * n
    ts, Ts, rates = [0.0], [T0], [0.0]

    def cb(t, y, fy):
        ts.append(t)
        Ts.append(y[0])
        rates.append(fy[0])
        # stop once the temperature has risen well beyond the ignition event and is flattening
        if dT_ignite is not None and y[0] > T0 + dT_ignite and fy[0] < 0.01 * max(rates):
            return True
        return len(rates) > 20 and max(rates) > 1e4 * max(rates[:3]) + 1.0 and fy[0] < 1e-3 * max(rates)
    t, y, steps = integrate(f, y0, t_max, 1e-9, atol, rtol, cb, positive=list(range(1, n + 1)))
    res = IgnitionResult()
    res.steps, res.t, res.T, res.Y = steps, ts, Ts, y[1:]
    res.T_final = y[0]
    k = max(range(len(rates)), key=lambda i: rates[i])
    rise = max(Ts) - T0
    res.tau = ts[k] if rise > 50.0 and k > 0 else None
    res.max_rate = rates[k]
    return res
