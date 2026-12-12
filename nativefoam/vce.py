"""Vapour-cloud burn-up models of the massTransfer script `gasoline_cylinder_VCE.py`, for `nativefoam calc vce`:
the discrete explosion-feedback model, the continuous model with fuel limitation, and the buoyant plume that feeds them.

These are the screening formulas of that script (constants as in the script); they are not validated consequence models.
Standard library only.
"""
import math

from . import NativeFoamError

TAU_COEFF = 0.9          # burn time of a vapour mass M: tau = 0.9 M^0.25 [s] (M in kg)
TAU_EXP = 0.25
GROWTH = 1.822           # growth rate coefficient of the continuous model, dm/dt = GROWTH m^0.75 (1 - M/M_total)


def burn_time(mass):
    """Time [s] for a vapour mass [kg] to burn: 0.9 M^0.25."""
    return TAU_COEFF * mass ** TAU_EXP


def feedback_steps(M_total, M0, r):
    """Discrete explosion-feedback model: each step burns r x the mass of the previous one (the vapour made available by its blast),
    a step takes 0.9 M^0.25 s, the last step is capped by the remaining liquid.  Returns rows (step, time s, cumulative burned kg)."""
    if M0 <= 0.0 or r <= 1.0 or M_total <= 0.0:
        raise NativeFoamError("vce needs M_total > 0, M0 > 0 and a growth factor r > 1")
    M = [M0]
    t = [burn_time(M0)]
    C = [M0]
    LC = [0.0]
    while LC[-1] < M_total:
        Mi = r * M[-1]
        if LC[-1] + Mi > M_total - LC[-1]:
            Mi = M_total - LC[-1]
        M.append(Mi)
        t.append(t[-1] + burn_time(Mi))
        C.append(C[-1] + Mi)
        LC.append(LC[-1] + Mi)
        if len(M) > 10000:
            raise NativeFoamError("the feedback model does not terminate: check M_total, M0 and r")
    return [(i, t[i], C[i]) for i in range(len(M))]


def continuous_model(M_total, M0, dt=0.1, growth=GROWTH, t_max=3600.0):
    """Continuous model with fuel limitation (explicit Euler): dm/dt = growth m^0.75 (1 - M/M_total), dM/dt = m / (0.9 m^0.25).
    Returns (end time s, rows (t, burning mass m, cumulative M) every 0.5 s)."""
    m, M, t = M0, 0.0, 0.0
    rows = [(0.0, m, M)]
    steps = 0
    while M < M_total and m > 0.0 and t < t_max:
        steps += 1
        t = steps * dt
        m += growth * m ** 0.75 * (1.0 - M / M_total) * dt
        m = max(m, 0.0)
        M += (m / (TAU_COEFF * m ** TAU_EXP) if m > 0.0 else 0.0) * dt
        M = min(M, M_total)
        if steps % int(round(0.5 / dt)) == 0 or M >= M_total:
            rows.append((round(t, 3), m, M))
    return t, rows


def plume(z, alpha=0.1, B0=0.061):
    """Turbulent point-source plume (Morton, Taylor and Turner 1956) of buoyancy flux B0 [m4/s3] at height z [m]:
    (radius = 6 alpha z / 5, centre-line velocity, reduced gravity)."""
    r = 6.0 * alpha / 5.0 * z
    u = 5.0 / (6.0 * alpha) * (9.0 / (10.0 * alpha)) ** (1.0 / 3.0) * B0 ** (1.0 / 3.0) * z ** (-1.0 / 3.0)
    g = 5.0 / (6.0 * alpha) * (9.0 / (10.0 * alpha)) ** (-1.0 / 3.0) * B0 ** (2.0 / 3.0) * z ** (-5.0 / 3.0)
    return r, u, g
