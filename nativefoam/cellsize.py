"""Detonation cell size from the ZND structure: the kinetic correlation of Gavrikov et al. and the quantities it needs.

Gavrikov, Efimenko & Dorofeev, "A model for detonation cell size prediction from chemical kinetics",
Combustion and Flame 120 (2000) 19-33:

    ln(lambda/delta) = Y (a Y - b) + X (c X - d + (e - f Y) Y) + g ln Y + h ln X + Y (i/X - k/X^m) - j,
    X = Ea / (R T_ps),  Y = T_vN / T_0,

with delta the ZND reaction-zone length, T_vN the von Neumann temperature of the CJ detonation, T_0 the initial temperature,
T_ps the post-shock temperature of a shock of 1.3 D_CJ and Ea the effective activation energy of the induction time.
The constants are those of the paper (3 < X < 16 and 1.5 < Y < 8 is the range it was fitted in).

The definitions follow the paper as used by the open implementation of the model (delta: distance from the shock to the point where
the flow Mach number relative to the wave is 0.75; Ea / R = ln(tau_1 / tau_2) / (1/T_vN,1 - 1/T_vN,2) from the induction times behind
shocks of D_CJ and 1.6 D_CJ).  Differences with the paper: nativeFoam takes the induction time from the ZND structure of each wave
(the time of the maximum of d xi/dx) and not from a constant-volume explosion, and the CJ state is the equilibrium one of `calc cj`.
Standard library only.
"""
import math

from . import NativeFoamError
from . import detonation as DT

GAV = dict(a=-0.007843787493, b=0.1777662961, c=0.02371845901, d=1.477047968, e=0.1545112957, f=0.01547021569,
           g=-1.446582357, h=8.730494354, i=4.599907939, j=7.443410379, k=0.4058325462, m=1.453392165)
X_RANGE = (3.0, 16.0)
Y_RANGE = (1.5, 8.0)
B_INITIATION = 200.0          # E_c = B rho_0 D_CJ^2 lambda^3 (Benedick et al. 1986; Shepherd 1997), spherical initiation
CHANNEL_WIDTH = (3.0, 6.0)    # critical width of a rectangular channel, in cell widths (range quoted in the literature)


def gavrikov_ratio(Ea_over_R, T_ps, T_vn, T0):
    """lambda / delta from the correlation; Ea_over_R in K."""
    X = Ea_over_R / T_ps
    Y = T_vn / T0
    if X <= 0.0:
        raise NativeFoamError("the effective activation energy is not positive (the induction time does not fall with temperature)")
    g = GAV
    ln = (Y * (g["a"] * Y - g["b"]) + X * (g["c"] * X - g["d"] + (g["e"] - g["f"] * Y) * Y) + g["g"] * math.log(Y)
          + g["h"] * math.log(X) + Y * (g["i"] / X - g["k"] / X ** g["m"]) - g["j"])
    return math.exp(ln), X, Y


def mach_length(z, th, level=0.75):
    """Distance from the shock to the point where the flow Mach number relative to the wave reaches `level` (None if it does not)."""
    p = z.profile
    prev = None
    for i in range(len(p["x"])):
        M = p["w"][i] / th.sound_speed(p["T"][i], p["Y"][i])
        if prev is not None and prev < level <= M:
            a = (level - prev) / (M - prev)
            return p["x"][i - 1] + a * (p["x"][i] - p["x"][i - 1])
        prev = M
    return None


def effective_activation(th, kin, Y1, T1, p1, cj, z1, overdrive=1.6):
    """(Ea/R [K], tau_1, tau_2, T_vN,1, T_vN,2): effective activation energy from the induction times of the CJ wave (`z1`) and of
    an overdriven wave at `overdrive` x D_CJ."""
    z2 = DT.znd(th, kin, Y1, T1, p1, overdrive * cj.D, cj=cj)
    if not z1.t_ind or not z2.t_ind:
        raise NativeFoamError("no induction time found for the overdriven wave")
    T_a, T_b = z1.vn.T, z2.vn.T
    ea = math.log(z1.t_ind / z2.t_ind) / (1.0 / T_a - 1.0 / T_b)
    return ea, z1.t_ind, z2.t_ind, T_a, T_b


def gavrikov(th, kin, Y1, T1, p1, cj, z1):
    """Cell size by the Gavrikov correlation: dict with lambda, delta, Ea/R, X, Y, T_ps, tau_1, tau_2 and range warnings."""
    delta = mach_length(z1, th, 0.75)
    if delta is None:
        raise NativeFoamError("the ZND flow did not reach Mach 0.75 before the integration stopped (xi = 0.98)")
    ea, t1, t2, Tvn1, Tvn2 = effective_activation(th, kin, Y1, T1, p1, cj, z1)
    T_ps = DT.frozen_shock(th, Y1, T1, p1, 1.3 * cj.D).T
    ratio, X, Y = gavrikov_ratio(ea, T_ps, z1.vn.T, T1)
    out = dict(lam=ratio * delta, delta=delta, ratio=ratio, Ea_R=ea, X=X, Y=Y, T_ps=T_ps, T_vn=z1.vn.T, tau1=t1, tau2=t2)
    warn = []
    if not X_RANGE[0] <= X <= X_RANGE[1]:
        warn.append("Ea/(R T_ps) = %.2f is outside the fitted range %g-%g" % (X, X_RANGE[0], X_RANGE[1]))
    if not Y_RANGE[0] <= Y <= Y_RANGE[1]:
        warn.append("T_vN/T_0 = %.2f is outside the fitted range %g-%g" % (Y, Y_RANGE[0], Y_RANGE[1]))
    out["warnings"] = warn
    return out


def critical_initiation_energy(rho0, D_cj, cell, B=B_INITIATION):
    """Direct-initiation energy of a spherical detonation [J]: E_c = B rho_0 D_CJ^2 lambda^3 (B ~ 200)."""
    return B * rho0 * D_cj ** 2 * cell ** 3


def critical_channel_width(cell):
    """Range of critical widths [m] of a rectangular channel (3 to 6 cell widths)."""
    return CHANNEL_WIDTH[0] * cell, CHANNEL_WIDTH[1] * cell
