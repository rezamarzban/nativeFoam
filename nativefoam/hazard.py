"""Closed-form engineering estimates used by `nativefoam calc cellsize | blast | bleve | mixing`.

Nothing here needs a mechanism; the cell-size command combines these formulas with the ZND lengths of
`detonation.znd`.  Every function is a published correlation or a textbook relation (named in its docstring);
they are order-of-magnitude tools for planning a simulation, not validated safety calculations.

Units: SI (m, kg, s, Pa, K, J) unless a name says otherwise.
"""
import math

from . import NativeFoamError

P_ATM = 101325.0
E_TNT = 4.6e6                      # J/kg (4.184e6 is the other common choice)


# ----------------------------------------------------------------- detonation cell size, DDT criteria
def cell_size_from_induction(x_ind, factor):
    """lambda = factor * Delta_i  (Shchelkin-Troshin type correlation; the factor is empirical and mixture dependent)."""
    return factor * x_ind


def critical_tube_diameter(cell):
    """d_c ~ 13 lambda: smallest circular tube that still transmits a detonation (Mitrofanov and Soloukhin; Lee)."""
    return 13.0 * cell


def single_head_spin_diameter(cell):
    """d ~ lambda / pi: below this the detonation can only propagate as a single-head spin."""
    return cell / math.pi


def ddt_size_limit(cell):
    """Dorofeev-type criterion: DDT needs a characteristic size L >= 7 lambda (a screening criterion for deflagration-to-detonation transition)."""
    return 7.0 * cell


# ------------------------------------------------------------------------------------- blast waves
def kinney_graham(Z):
    """Side-on overpressure ratio p_s / p_0 of a TNT free-air burst at scaled distance Z [m / kg^(1/3)]
    (Kinney and Graham, 1985).  A fit of experimental data, usable for roughly 0.05 < Z < 40."""
    if Z <= 0:
        raise NativeFoamError("scaled distance must be > 0")
    num = 808.0 * (1.0 + (Z / 4.5) ** 2)
    den = math.sqrt(1.0 + (Z / 0.048) ** 2) * math.sqrt(1.0 + (Z / 0.32) ** 2) * math.sqrt(1.0 + (Z / 1.35) ** 2)
    return num / den


def scaled_distance_for(ratio):
    """Z at which the Kinney-Graham overpressure ratio equals `ratio` (the fit decreases monotonically with Z)."""
    if ratio <= 0:
        raise NativeFoamError("overpressure ratio must be > 0")
    lo, hi = 1e-3, 1e3
    if not kinney_graham(hi) < ratio < kinney_graham(lo):
        raise NativeFoamError("overpressure ratio %.3g is outside the range of the fit" % ratio)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if kinney_graham(mid) > ratio:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def tnt_mass(energy, efficiency=1.0, e_tnt=E_TNT):
    """TNT-equivalent mass W = efficiency * E / E_TNT."""
    return efficiency * energy / e_tnt


def brode_energy(p_vessel, volume, gamma, p0=P_ATM):
    """Energy of a bursting gas sphere/vessel (Brode): E = (p1 - p0) V / (gamma - 1)."""
    if gamma <= 1.0:
        raise NativeFoamError("gamma must be > 1")
    return (p_vessel - p0) * volume / (gamma - 1.0)


def sphere_radius(volume):
    return (3.0 * volume / (4.0 * math.pi)) ** (1.0 / 3.0)


def sphere_volume(radius):
    return 4.0 / 3.0 * math.pi * radius ** 3


def hot_sphere_pressure(energy, radius, gamma, p0=P_ATM):
    """Pressure of a sphere of radius r that holds `energy` as internal-energy excess: p = p0 + (gamma - 1) E / V."""
    return p0 + (gamma - 1.0) * energy / sphere_volume(radius)


# ------------------------------------------------------------------------------------------ BLEVE
def superheat_limit_temperature(Tc_K, factor=0.895):
    """Superheat limit temperature, SLT ~ 0.895 Tc (K)."""
    return factor * Tc_K


def flash_fraction(cp, dT, h_fg):
    """Adiabatic flash fraction f = cp (T_rupture - T_boil) / h_fg, limited to [0, 1]  (cp, h_fg in the same energy unit)."""
    return max(0.0, min(1.0, cp * dT / h_fg))


def fireball_diameter(mass):
    """Maximum fireball diameter D = 5.8 m^(1/3) (Roberts, as used in the CCPS guidelines)."""
    return 5.8 * mass ** (1.0 / 3.0)


def fireball_duration_roberts(mass):
    """t = 0.45 m^(1/3) s for m < 30 000 kg (Roberts), the shorter-duration correlation."""
    return 0.45 * mass ** (1.0 / 3.0)


def fireball_duration_power_law(mass):
    """t = 0.9 m^(1/4) s, a power-law fit of fireball duration (it exceeds Roberts' correlation below about 4000 kg)."""
    return 0.9 * mass ** 0.25


def hydraulic_pressure_rise(alpha, beta, dT):
    """Pressure rise of a liquid-full, rigid vessel heated by dT: dP = alpha dT / beta
    (alpha: thermal expansion [1/K], beta: isothermal compressibility, in 1/(pressure unit); dP in that unit)."""
    return alpha * dT / beta


def antoine_temperature(P_bar, A, B, C):
    """Antoine equation solved for T [K]: log10 P = A - B / (T + C), P in bar."""
    if P_bar <= 0 or A - math.log10(P_bar) == 0:
        raise NativeFoamError("Antoine: pressure must be > 0")
    return B / (A - math.log10(P_bar)) - C


# a few liquids with illustrative property values (to be replaced by data of the fluid actually considered)
BLEVE_FLUIDS = {
    "propane": dict(Tb_C=-42.0, Tc_C=96.7, cp=2.5, h_fg=375.0, T_rupt_C=80.0, eta=0.25,
                    antoine=(4.53678, 1149.36, 24.906)),
    "gasoline": dict(Tb_C=100.0, Tc_C=280.0, cp=2.2, h_fg=350.0, T_rupt_C=220.0, eta=0.175, antoine=None),
}


# ------------------------------------------------------------------------- mixing / mass transfer
def grashof(g, d_rho, L, rho, nu):
    """Gr = g |d_rho| L^3 / (rho nu^2)."""
    return g * abs(d_rho) * L ** 3 / (rho * nu ** 2)


def sherwood_buoyant_plume(gr_sc):
    """Sh = 0.59 (Gr Sc)^(1/4): natural-convection correlation for a buoyant plume."""
    return 0.59 * gr_sc ** 0.25


def sherwood_compositional(Ra):
    """Sh = 0.13 Ra^(1/3): order-of-magnitude natural-convection correlation of the acetylene script."""
    return 0.13 * Ra ** (1.0 / 3.0) if Ra > 0 else 1.0


def diffusion_profile(z, t, L, D, c0, terms=400):
    """Concentration in a column 0 <= z <= L with a closed bottom (z = 0, no flux), an open top (z = L, c = 0) and a
    uniform initial concentration c0:
        c = (4 c0 / pi) sum_n (-1)^n / (2n+1) cos((2n+1) pi z / (2 L)) exp(-((2n+1) pi / (2 L))^2 D t).
    (Exact solution of the problem that finite differences solve; checked against an explicit scheme in the unit tests.)"""
    if t <= 0:
        return c0
    s = 0.0
    for n in range(terms):
        k = (2 * n + 1) * math.pi / (2.0 * L)
        e = math.exp(-k * k * D * t)
        if e < 1e-300:
            break
        s += (-1) ** n / (2 * n + 1) * math.cos(k * z) * e
    return 4.0 * c0 / math.pi * s


def volume_percent(c, c_air):
    """vol% = 100 c / (c_air + c) for a gas concentration c [mol/m3] in air of molar concentration c_air."""
    return 100.0 * c / (c_air + c)


def shrinking_core_moles(N0, tau, t):
    """Cumulative moles produced by a shrinking-core reaction that ends at t = tau: N0 (1 - (1 - t/tau)^3)."""
    return N0 if t >= tau else N0 * (1.0 - (1.0 - t / tau) ** 3)


def flammable_span(zs, vols, lel, uel):
    """(z_low, z_high) of the cells whose vol% lies in [LEL, UEL]; None if there are none."""
    inside = [z for z, v in zip(zs, vols) if lel <= v <= uel]
    return (min(inside), max(inside)) if inside else None
