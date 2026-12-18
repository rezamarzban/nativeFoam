"""Pre-run calculators for a mixture/case (they read the same case.py as nativefoam).

    nativefoam calc mixture     [CASE]   properties of the initial mixture (density, gamma, sound speed ...)
    nativefoam calc equilibrium [CASE]   adiabatic flame temperature / equilibrium composition
    nativefoam calc cj          [CASE]   Chapman-Jouguet speed and state, von Neumann state
    nativefoam calc znd         [CASE]   ZND reaction-zone lengths and mesh-resolution advice
    nativefoam calc ignition    [CASE]   constant-pressure autoignition delay
    nativefoam calc budget      [CASE]   time step and number of steps the case needs
    nativefoam calc cellsize    [CASE]   detonation cell-size estimate, tube-size criteria, mesh size and cell count
    nativefoam calc blast                 TNT equivalence, overpressure vs distance, bursting-sphere initial state
    nativefoam calc bleve                 flash fraction, superheat energy, fireball and blast of a BLEVE
    nativefoam calc mixing                gas release in a column: Gr, Sc, Sh, mixing times, vol% profiles, flammable span
    nativefoam calc flammability [CASE]   LEL / UEL of the mixture (Le Chatelier), Jones estimate, temperature / pressure corrections
    nativefoam calc vce                   vapour-cloud burn-up: explosion feedback model, continuous model, buoyant plume
    nativefoam calc nozzle      [CASE]   rocket nozzle: thrust, Isp, c*, CF, exit state; frozen / equilibrium / ideal-gas; sizing and angle
    nativefoam calc rocket                Tsiolkovsky equation: delta-v, mass ratio, propellant mass, payload fraction, burn time
    nativefoam calc oxfuel      [FUEL]   stoichiometric oxidiser/fuel ratio by mass (LOX and air) of fuel formulas
    nativefoam calc pde         [CASE]   pulse-detonation tube: charge mass, energy, detonation time, size criteria, impulse -> Isp

CASE: directory with case.py (or the file).  Without CASE give --mechanism and --composition.
Overrides: --T, --p, --composition H2:2,O2:1,N2:3.76, --species N2,H2,O2,..., --mechanism NAME.
Thermodynamics, equilibrium and rates use the *same* data files the solver reads (NASA-7 polynomials,
OpenFOAM reaction rates), so results are consistent with the simulation's chemistry.
"""
import argparse
import math
import sys
import time

from . import NativeFoamError
from . import mechanism as M
from . import thermo as TH
from . import equilibrium as EQ
from . import kinetics as K
from . import detonation as DT
from . import reactor as RX
from . import hazard as HZ
from . import cellsize as CS
from . import flammability as FL
from . import vce as VC
from . import propulsion as PR
from . import pde_model as PM


class Setup(object):
    """Mixture, mechanism and state the calculators work on."""


def _parse_composition(text):
    out = {}
    for item in text.split(","):
        if ":" not in item and "=" not in item:
            raise NativeFoamError("composition items look like H2:2 (got '%s')" % item)
        k, v = item.replace("=", ":").split(":")
        out[k.strip()] = float(v)
    return out


def setup(args):
    s = Setup()
    s.params = None
    if args.case:
        from . import params
        p = params.load(args.case)
        s.params = p
        mech = p.mech
        mole = dict(p.mole)
        s.T, s.p = p.temperature, p.pressure
        s.label = args.case
    else:
        if not args.composition:
            raise NativeFoamError("give a CASE directory or --composition (and --mechanism/--species)")
        mech = M.load(args.mechanism or "NH3-33")
        mole = {}
        s.T, s.p = 300.0, 101325.0
        s.label = "mechanism %s" % (args.mechanism or "NH3-33")
    if args.composition:
        mole = _parse_composition(args.composition)
    if args.species:
        mech = mech.subset(args.species.split(","))
    if args.T and not getattr(args, "T_list", None):
        s.T = args.T
    if args.p:
        s.p = args.p
    for sp in mole:
        if sp not in mech.species:
            raise NativeFoamError("species '%s' is not in the mechanism (%s)" % (sp, " ".join(mech.species)))
    s.mech = mech
    s.th = TH.Thermo(mech)
    s.mole = mole
    s.Y = s.th.dict_to_Y(mole)
    return s


def _kin(s):
    if not hasattr(s, "kin"):
        s.kin = K.Kinetics(s.mech, s.th)
    return s.kin


def _eq(s):
    if not hasattr(s, "eq"):
        s.eq = EQ.Equilibrium(s.th)
    return s.eq


def _top(names, X, floor):
    return ", ".join("%s %.4g" % (n, x) for n, x in sorted(zip(names, X), key=lambda t: -t[1]) if x > floor)


# ------------------------------------------------------------------- commands
def cmd_mixture(s, args):
    th, Y, T, p = s.th, s.Y, s.T, s.p
    X = th.Y_to_X(Y)
    print("%s" % s.label)
    print("state          : T = %g K, p = %g Pa" % (T, p))
    print("mole fractions : %s" % _top(th.names, X, 1e-12))
    print("mass fractions : %s" % _top(th.names, Y, 1e-12))
    W = th.mean_W(Y)
    print("molar mass     : %.5g kg/kmol   R = %.5g J/(kg K)" % (W, th.R_mix(Y)))
    print("density        : %.5g kg/m3" % th.rho(T, p, Y))
    print("cp, cv         : %.5g, %.5g J/(kg K)   gamma = %.5f" % (th.cp(T, Y), th.cv(T, Y), th.gamma(T, Y)))
    print("sound speed    : %.5g m/s" % th.sound_speed(T, Y))
    print("enthalpy       : %.6g J/kg (absolute)   chemical energy (hf298) %.6g J/kg" % (th.h(T, Y), th.hf(Y)))
    p_ = s.params
    if p_ is not None and p_.regions:
        print("\nregions (initial states):")
        for i, r in enumerate(p_.regions):
            Tr = r.get("T", T)
            pr = r.get("p", p)
            Yr = th.dict_to_Y(r["composition"]) if "composition" in r else Y
            print("  %d %-8s T = %g K  p = %g Pa  rho = %.4g kg/m3  c = %.5g m/s  gamma = %.4f"
                  % (i, r["shape"], Tr, pr, th.rho(Tr, pr, Yr), th.sound_speed(Tr, Yr), th.gamma(Tr, Yr)))
    return 0


def cmd_equilibrium(s, args):
    th, eq = s.th, _eq(s)
    if args.mode == "hp":
        h0 = th.h(s.T, s.Y)
        st = eq.hp(h0, s.p, s.Y)
        what = "adiabatic, isobaric (HP) from T0 = %g K" % s.T
    else:
        st = eq.tp(s.T, s.p, eq.element_amounts(s.Y), y0=s.Y)
        what = "fixed T and p (TP)"
    print("%s: equilibrium %s" % (s.label, what))
    print("T = %.2f K   p = %g Pa   rho = %.5g kg/m3   molar mass = %.5g kg/kmol"
          % (st.T, st.p, st.rho, st.W))
    print("gamma (frozen at the product state) = %.4f   cp = %.5g J/(kg K)"
          % (th.gamma(st.T, st.Y), th.cp(st.T, st.Y)))
    print("mole fractions >= %g:\n  %s" % (args.min_x, _top(th.names, st.X, args.min_x)))
    return 0


def cj_state(s):
    return DT.chapman_jouguet(s.th, _eq(s), s.Y, s.T, s.p)


def cmd_cj(s, args):
    t0 = time.time()
    cj, vn = cj_state(s)
    print("%s   initial state T = %g K, p = %g Pa" % (s.label, s.T, s.p))
    print("Chapman-Jouguet (equilibrium products), computed in %.1f s" % (time.time() - t0))
    print("  D_CJ     = %.2f m/s   (Mach %.2f)" % (cj.D, cj.D / s.th.sound_speed(s.T, s.Y)))
    print("  p_CJ     = %.5g Pa  (%.2f x p0)" % (cj.p, cj.p / s.p))
    print("  T_CJ     = %.1f K" % cj.T)
    print("  rho_CJ   = %.5g kg/m3  (%.3f x rho0)" % (cj.rho, cj.rho / cj.rho1))
    print("  u_CJ     = %.2f m/s lab-frame product velocity;  wave-frame w = %.2f m/s (= equilibrium sound speed)"
          % (cj.u, cj.w))
    print("  products : %s" % _top(s.th.names, cj.X, 1e-3))
    print("von Neumann spike (frozen shock at D_CJ)")
    print("  p_vN = %.5g Pa (%.2f x p0)   T_vN = %.1f K   rho_vN = %.5g   u_vN = %.2f m/s"
          % (vn.p, vn.p / s.p, vn.T, vn.rho, vn.u))
    return 0


def _mesh_h(s):
    """Smallest cell edge of the case's mesh [m] (None without a case)."""
    p = s.params
    if p is None:
        return None
    from . import gmsh, polymesh
    from .cli import PATCH_TYPE
    gm = gmsh.read(p.mesh_path)
    over = dict((n, PATCH_TYPE[b["type"]]) for n, b in p.boundaries.items())
    pm = polymesh.build(gm, p.scale, p.thickness, over)
    polymesh.check(pm)
    s.mesh_cells = pm.n_cells
    return pm.h_min


def verdict(cells):
    if cells < 5:
        return "very coarse: the reaction zone is not resolved (demonstration only)"
    if cells < 10:
        return "coarse: qualitative at best"
    if cells < 20:
        return "moderate: front speed reasonable, structure under-resolved"
    return "fine: reaction-zone structure resolved (rule of thumb)"


def cmd_znd(s, args):
    t0 = time.time()
    cj, vn = cj_state(s)
    D = cj.D * args.overdrive
    z = DT.znd(s.th, _kin(s), s.Y, s.T, s.p, D, cj=cj)
    print("%s   initial state T = %g K, p = %g Pa" % (s.label, s.T, s.p))
    print("ZND structure at D = %.1f m/s (%.3g x D_CJ), computed in %.1f s (%d profile points)"
          % (D, args.overdrive, time.time() - t0, len(z.profile["t"])))
    print("  von Neumann state: p = %.5g Pa, T = %.1f K, rho = %.4g kg/m3, w = %.1f m/s"
          % (z.vn.p, z.vn.T, z.vn.rho, z.vn.w))
    print("  progress variable xi = (q_vN - q)/(q_vN - q_CJ), q = chemical energy of the mixture; reached %.3f"
          % z.reached)

    def row(name, x, t):
        print("  %-34s %s  (%s)" % (name, ("%.4g m" % x) if x is not None else "not reached",
                                    ("%.4g s" % t) if t is not None else "-"))
    row("induction length (max dxi/dx)", z.x_ind, z.t_ind)
    row("xi = 0.1", z.x10, z.t10)
    row("half-reaction length (xi = 0.5)", z.x50, z.t50)
    row("xi = 0.9", z.x90, z.t90)
    if args.csv:
        pr = z.profile
        with open(args.csv, "w") as f:
            f.write("t,x,T,p,rho,w,xi\n")
            for i in range(len(pr["t"])):
                f.write("%.9g,%.9g,%.7g,%.9g,%.7g,%.7g,%.7g\n"
                        % (pr["t"][i], pr["x"][i], pr["T"][i], pr["p"][i], pr["rho"][i], pr["w"][i], pr["xi"][i]))
        print("wrote %s" % args.csv)
    h = _mesh_h(s)
    if h is not None and z.x_ind:
        print("\nresolution of this case's mesh (smallest cell edge h = %.4g m, %d cells):" % (h, s.mesh_cells))
        print("  cells per induction length : %.2f   ->  %s" % (z.x_ind / h, verdict(z.x_ind / h)))
        if z.x50:
            print("  cells per half-reaction len: %.2f" % (z.x50 / h))
        print("  for 20 cells per induction length use h <= %.4g m" % (z.x_ind / 20.0))
        print("  (rule of thumb from detonation-simulation practice; check by refining the mesh)")
    return 0


def cmd_ignition(s, args):
    kin = _kin(s)
    temps = [float(v) for v in args.T_list.split(",")] if getattr(args, "T_list", None) else [s.T]
    print("%s   p = %g Pa   constant-pressure adiabatic reactor, tau = time of max dT/dt" % (s.label, s.p))
    print("%10s %14s %12s" % ("T0 [K]", "tau [s]", "T_end [K]"))
    for T0 in temps:
        r = RX.ignition(s.th, kin, T0, s.p, s.Y, t_max=args.tmax)
        print("%10.1f %14s %12.1f" % (T0, ("%.5g" % r.tau) if r.tau else "no ignition", r.T_final))
    return 0


def cmd_budget(s, args):
    p = s.params
    if p is None:
        raise NativeFoamError("'budget' needs a CASE (it uses the mesh and the time-step settings)")
    th = s.th
    h = _mesh_h(s)
    speeds = [("ambient", th.sound_speed(s.T, s.Y))]
    for i, r in enumerate(p.regions):
        Tr = r.get("T", s.T)
        Yr = th.dict_to_Y(r["composition"]) if "composition" in r else s.Y
        u = r.get("U", p.velocity)
        speeds.append(("region %d" % i, th.sound_speed(Tr, Yr) + math.sqrt(sum(v * v for v in u))))
    try:
        cj, _ = cj_state(s)
        speeds.append(("CJ detonation", cj.D))
    except NativeFoamError:
        pass
    smax = max(v for _, v in speeds)
    co = min(p.max_co, p.max_acoustic_co)
    dt = min(co * h / smax, p.max_dt)
    steps = p.end_time / dt
    print("case %s: %d cells, smallest cell edge %.4g m" % (args.case, s.mesh_cells, h))
    for name, v in speeds:
        print("  signal speed %-14s %.5g m/s" % (name, v))
    print("time step     : ~ %.3g s  (Co = %g, h = %.4g m, fastest speed %.5g m/s, max_dt %g)"
          % (dt, co, h, smax, p.max_dt))
    print("end_time %g s -> about %.3g steps, %.3g cell-updates" % (p.end_time, steps, steps * s.mesh_cells))
    print("writes        : %d output times (write_every %g s)" % (int(p.end_time / p.write_every + 1e-9), p.write_every))
    print("(an estimate from the initial state; the solver adapts dt and chemistry cost varies strongly)")
    return 0


# ------------------------------------------------------- cell size, blast, BLEVE, mixing (nativefoam.hazard)
def _fmt_len(x):
    return "%.4g m (%.4g mm)" % (x, x * 1e3)


def cmd_cellsize(s, args):
    cj, vn = cj_state(s)
    z = DT.znd(s.th, _kin(s), s.Y, s.T, s.p, cj.D, cj=cj)
    if not z.x_ind:
        raise NativeFoamError("no induction length found (the mixture does not react behind the von Neumann shock)")
    A = args.factor
    cell = HZ.cell_size_from_induction(z.x_ind, A)
    print("%s   initial state T = %g K, p = %g Pa" % (s.label, s.T, s.p))
    print("ZND at D_CJ = %.1f m/s: induction length Delta_i = %s, half-reaction length %s"
          % (cj.D, _fmt_len(z.x_ind), _fmt_len(z.x50) if z.x50 else "not reached"))
    print("\ndetonation cell size  lambda = A * Delta_i  (empirical, mixture dependent)")
    print("  A = %-5g lambda = %s%s" % (A, _fmt_len(cell), "   <- used below" if args.use == "factor" else ""))
    for a in (10.0, 50.0):
        if a != A:
            print("  A = %-5g lambda = %s" % (a, _fmt_len(a * z.x_ind)))
    print("  The factor A varies strongly between mixtures: treat lambda as an order of magnitude and check it")
    print("  against measured cell sizes of the mixture (e.g. the Caltech detonation database) when available.")
    gav = None
    if not args.no_gavrikov:
        t0 = time.time()
        try:
            gav = CS.gavrikov(s.th, _kin(s), s.Y, s.T, s.p, cj, z)
        except NativeFoamError as e:
            print("\nGavrikov kinetic correlation: not available (%s)" % e)
        if gav:
            print("\nkinetic correlation of Gavrikov, Efimenko and Dorofeev (2000), computed in %.0f s" % (time.time() - t0))
            print("  reaction length delta (flow Mach number 0.75 behind the shock) = %s" % _fmt_len(gav["delta"]))
            print("  effective activation energy Ea/R = %.0f K  (induction times %.3g s at D_CJ and %.3g s at 1.6 D_CJ)"
                  % (gav["Ea_R"], gav["tau1"], gav["tau2"]))
            print("  Ea/(R T_ps) = %.2f (T_ps = %.0f K behind a 1.3 D_CJ shock),  T_vN/T_0 = %.2f" % (gav["X"], gav["T_ps"], gav["Y"]))
            print("  lambda = %.1f x delta = %s   (%.1f x the induction length)%s"
                  % (gav["ratio"], _fmt_len(gav["lam"]), gav["lam"] / z.x_ind, "   <- used below" if args.use == "gavrikov" else ""))
            for w in gav["warnings"]:
                print("  WARNING: %s: the correlation is extrapolated" % w)
            print("  An estimate to a factor of 2-3: it depends on the mechanism and was fitted to detailed-kinetics ZND results, so check it")
            print("  against a measured cell size of the mixture when one is available.")
            if args.use == "gavrikov":
                cell = gav["lam"]
    if args.use == "gavrikov" and not gav:
        raise NativeFoamError("--use gavrikov: the correlation is not available for this mixture (see above) or was switched off")
    print("\nsize criteria for this lambda")
    print("  critical tube diameter   d_c ~ 13 lambda   = %s   (smaller tubes do not transmit the detonation)"
          % _fmt_len(HZ.critical_tube_diameter(cell)))
    print("  single-head spin limit   d ~ lambda / pi   = %s" % _fmt_len(HZ.single_head_spin_diameter(cell)))
    print("  DDT size criterion       L >= 7 lambda     = %s   (Dorofeev-type: a characteristic size below this does not make DDT)"
          % _fmt_len(HZ.ddt_size_limit(cell)))
    lo, hi = CS.critical_channel_width(cell)
    print("  critical channel width   w_c ~ 3-6 lambda  = %s to %s   (rectangular channel, cellular detonations)" % (_fmt_len(lo), _fmt_len(hi)))
    rho0 = s.th.rho(s.T, s.p, s.Y)
    Ec = CS.critical_initiation_energy(rho0, cj.D, cell)
    print("  direct initiation energy E_c ~ 200 rho0 D_CJ^2 lambda^3 = %.4g J  (= %.4g kg TNT at %.3g MJ/kg; spherical, order of magnitude)"
          % (Ec, Ec / HZ.E_TNT, HZ.E_TNT / 1e6))
    n = args.cells_per_induction
    h = z.x_ind / n
    print("\nmesh size")
    print("  %g cells per induction length  ->  h <= %s;  that is %.0f cells per lambda" % (n, _fmt_len(h), cell / h))
    hc = _mesh_h(s)
    if hc is not None:
        print("  this case's mesh: smallest cell edge %.4g m (%d cells): %.2f cells per induction length (%s), %.1f cells per lambda"
              % (hc, s.mesh_cells, z.x_ind / hc, verdict(z.x_ind / hc), cell / hc))
    if args.diameter:
        Dm = args.diameter
        L = args.length or Dm
        c2 = (Dm / h) * (L / h)
        c3 = math.pi / 4.0 * Dm * Dm * L / h ** 3
        print("  channel/tube %.4g m wide and %.4g m long at h = %.4g m:  about %.3g cells in 2-D, %.3g cells in 3-D (round tube)"
              % (Dm, L, h, c2, c3))
        print("  tube diameter / lambda = %.1f  (%s)" % (Dm / cell, "above d_c" if Dm >= HZ.critical_tube_diameter(cell)
                                                        else "below d_c: the detonation may fail"))
    return 0


def _blast_report(E, eff, args, label):
    W = HZ.tnt_mass(E, eff, args.tnt_energy)
    if args.surface:
        W *= 1.8
    print("energy %s: %.4g J  ->  TNT equivalent W = %.4g kg%s  (E_TNT = %.4g J/kg, efficiency %g)"
          % (label, E, W, " (x1.8 surface-burst reflection)" if args.surface else "", args.tnt_energy, eff))
    if W <= 0:
        raise NativeFoamError("the energy is not positive: no blast wave")
    w13 = W ** (1.0 / 3.0)
    print("\nside-on overpressure of a TNT free-air burst (Kinney-Graham fit, Z = R / W^(1/3), W^(1/3) = %.4g kg^(1/3))" % w13)
    print("%12s %12s %12s" % ("p_s [kPa]", "Z [m/kg^1/3]", "R [m]"))
    for kpa in args.overpressure:
        try:
            Z = HZ.scaled_distance_for(kpa * 1e3 / HZ.P_ATM)
            print("%12g %12.3f %12.4g" % (kpa, Z, Z * w13))
        except NativeFoamError as e:
            print("%12g   %s" % (kpa, e))
    print("\nscaled distances of common damage thresholds")
    for name, Z in (("glass breakage", 14.5), ("eardrum damage", 3.7), ("lung injury", 2.8)):
        print("  %-15s Z = %-5g p_s = %7.2f kPa   R = %.4g m" % (name, Z, HZ.kinney_graham(Z) * HZ.P_ATM / 1e3, Z * w13))
    for R in args.distance:
        Z = R / w13
        print("  at R = %g m: Z = %.3f, p_s = %.4g kPa" % (R, Z, HZ.kinney_graham(Z) * HZ.P_ATM / 1e3))
    return W


def cmd_blast(args):
    gamma = args.gamma if args.gamma is not None else 1.4
    sym = args.symmetry
    if args.energy is None and not (args.vessel_p and args.vessel_v) and args.tnt_mass is None:
        raise NativeFoamError("give --energy J, --tnt-mass kg or --vessel-p Pa --vessel-v m3")
    r_v = None
    if args.vessel_p and args.vessel_v:
        E = HZ.brode_energy(args.vessel_p, args.vessel_v, gamma)
        r_v = HZ.sphere_radius(args.vessel_v)
        label = "of the burst vessel (Brode, p = %.4g Pa, V = %.4g m3, gamma = %g)" % (args.vessel_p, args.vessel_v, gamma)
        eff = args.efficiency
    elif args.tnt_mass is not None:
        E = args.tnt_mass * args.tnt_energy
        label = "of %.4g kg TNT" % args.tnt_mass
        eff = 1.0
    else:
        E = args.energy
        label = "given"
        eff = args.efficiency
    _blast_report(E, eff, args, label)
    print("\nCFD initial condition (a hot sphere in the octant/sector of the domain: blast3d style)")
    r = args.radius or r_v
    if r is None:
        print("  give --radius m (the radius of the hot sphere in the mesh) or --vessel-p/--vessel-v")
        return 0
    T0 = args.T if args.T else 300.0
    print("  sphere radius %.4g m, volume %.4g m3; 1/%g of the sphere in the domain -> energy in the domain %.4g J"
          % (r, HZ.sphere_volume(r), sym, E / sym))
    if args.vessel_p and args.vessel_v and not args.radius:
        p_s, T_s = args.vessel_p, T0
        print("  the vessel gas itself: p = %.5g Pa (%.1f x p0) at the vessel temperature T = %g K (--T)" % (p_s, p_s / HZ.P_ATM, T_s))
    else:
        p_s = HZ.hot_sphere_pressure(E, r, gamma)
        T_s = T0 * p_s / HZ.P_ATM
        print("  energy as a uniform pressure rise: p = %.5g Pa (%.1f x p0); heated at constant (ambient) density from T0 = %g K: T = %.1f K"
              % (p_s, p_s / HZ.P_ATM, T0, T_s))
        if T_s > 6000.0:
            print("  WARNING: T is above the 6000 K limit of the thermodynamic data; use a larger --radius (or less energy)")
    print("  case.py:  regions = [dict(shape=\"sphere\", center=(0, 0, 0), radius=%.5g, p=%.6g, T=%.1f)]" % (r, p_s, T_s))
    print("  (gamma = %g is a free choice; for a combustion kernel use the real mixture's gamma from `calc mixture`)" % gamma)
    return 0


def cmd_bleve(args):
    d = dict(HZ.BLEVE_FLUIDS.get(args.fluid, {})) if args.fluid else {}
    if args.fluid and args.fluid not in HZ.BLEVE_FLUIDS:
        raise NativeFoamError("--fluid: %s" % " or ".join(sorted(HZ.BLEVE_FLUIDS)))
    for key, val in (("Tb_C", args.Tb), ("Tc_C", args.Tc), ("cp", args.cp), ("h_fg", args.hfg),
                     ("T_rupt_C", args.Trupt), ("eta", args.efficiency)):
        if val is not None:
            d[key] = val
    need = ("Tb_C", "Tc_C", "cp", "h_fg", "T_rupt_C")
    miss = [k for k in need if k not in d]
    if args.mass is None or miss:
        raise NativeFoamError("give --mass kg and --fluid propane|gasoline, or all of --Tb --Tc --cp --hfg --Trupt "
                              "(missing: %s)" % (", ".join(["mass"] * (args.mass is None) + miss)))
    m = args.mass
    eta = d.get("eta", 0.25)
    dT = d["T_rupt_C"] - d["Tb_C"]
    slt = HZ.superheat_limit_temperature(d["Tc_C"] + 273.15) - 273.15
    f = HZ.flash_fraction(d["cp"], dT, d["h_fg"])
    E = m * d["cp"] * dT * 1e3
    print("BLEVE of %.4g kg (T_boil %g C, T_crit %g C, cp %g kJ/kg/K, h_fg %g kJ/kg, rupture at %g C)"
          % (m, d["Tb_C"], d["Tc_C"], d["cp"], d["h_fg"], d["T_rupt_C"]))
    print("  superheat limit temperature (0.895 Tc) : %.1f C   rupture temperature is %s"
          % (slt, "above it (a BLEVE is possible)" if d["T_rupt_C"] >= slt else "below it"))
    print("  flash fraction f = cp dT / h_fg        : %.3f   flashed mass %.4g kg   (an overestimate for mixtures)" % (f, f * m))
    print("  superheat energy m cp dT               : %.4g kJ;  blast fraction %g -> blast energy %.4g kJ" % (E / 1e3, eta, eta * E / 1e3))
    mf = f * m
    print("  fireball (flashed mass %.4g kg)        : D = %.3g m (5.8 m^1/3);  duration %.3g s (Roberts 0.45 m^1/3) to %.3g s (power law 0.9 m^1/4)"
          % (mf, HZ.fireball_diameter(mf), HZ.fireball_duration_roberts(mf), HZ.fireball_duration_power_law(mf)))
    ant = tuple(args.antoine) if args.antoine else d.get("antoine")
    if args.prupt and ant:
        print("  rupture temperature at %g bar (Antoine) : %.1f C" % (args.prupt, HZ.antoine_temperature(args.prupt, *ant) - 273.15))
    if args.alpha and args.beta and args.dT_heat:
        dP = HZ.hydraulic_pressure_rise(args.alpha, args.beta, args.dT_heat)
        print("  liquid-full vessel heated by %g K       : hydraulic pressure rise %.4g MPa (%.0f bar), beta in 1/MPa"
              % (args.dT_heat, dP, dP * 10.0))
    print()
    args.efficiency = 1.0
    _blast_report(eta * E, 1.0, args, "of the blast fraction")
    return 0



def cmd_flammability(s, args):
    mole = dict((k, v) for k, v in s.mole.items() if v > 0.0)

    def nO2_of(sp):
        e = s.mech.elements(sp)
        return e.get("C", 0) + e.get("H", 0) / 4.0 - e.get("O", 0) / 2.0
    r = FL.flammability(mole, nO2_of, s.T, s.p)
    tot = float(sum(mole.values()))
    print("%s   composition %s" % (s.label, " ".join("%s %.4g" % (k, v / tot) for k, v in sorted(mole.items(), key=lambda kv: -kv[1]))))
    if "error" in r:
        print("  " + r["error"])
        return 2
    print("  combustibles: %s;  fuel = %.3g vol %% of the mixture" % (", ".join("%s %.4g vol %%" % (k, 100.0 * v / tot) for k, v in sorted(r["fuels"].items())), r["fuel_percent"]))
    ox = mole.get("O2", 0.0) / (mole.get("O2", 0.0) + mole.get("N2", 0.0) + mole.get("AR", 0.0) + mole.get("HE", 0.0) or 1.0)
    airlike = 0.19 <= ox <= 0.23
    print("  O2 / (O2 + N2 + Ar + He) = %.3f: %s" % (ox, "air-like: the limits below apply" if airlike
                                                   else "NOT air: the limits are for fuel in AIR (21 % O2); in the given oxidiser they differ strongly"))
    fuel_n = sum(r["fuels"].values())
    phi = sum(v / fuel_n * nO2_of(k) for k, v in r["fuels"].items()) * fuel_n / mole["O2"] if mole.get("O2") else float("inf")
    print("  equivalence ratio phi = %.3f   (stoichiometric fuel concentration in air %.3g vol %%, %.3g mol O2 per mol fuel)" % (phi, r["cst"], r["nO2"]))
    print("\nlimits in air at 25 C, 1 atm (vol % fuel):")
    if len(r["fuels"]) == 1:
        k = list(r["fuels"])[0]
        print("  handbook %s: LEL %.3g, UEL %.3g" % (k, FL.FLAMMABILITY[k][0], FL.FLAMMABILITY[k][1]))
    else:
        print("  handbook values: " + "; ".join("%s %.3g-%.3g" % (k, FL.FLAMMABILITY[k][0], FL.FLAMMABILITY[k][1]) for k in sorted(r["fuels"])))
        print("  Le Chatelier mixture (1/L = sum y_i / L_i): LEL %.3g, UEL %.3g" % (r["lel25"], r["uel25"]))
    print("  Jones rule of thumb for hydrocarbons (LEL = 0.55 C_st, UEL = 3.5 C_st): LEL %.3g, UEL %.3g" % r["jones"])
    print("  net heat of combustion of the fuel (thermo data): %.1f kcal/mol" % r["dHc_kcal"])
    if r["corrected"] or s.p > 1.01 * HZ.P_ATM:
        print("at T = %g K (%.0f C), p = %.5g Pa: LEL %.3g, UEL %.3g vol %%  (Burgess-Wheeler/Zabetakis; UEL pressure rule for p > 1 atm)"
              % (s.T, s.T - 273.15, s.p, r["lel"], r["uel"]))
        if s.p > 1.01 * HZ.P_ATM:
            print("  (the UEL pressure rule UEL + 20.6 (log10 p[MPa] + 1) is a hydrocarbon correlation: do not rely on it for H2, CO or NH3)")
    lel, uel = r["lel"], r["uel"]
    state = "INSIDE the flammable range" if r["inside"] else ("below the LEL (too lean)" if r["fuel_percent"] < lel else "above the UEL (too rich)")
    print("\nthe mixture (%.3g vol %% fuel) is %s %.3g-%.3g vol %%" % (r["fuel_percent"], state, lel, uel))
    print("(handbook limits of upward propagation in a standard tube; limits are wider for hotter or more energetic ignition and narrower in small vessels)")
    return 0


def cmd_vce(args):
    rows = VC.feedback_steps(args.M_total, args.M0, args.growth_factor)
    print("Vapour-cloud burn-up of %g kg liquid, first ignitable vapour %g kg (explosion-feedback and continuous models)" % (args.M_total, args.M0))
    print("\ndiscrete explosion-feedback model, growth factor r = %g, burn time of a mass M: 0.9 M^0.25 s" % args.growth_factor)
    print("  %5s %10s %24s" % ("step", "time [s]", "cumulative burned [kg]"))
    for i, t, c in rows:
        print("  %5d %10.2f %24.2f" % (i, t, c))
    print("  (the last step is capped by the remaining liquid, so the sum can exceed the liquid mass slightly)")
    t_end, crows = VC.continuous_model(args.M_total, args.M0)
    print("\ncontinuous model with fuel limitation (dm/dt = 1.822 m^0.75 (1 - M/M_total), explicit Euler, dt = 0.1 s)")
    print("  %8s %22s %20s" % ("t [s]", "burning mass m [kg]", "cumulative M [kg]"))
    for t, m, M in crows:
        print("  %8.1f %22.3f %20.2f" % (t, m, M))
    print("  total time %.1f s" % t_end)
    print("\nvapour plume, entrainment alpha = %g, buoyancy flux B0 = %g m4/s3" % (args.alpha_plume, args.B0))
    for z in args.z:
        r, u, g = VC.plume(z, args.alpha_plume, args.B0)
        print("  z = %5g m: radius %.2f m, velocity %.2f m/s, reduced gravity %.3f m/s2" % (z, r, u, g))
    print("(for the diffusion and convective mixing numbers of the column use `calc mixing`)")
    return 0


def cmd_mixing(args):
    if not args.length:
        raise NativeFoamError("mixing needs --length (column height in m)")
    L, D, nu = args.length, args.diffusivity, args.viscosity
    T = args.T if args.T else 298.15
    p = args.p if args.p else HZ.P_ATM
    c_air = p / (8.314462618 * T)
    rho = args.rho_air
    Gr = HZ.grashof(9.81, args.d_rho, L, rho, nu)
    Sc = nu / D
    buoyant = args.d_rho > 0
    Sh = HZ.sherwood_buoyant_plume(Gr * Sc) if buoyant else 1.0
    h_m = Sh * D / L
    print("column height %g m, D = %g m2/s, nu = %g m2/s, air %.4g mol/m3 at %g K, %g Pa" % (L, D, nu, c_air, T, p))
    print("  Gr = %.3e, Sc = %.3f, Gr*Sc = %.3e" % (Gr, Sc, Gr * Sc))
    print("  Sh = %.3g (%s), h_m = %.3e m/s" % (Sh, "buoyant: 0.59 (Gr Sc)^1/4" if buoyant else "stabilising or neutral: pure diffusion", h_m))
    print("  diffusion time L^2/D = %.4g s (%.3g h);  convective time L/h_m = %.4g s (%.3g min)"
          % (L * L / D, L * L / D / 3600.0, L / h_m, L / h_m / 60.0))
    if args.x0 is None:
        return 0
    c0 = args.x0 * c_air / (1.0 - args.x0)
    zs = [L * i / args.points for i in range(args.points + 1)]
    times = args.times or [0.0, L * L / D / 10.0, L * L / D / 3.0, L * L / D]
    lel, uel = args.lel, args.uel
    gas = args.gas or "H2"
    if lel is None and uel is None and args.gas and FL.limits_of(args.gas):
        lel, uel = FL.limits_of(args.gas)
        print("\n(handbook limits of %s in air: LEL %g, UEL %g vol %%; override with --lel/--uel)" % (args.gas, lel, uel))
    print("\ndiffusion from a uniform initial %.3g vol%% (bottom closed, top open, exact series solution)" % (100 * args.x0))
    head = "%8s" % "z [m]" + "".join("%12s" % ("t=%.4gs" % t) for t in times)
    print(head)
    prof = {}
    for t in times:
        prof[t] = [HZ.volume_percent(max(HZ.diffusion_profile(z, t, L, D, c0), 0.0), c_air) for z in zs]
    for i, z in enumerate(zs):
        print("%8.4g" % z + "".join("%12.4g" % prof[t][i] for t in times))
    if lel is not None and uel is not None:
        print("\nflammable span (LEL %g vol%%, UEL %g vol%%)" % (lel, uel))
        for t in times:
            sp = HZ.flammable_span(zs, prof[t], lel, uel)
            print("  t = %-10.4g %s" % (t, ("z = %.4g to %.4g m" % sp) if sp else "none"))
    if args.emit_regions:
        t = args.emit_regions
        vols = [HZ.volume_percent(max(HZ.diffusion_profile(0.5 * (zs[i] + zs[i + 1]), t, L, D, c0), 0.0), c_air)
                for i in range(len(zs) - 1)]
        print("\n# case.py regions for the column at t = %g s: tube axis x = z, composition = %s in air (O2 0.21, N2 0.79)"
              % (t, gas))
        print("regions = [")
        for i, v in enumerate(vols):
            x = min(max(v / 100.0, 0.0), 0.999)
            comp = "dict(%s=%.5g, O2=%.5g, N2=%.5g)" % (gas, x, 0.21 * (1 - x), 0.79 * (1 - x))
            hi = "%.5g" % (L * 1.01 if i == len(vols) - 1 else zs[i + 1])
            print("    dict(shape=\"box\", min=(%.5g, -1, -1), max=(%s, 1, 1), composition=%s)," % (zs[i], hi, comp))
        print("]")
    return 0


# ---------------------------------------------------------------- propulsion (nativefoam.propulsion)
def _chamber_for_nozzle(args):
    """(label, chamber or None, ideal-gas parameters dict, setup or None)."""
    mode = args.expansion
    s = None
    if args.case or args.composition:
        s = setup(args)
        if not args.pc:
            raise NativeFoamError("nozzle: give the chamber pressure --pc [Pa]")
        T0 = s.T
        ch = PR.Chamber(s.th, _eq(s), s.Y, T0, args.pc, equilibrium=(mode == "equilibrium"))
        return s.label, ch, s
    if not (args.pc and args.Tt and args.gamma and args.R):
        raise NativeFoamError("nozzle: give a CASE (or --composition) for a real-gas chamber, or the ideal-gas data "
                              "--pc, --Tt, --gamma and --R")
    return "ideal gas", None, None


def _print_expansion_header(args, p0):
    if args.eps:
        what = "area ratio %g" % args.eps
    elif args.optimum:
        what = "exit pressure = ambient (optimum expansion)"
    else:
        what = "exit pressure %g Pa" % args.pe
    print("chamber pressure %g Pa, ambient %g Pa; %s" % (args.pc, p0, what))


def cmd_nozzle(args):
    p0 = 101325.0 if args.p0 is None else args.p0
    if sum(bool(v) for v in (args.eps, args.pe, args.optimum)) != 1:
        raise NativeFoamError("nozzle: give exactly one of --eps (Ae/A*), --pe [Pa] or --optimum")
    if args.optimum and p0 <= 0:
        raise NativeFoamError("--optimum needs an ambient pressure > 0")
    label, ch, s = _chamber_for_nozzle(args)
    kw = dict(eps=args.eps) if args.eps else dict(pe=(p0 if args.optimum else args.pe))
    ambient = args.ambient or []
    ideal = args.expansion == "ideal"
    if ch is None or ideal:
        if ch is not None:
            g, Rg, Tt = s.th.gamma(ch.Tc, ch.Yc), s.th.R_mix(ch.Yc), ch.Tc
            src = "gamma and R of the burnt gas at the chamber state (frozen composition)"
        else:
            g, Rg, Tt = args.gamma, args.R, args.Tt
            src = "given gamma and R"
        r = PR.ideal_nozzle(args.pc, Tt, p0, g, Rg, **kw)
        print("%s: ideal-gas nozzle (constant gamma = %.4f, R = %.2f J/(kg K): %s)" % (label, g, Rg, src))
        print("chamber: T_t = %.1f K" % Tt)
        _print_expansion_header(args, p0)
        eps_opt = dict((pa, PR.optimum_area_ratio(args.pc, pa, g)) for pa in ambient if pa > 0)
        throat = dict(T=Tt * 2.0 / (g + 1.0), p=args.pc * (2.0 / (g + 1.0)) ** (g / (g - 1.0)))
        throat["V"] = math.sqrt(g * Rg * throat["T"])
        e_species = None
    else:
        t0 = time.time()
        st = ch.state
        print("%s: %s-flow nozzle from the adiabatic equilibrium chamber (reactants at T0 = %g K)" % (label, args.expansion, s.T))
        print("chamber: T_c = %.1f K, molar mass %.3f kg/kmol, gamma (frozen) = %.4f; products: %s"
              % (ch.Tc, st.W, s.th.gamma(ch.Tc, ch.Yc), _top(s.th.names, st.X, 1e-3)))
        _print_expansion_header(args, p0)
        r = PR.real_nozzle(ch, p0, **kw)
        eps_opt = {}
        for pa in ambient:
            if pa > 0:
                eps_opt[pa] = PR.real_nozzle(ch, p0, pe=pa)["eps"]
        throat = dict(T=r["throat"]["T"], p=r["throat"]["p"], V=r["throat"]["V"])
        e_species = _top(s.th.names, r["exit"]["X"], 1e-3)
        print("(computed in %.1f s)" % (time.time() - t0))
    print("\nthroat   : T = %.1f K, p = %.5g Pa (%.3f p_c), V = %.1f m/s" % (throat["T"], throat["p"], throat["p"] / args.pc, throat["V"]))
    print("exit     : Ae/A* = %.4g, Mach %.3f, T = %.1f K, p = %.5g Pa, V = %.1f m/s" % (r["eps"], r["Me"], r["Te"], r["pe"], r["Ve"]))
    if e_species:
        print("           exit composition: %s" % e_species)
    print("c* = %.1f m/s   CF = %.4f (vacuum %.4f)   effective exhaust velocity %.1f m/s" % (r["cstar"], r["CF"], r["CF_vac"], r["c_eff"]))
    print("Isp = %.1f s at ambient %g Pa,  %.1f s in vacuum" % (r["Isp"], p0, r["Isp_vac"]))
    if p0 > 0:
        ratio = r["pe"] / p0
        verdict_ = ("under-expanded (the jet keeps expanding outside: a longer nozzle would add thrust)" if ratio > 1.02
                    else "over-expanded" if ratio < 0.98 else "ideally expanded")
        print("p_e / p_0 = %.3g: %s" % (ratio, verdict_))
        if ratio < 0.4:
            print("WARNING: p_e / p_0 < 0.4: flow separation inside the nozzle is likely (Summerfield rule of thumb); the thrust above is the attached-flow value")
    for pa, e in sorted(eps_opt.items(), reverse=True):
        print("optimum Ae/A* for an ambient pressure of %g Pa: %.4g" % (pa, e))
    Rt = None
    At = args.At
    if args.thrust:
        At = args.thrust / (r["CF"] * args.pc)
    elif args.mdot:
        At = args.mdot / r["mdot"]
    scale = At if At else 1.0
    print("\n%s" % ("size for A* = %.5g m2" % At if At else "per unit throat area (A* = 1 m2; give --At, --thrust or --mdot for real sizes)"))
    print("  mass flow %.5g kg/s,  thrust %.5g N (vacuum %.5g N)" % (r["mdot"] * scale, r["F"] * scale, r["F_vac"] * scale))
    if not At:
        return 0
    Rt = math.sqrt(At / math.pi)
    Re = Rt * math.sqrt(r["eps"])
    print("  throat diameter %.5g m, exit diameter %.5g m" % (2 * Rt, 2 * Re))
    beta = args.converge_angle
    Ac = args.contraction * At
    Rc = math.sqrt(Ac / math.pi)
    print("  chamber: contraction ratio Ac/A* = %g -> diameter %.5g m; convergent half angle %g deg, length %.5g m"
          % (args.contraction, 2 * Rc, beta, PR.convergent_length(Rc, Rt, beta)))
    if args.lstar:
        Lc, Vc = PR.chamber_length(args.lstar, At, Ac, Rc, Rt, beta)
        print("  L* = %g m -> chamber volume %.5g m3, cylindrical length %.5g m" % (args.lstar, Vc, Lc))
    a = args.half_angle
    lam = PR.divergence_efficiency(a)
    Lcon = PR.conical_length(Rt, Re, a)
    print("  divergent part: conical %g deg half angle: length %.5g m, divergence efficiency %.4f (thrust %.5g N)"
          % (a, Lcon, lam, (r["mdot"] * r["Ve"] * lam + (r["pe"] - p0) * r["eps"]) * At))
    print("                  80%% bell (Rao): length %.5g m (%.0f%% of the %g-deg cone's)"
          % (PR.bell_length(Rt, Re, 0.8, a), 80.0, a))
    angles = args.angles or [5, 8, 10, 12, 15, 18, 20, 25, 30]
    print("\nconical divergent section, half angle sweep (lambda = (1 + cos a) / 2, the 1-D momentum loss of the diverging exit flow)")
    print("%8s %10s %12s %14s %14s" % ("a [deg]", "lambda", "length [m]", "thrust [N]", "Isp [s]"))
    for ang in angles:
        lam_a = PR.divergence_efficiency(ang)
        L_a = PR.conical_length(Rt, Re, ang)
        F_a = (r["mdot"] * r["Ve"] * lam_a + (r["pe"] - p0) * r["eps"]) * At
        print("%8g %10.4f %12.5g %14.6g %14.2f" % (ang, lam_a, L_a, F_a, F_a / (r["mdot"] * At * PR.G0)))
    if args.lambda_min:
        amax = PR.angle_for_efficiency(args.lambda_min)
        print("\nlambda >= %g needs a half angle <= %.2f deg: length >= %.5g m" % (args.lambda_min, amax, PR.conical_length(Rt, Re, amax)))
    if args.max_length:
        amin = math.degrees(math.atan((Re - Rt) / args.max_length))
        print("a length limit of %g m needs a half angle >= %.2f deg: lambda = %.4f (the best efficiency within that length)"
              % (args.max_length, amin, PR.divergence_efficiency(amin)))
    print("rule of thumb: 12-18 deg cones (15 deg is the usual compromise) or an 80% bell; the angle trades length and wall mass against lambda,")
    print("so the optimum depends on a mass or length budget (--max-length, --lambda-min); the exit flow of a real bell is better than the cone's lambda.")
    return 0


def cmd_rocket(args):
    isp = args.isp
    if isp is None:
        raise NativeFoamError("rocket: give the specific impulse --isp [s]")
    g0 = PR.G0
    print("Tsiolkovsky equation  dv = Isp g0 ln(m0 / mf),  Isp = %g s, g0 = %.5f m/s2  (c = %.1f m/s)" % (isp, g0, isp * g0))
    if args.dv is not None:
        mr = PR.mass_ratio(args.dv, isp)
        print("dv = %g m/s -> mass ratio m0 / mf = %.4f, propellant fraction %.4f" % (args.dv, mr, 1.0 - 1.0 / mr))
        m0, mf = args.m0, args.mf
        if mf is not None:
            m0 = mf * mr
            print("final mass %g kg -> initial mass %.5g kg, propellant %.5g kg" % (mf, m0, m0 - mf))
        elif m0 is not None:
            mf = m0 / mr
            print("initial mass %g kg -> final mass %.5g kg, propellant %.5g kg" % (m0, mf, m0 - mf))
        if args.structure_fraction is not None:
            pl = PR.payload_fraction(args.dv, isp, args.structure_fraction)
            print("single stage, structure = %g of (structure + propellant): payload fraction %.4f%s"
                  % (args.structure_fraction, pl, "" if pl > 0 else "  (NEGATIVE: the stage cannot reach this dv; use staging)"))
            if m0 is not None and pl > 0:
                print("  payload for m0 = %g kg: %.5g kg" % (m0, pl * m0))
    elif args.m0 and args.mf:
        print("m0 = %g kg, mf = %g kg -> dv = %.2f m/s (mass ratio %.4f)" % (args.m0, args.mf, PR.delta_v(isp, args.m0, args.mf), args.m0 / args.mf))
    else:
        raise NativeFoamError("rocket: give --dv with --m0 or --mf, or both --m0 and --mf")
    if args.dv is not None:
        m0_, mf_ = m0, mf
    else:
        m0_, mf_ = args.m0, args.mf
    if args.thrust and m0_ is not None and mf_ is not None:
        mdot = args.thrust / (isp * g0)
        print("thrust %g N -> mass flow %.5g kg/s, burn time %.5g s, initial thrust/weight %.3f"
              % (args.thrust, mdot, (m0_ - mf_) / mdot, args.thrust / (m0_ * g0)))
    return 0


# stoichiometric O/F of common fuels (fuel formula by atoms, only the molecule is used)
OXFUEL_TABLE = [("hydrogen", "H2"), ("methane", "CH4"), ("acetylene", "C2H2"), ("ethylene", "C2H4"), ("ethane", "C2H6"),
                ("propane (LPG)", "C3H8"), ("methanol", "CH3OH"), ("ethanol", "C2H5OH"), ("octane (gasoline)", "C8H18"),
                ("dodecane (diesel)", "C12H26"), ("ammonia", "NH3"), ("carbon monoxide", "CO")]


def cmd_oxfuel(args):
    fuels = [(f, f) for f in args.case.split(",")] if args.case else OXFUEL_TABLE
    ox = args.oxidizer
    if ox not in ("O2", "air"):
        raise NativeFoamError("--oxidizer: O2 (liquid oxygen) or air")
    phi = args.phi
    print("stoichiometric oxidiser/fuel ratio by mass (complete oxidation to CO2 and H2O; fuel-lean phi < 1, rich phi > 1)")
    print("%-20s %-9s %9s %9s %12s %12s %10s" % ("fuel", "formula", "M [g/mol]", "O2/fuel", "O/F with O2", "A/F with air", "phi = %g" % phi))
    for name, f in fuels:
        r = PR.stoichiometric_of(f, ox, phi)
        print("%-20s %-9s %9.3f %9.3f %12.3f %12.3f %10.3f" % (name, f, r["Mf"], r["a"], r["OF_O2"], r["AF_air"], r["OF"]))
    print("(O/F and A/F are mass ratios; the last column is the ratio with %s at equivalence ratio phi: stoichiometric / phi;" % ("liquid oxygen" if ox == "O2" else "air"))
    print(" real rocket engines run fuel-rich of stoichiometric, e.g. LOX/LH2 5.5-6 against 7.94, LOX/RP-1 2.56 against about 3.4)")
    return 0


def cmd_pde(s, args):
    if not args.diameter or not args.length:
        raise NativeFoamError("pde: give the tube --diameter and --length [m]")
    if (args.model or args.optimize) and args.fill < 1.0:
        raise NativeFoamError("--model: the impulse model is for a completely filled tube (use --fill 1)")
    D, L = args.diameter, args.length
    cj, vn = cj_state(s)
    th = s.th
    rho0 = th.rho(s.T, s.p, s.Y)
    eq = _eq(s)
    st = eq.hp(th.h(s.T, s.Y), s.p, s.Y)
    q = th.h(s.T, s.Y) - th.h(s.T, st.Y)
    cyc = PR.pde_cycle(rho0, D, L, args.fill, cj.D, args.fill_velocity, args.blowdown)
    print("%s   initial state T = %g K, p = %g Pa, density %.5g kg/m3" % (s.label, s.T, s.p, rho0))
    print("tube: diameter %g m, length %g m, volume %.5g m3, fill fraction %g" % (D, L, cyc["volume"], args.fill))
    print("charge: mass %.5g kg;  heat of combustion %.4g MJ/kg of mixture (reactants -> HP products, both at T0): %.5g kJ per charge"
          % (cyc["mass"], q / 1e6, q * cyc["mass"] / 1e3))
    print("detonation: D_CJ = %.1f m/s, p_CJ = %.4g Pa (%.1f x p0), T_CJ = %.0f K; the wave crosses the charge in %.4g s"
          % (cj.D, cj.p, cj.p / s.p, cj.T, cyc["t_det"]))
    cell = args.cell_size
    if cell is None:
        z = DT.znd(th, _kin(s), s.Y, s.T, s.p, cj.D, cj=cj)
        if not z.x_ind:
            raise NativeFoamError("no induction length found; give --cell-size")
        cell = HZ.cell_size_from_induction(z.x_ind, args.factor)
        print("cell size: lambda = %g x induction length (%s) = %s (order of magnitude; --cell-size to override)"
              % (args.factor, _fmt_len(z.x_ind), _fmt_len(cell)))
    else:
        print("cell size: %s (given)" % _fmt_len(cell))
    dc = HZ.critical_tube_diameter(cell)
    print("tube diameter / lambda = %.2f;  the 13 lambda rule asks for d >= %s: %s"
          % (D / cell, _fmt_len(dc), "satisfied" if D >= dc else "NOT satisfied (the detonation may fail in this tube)"))
    lo_w, hi_w = CS.critical_channel_width(cell)
    print("a rectangular channel / planar model needs a width of about 3-6 lambda = %s to %s (the 13 lambda rule is for round tubes)"
          % (_fmt_len(lo_w), _fmt_len(hi_w)))
    print("tube length / lambda = %.1f;  DDT-type criterion L >= 7 lambda = %s: %s"
          % (L / cell, _fmt_len(HZ.ddt_size_limit(cell)), "satisfied" if L >= HZ.ddt_size_limit(cell) else "not satisfied"))
    print("  (a detonation initiated directly by a strong source needs no DDT run-up; with weak ignition the run-up adds to the tube length)")
    if "t_fill" in cyc:
        print("fill: velocity %g m/s -> %.4g s to sweep the tube" % (args.fill_velocity, cyc["t_fill"]))
    if "frequency" in cyc:
        print("cycle: detonation %.4g s + blow-down %.4g s + fill %.4g s = %.4g s -> up to %.4g Hz"
              % (cyc["t_det"], args.blowdown, cyc["t_fill"], cyc["period"], cyc["frequency"]))
    if args.model or args.optimize:
        _pde_model(s, args, cj, cell)
    if args.impulse:
        m = cyc["mass"]
        print("impulse per pulse %.5g N s: Isp (whole charge) = %.1f s" % (args.impulse, args.impulse / (m * PR.G0)))
        if args.fuel:
            names = args.fuel.split(",")
            yf = sum(s.Y[th.index[n]] for n in names if n in th.index)
            if yf > 0:
                print("                              Isp (fuel only: %s, mass fraction %.4g) = %.1f s" % (args.fuel, yf, args.impulse / (m * yf * PR.G0)))
        if "frequency" in cyc:
            print("average thrust at %.4g Hz: %.5g N" % (cyc["frequency"], args.impulse * cyc["frequency"]))
        elif args.frequency:
            print("average thrust at %g Hz: %.5g N" % (args.frequency, args.impulse * args.frequency))
    return 0


def _transmitted_shock_pressure(p0, T0, u):
    """Pressure behind a shock in ambient air (gamma 1.4, R 287 J/(kg K)) that moves the gas at velocity u (Eq. 1 of the impulse paper)."""
    if p0 <= 0.0:                      # firing into vacuum: no transmitted shock, the reflected wave is an expansion
        return 0.0
    g = 1.4
    c0 = math.sqrt(g * 287.0 * T0)
    lo, hi = 0.0, 1e4 * p0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        x = mid / p0
        du = c0 * x / (g * math.sqrt(1.0 + (g + 1.0) / (2.0 * g) * x))
        if du < u:
            lo = mid
        else:
            hi = mid
    return p0 + 0.5 * (lo + hi)


def _pde_model(s, args, cj, cell):
    th, eq = s.th, _eq(s)
    if args.fill < 1.0:
        raise NativeFoamError("--model: the impulse model is for a completely filled tube (use --fill 1)")
    D, L = args.diameter, args.length
    p0 = HZ.P_ATM if args.p0 is None else args.p0
    A = math.pi / 4.0 * D * D
    V = A * L
    u2 = cj.D - cj.w
    iso = PM.ProductIsentrope(th, eq, s.Y, cj)
    pl = iso.plateau(u2)
    if args.isentrope == "frozen":
        g = args.gamma if args.gamma is not None else pl["gamma_e"]
        p3, c3 = PM.frozen_plateau(g, cj.w, cj.D, cj.p)
        gam = g
        how = "constant gamma = %.4f, c3 = c2 - (g-1) u2 / 2 (original paper)" % g
    else:
        p3, c3, gam = pl["p3"], pl["c3"], pl["gamma_e"]
        how = "Riemann integral along the equilibrium isentrope (%d steps; erratum)" % pl["steps"]
    alpha = PM.alpha_parameter(gam, cj.w, c3, cj.D)
    beta = args.decay_beta
    I = PM.impulse(A, L, p0, p3, cj.D, c3, alpha, beta)
    rho0 = th.rho(s.T, s.p, s.Y)
    M = rho0 * V
    print("\nsingle-cycle impulse model (Wintenberger, Austin, Cooper, Jackson and Shepherd, J. Propulsion and Power 19(1), 2003, with the 2004 erratum)")
    print("  inputs: P0 = %.5g Pa, U_CJ = %.1f m/s, c2 = %.1f m/s (equilibrium), u2 = U_CJ - c2 = %.1f m/s, P2 = %.5g Pa, gamma_e = %.4f" %
          (p0, cj.D, cj.w, u2, cj.p, pl["gamma_e"]))
    print("  plateau behind the Taylor wave: %s" % how)
    print("    P3 = %.5g Pa (%.3f P2),  c3 = %.1f m/s,  U_CJ / c3 = %.3f" % (p3, p3 / cj.p, c3, cj.D / c3))
    print("  alpha = %.4f (Eq. 19), beta = %.2f (empirical, 0.53 to 0.66 in the experiments)" % (alpha, beta))
    t1, t2, t3 = L / cj.D, alpha * L / c3, beta * L / c3
    print("  times: t1 = L/U_CJ = %.4g s (detonation), t2 = alpha L/c3 = %.4g s (reflected wave crosses the Taylor wave), t3 = beta L/c3 = %.4g s (decay)"
          % (t1, t2, t3))
    print("  I = A (P3 - P0) [L/U_CJ + (alpha + beta) L/c3] = %.5g N s;  I/V = %.5g N s/m3" % (I, I / V))
    print("  mixture-based Isp = I / (rho1 V g) = %.1f s   (charge %.5g kg)" % (I / (M * PR.G0), M))
    if args.fuel:
        names = args.fuel.split(",")
        yf = sum(s.Y[th.index[n]] for n in names if n in th.index)
        if yf > 0:
            print("  fuel-based Isp (%s, mass fraction %.4g) = %.0f s" % (args.fuel, yf, I / (M * yf * PR.G0)))
    K = PM.k_factor(cj.D, c3, alpha, beta)
    print("  quick formula I = K (P3 - P0) V / U_CJ with K = %.3f (the paper quotes about 4.3)" % K)
    c1 = th.sound_speed(s.T, s.Y)
    R1 = 8314.462618 / th.mean_W(s.Y)
    q = PM.effective_energy(gam, R1, s.T, cj.D / c1)
    print("  effective energy release q = %.4g MJ/kg (one-gamma, Eq. 45);  Isp ~ 0.058 sqrt(q) = %.0f s (a scaling check, not the model)" % (q / 1e6, PM.isp_from_energy(q)))
    pt = _transmitted_shock_pressure(p0, s.T, u2)
    if pt > cj.p:
        print("  WARNING: the CJ state lies below the shock adiabat of the transmitted shock (P_t = %.4g Pa > P2): the wave reflected at the open end is a SHOCK,"
              % pt)
        print("           which the model does not assume (as for H2/O2 at phi > 0.8): the estimate is less reliable")
    else:
        print("  the wave reflected at the open end is an expansion (transmitted-shock pressure %.4g Pa < P2): the model applies" % pt)
    print("  validity: ideal CJ detonation, direct initiation, completely filled tube, no friction or heat loss; agreement with experiments is about +-15 %;")
    print("            a tube below the critical size or a mixture that needs DDT delivers less (the factor is not in the model)")
    # cycle, thrust and the trade of the tube length
    f_given = args.frequency
    u_fill = args.fill_velocity
    exh, purge, tdead = args.exhaust_factor, args.purge_factor, args.dead_time or 0.0
    if f_given or u_fill:
        if f_given:
            f = f_given
            print("\nthrust at the given frequency %g Hz: T = I f = %.5g N  (%.5g N per m2 of tube cross-section)" % (f, I * f, I * f / A))
        else:
            tau = PM.cycle_time(L, cj.D, u_fill, tdead, exh, purge)
            f = 1.0 / tau
            print("\ncycle time = %g L/U_CJ (detonation + exhaust, the paper's estimate is about 10) + L/u_fill (u_fill = %g m/s%s) + dead time %g s = %.4g s -> f = %.4g Hz"
                  % (exh, u_fill, ", purge factor %g" % purge if purge else "", tdead, tau, f))
            print("thrust T = I f = %.5g N  (%.5g N per m2 of tube cross-section)" % (I * f, I * f / A))
        if u_fill and not f_given:
            k = exh / cj.D + (1.0 + purge) / u_fill
            T_inf = I / (L) * 1.0 / k
            print("\nthrust against tube length (diameter %g m; the impulse per volume and Isp do not depend on the size, the dead time does):" % D)
            print("%12s %12s %12s %12s %10s" % ("L [m]", "I [N s]", "f [Hz]", "T [N]", "T/T_inf"))
            for fac in (0.25, 0.5, 1.0, 2.0, 4.0):
                Lx = L * fac
                Ix = I * fac
                fx = 1.0 / PM.cycle_time(Lx, cj.D, u_fill, tdead, exh, purge)
                print("%12.4g %12.5g %12.5g %12.5g %10.3f" % (Lx, Ix, fx, Ix * fx, Ix * fx / T_inf))
            print("limit for a long tube (dead time negligible): T_inf = %.5g N" % T_inf)
            if tdead > 0:
                Lf = PM.length_for_thrust_fraction(args.thrust_fraction, cj.D, u_fill, tdead, exh, purge)
                print("length for %.0f %% of that limit: L = %.4g m" % (100.0 * args.thrust_fraction, Lf))
            else:
                print("with no fixed dead time (--dead-time) the thrust is independent of the length: every length gives T_inf")
    if args.optimize:
        f_base = f_given if f_given else (1.0 / PM.cycle_time(L, cj.D, u_fill, tdead, exh, purge) if u_fill else None)
        _pde_optimize(args, cj, cell, I / V, D, L, I, f_base)
    print("\ndesign bounds from the detonation limits (cell size %s):" % _fmt_len(cell))
    print("  diameter >= 13 lambda = %s for a round tube (%.2f of the given diameter); thrust grows with the area, so the smallest admissible diameter is the lightest tube for a given Isp"
          % (_fmt_len(HZ.critical_tube_diameter(cell)), HZ.critical_tube_diameter(cell) / D))
    print("  length >= 7 lambda = %s so that a DDT-initiated wave can develop (not needed for direct initiation)" % _fmt_len(HZ.ddt_size_limit(cell)))
    print("  in this model I/V and Isp are independent of D and L, so no diameter or length maximises them; a longer tube pays only through the fixed dead time")
    return None


def _pde_optimize(args, cj, cell, iv, D, L, I, f_base):
    """Trial-and-error search over tube diameter and length with the impulse model (nativefoam.pde_model)."""
    if not args.fill_velocity:
        raise NativeFoamError("--optimize: give the fill velocity --fill-velocity [m/s] (and --dead-time [s]): the cycle time decides the trade")
    d_min = HZ.critical_tube_diameter(cell)
    d_rng = args.d_range or [d_min, 5.0 * d_min]
    l_rng = args.l_range or [HZ.ddt_size_limit(cell), 100.0 * HZ.ddt_size_limit(cell)]
    if d_rng[0] > d_rng[1] or l_rng[0] > l_rng[1]:
        raise NativeFoamError("--d-range and --l-range are MIN,MAX")
    exh, purge, tdead = args.exhaust_factor, args.purge_factor, args.dead_time or 0.0
    obj = args.objective
    target = args.target_thrust
    if obj == "volume" and not target:
        raise NativeFoamError("--objective volume needs --target-thrust [N]")
    print("\ndesign search: impulse per volume I_V = %.5g N s/m3 (independent of the size), cycle time = %g L/U_CJ + L/u_fill (%g m/s) + %g s"
          % (iv, exh, args.fill_velocity, tdead))
    print("  admissible diameters %s to %s (13 lambda = %s is the lower limit unless --d-range is given), lengths %s to %s (7 lambda = %s)"
          % (_fmt_len(d_rng[0]), _fmt_len(d_rng[1]), _fmt_len(d_min), _fmt_len(l_rng[0]), _fmt_len(l_rng[1]), _fmt_len(HZ.ddt_size_limit(cell))))
    if args.min_ld:
        print("  extra constraint: L / D >= %g" % args.min_ld)
    n = args.grid
    _, _, best = PM.search_designs(iv, cj.D, args.fill_velocity, d_rng, l_rng, tdead, exh, purge, obj, target, n, args.min_ld)
    # table of thrust over 5 diameters x 5 lengths
    ds = PM._geometric(d_rng[0], d_rng[1], 5)
    ls = PM._geometric(l_rng[0], l_rng[1], 5)
    print("\nthrust T [N] of a few tubes of the grid (rows: length, columns: diameter):")
    print("%10s" % "L [m]" + "".join("%12s" % ("D=%.4g" % d) for d in ds))
    for Lx in ls:
        row = "%10.4g" % Lx
        for Dx in ds:
            if args.min_ld and Lx < args.min_ld * Dx:
                row += "%12s" % "-"
            else:
                row += "%12.5g" % PM.tube_performance(iv, Dx, Lx, cj.D, args.fill_velocity, tdead, exh, purge)["T"]
        print(row)
    if target and not args.min_ld:
        exact = PM.smallest_tube_for_thrust(iv, target, cj.D, args.fill_velocity, d_rng, l_rng, tdead, exh, purge)
        if exact is None:
            print("\nno tube within the limits reaches %g N (raise --d-range or --l-range)" % target)
        else:
            print("\nsmallest tube that reaches %g N (exact: T = I_V A L / cycle time, shortest admissible L):" % target)
            _print_design(exact, iv, args)
            if exact["L"] < exact["D"]:
                print("  note: L / D < 1: a very short, wide tube; the model does not see initiation or transverse-wave effects of such a shape, set --min-ld to exclude it")
    elif target:
        print("\n(with --min-ld the exact solution is not given: the grid result below applies; raise --grid for a finer search)")
    if best is None:
        print("\nno tube of the %d x %d grid reaches %g N" % (n, n, target))
    else:
        title = {"thrust": "largest thrust within the limits (T grows with D and L, so this is the corner of the envelope)",
                 "volume": "smallest volume of the grid that reaches the target",
                 "thrust-per-volume": "largest thrust per volume%s" % (" with T >= %g N" % target if target else "")}[obj]
        print("\ngrid search, objective %s:" % title)
        _print_design(best, iv, args)
    base_T = I * f_base if f_base else None
    if base_T:
        print("\nbaseline tube of the command (D %g m, L %g m): T = %.5g N, volume %.4g m3, T/V = %.5g N/m3"
              % (D, L, base_T, math.pi / 4 * D * D * L, base_T / (math.pi / 4 * D * D * L)))
    print("the model fixes Isp and I/V; what the search trades is size, area and cycle time; it does not see weight, valves, noise or the cost of reaching a lower dead time")


def _print_design(d, iv, args):
    print("  D = %.5g m, L = %.5g m (L/D = %.2f), volume %.5g m3, impulse %.5g N s, cycle %.4g s -> %.4g Hz, thrust %.5g N, T/V = %.5g N/m3, T/A = %.5g N/m2"
          % (d["D"], d["L"], d["L"] / d["D"], d["V"], d["I"], d["tau"], d["f"], d["T"], d["T"] / d["V"], d["T"] / (math.pi / 4 * d["D"] ** 2)))


def cj_speed_of_case(case, tname, cell):
    """D_CJ of the mixture in one cell of a *result* directory (used by 'post front --cj')."""
    s = Setup()
    s.th = case.thermo
    s.mech = case.mech
    Ys = case.mass_fractions(tname)[cell]
    s.Y = [v / sum(Ys) for v in Ys]
    s.T = case.get("T", tname)[cell]
    s.p = case.get("p", tname)[cell]
    return cj_state(s)[0].D


# ------------------------------------------------------------------------- CLI
def build_parser():
    ap = argparse.ArgumentParser(prog="nativefoam calc", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["mixture", "equilibrium", "cj", "znd", "ignition", "budget",
                                     "cellsize", "blast", "bleve", "mixing", "flammability", "vce",
                                     "nozzle", "rocket", "oxfuel", "pde"])
    ap.add_argument("case", nargs="?", help="case directory or case.py")
    ap.add_argument("--mechanism", help="built-in mechanism name (without a CASE)")
    ap.add_argument("--species", help="comma list: use this sub-mechanism")
    ap.add_argument("--composition", help="mole fractions, e.g. H2:2,O2:1,N2:3.76 (overrides the case)")
    ap.add_argument("--T", help="initial temperature [K] (ignition: comma list)")
    ap.add_argument("--p", type=float, help="initial pressure [Pa]")
    ap.add_argument("--mode", choices=["hp", "tp"], default="hp", help="equilibrium: hp (flame) or tp")
    ap.add_argument("--min-x", type=float, default=1e-4, help="smallest mole fraction printed")
    ap.add_argument("--overdrive", type=float, default=1.0, help="znd: D / D_CJ (default 1)")
    ap.add_argument("--tmax", type=float, default=0.1, help="ignition: longest time [s]")
    ap.add_argument("--csv", help="znd: write the profile to this file")
    g = ap.add_argument_group("cellsize")
    g.add_argument("--factor", type=float, default=29.0, help="lambda = factor * induction length (default 29)")
    g.add_argument("--cells-per-induction", type=float, default=20.0, help="target cells per induction length (default 20)")
    g.add_argument("--use", choices=["factor", "gavrikov"], default="factor", help="which lambda the criteria and the cell count use (default factor)")
    g.add_argument("--no-gavrikov", action="store_true", help="skip the kinetic correlation (it adds the ZND of an overdriven wave)")
    g.add_argument("--diameter", type=float, help="tube diameter / channel width [m]: cell count and d/lambda")
    g.add_argument("--length", type=float, help="cellsize: tube length [m]; mixing: column height [m]")
    g = ap.add_argument_group("blast / bleve")
    g.add_argument("--energy", type=float, help="blast: released energy [J]")
    g.add_argument("--tnt-mass", type=float, help="blast: TNT mass [kg]")
    g.add_argument("--tnt-energy", type=float, default=HZ.E_TNT, help="J per kg TNT (default 4.6e6)")
    g.add_argument("--efficiency", type=float, default=None, help="fraction of the energy that becomes blast (default 1; BLEVE: fluid value)")
    g.add_argument("--vessel-p", type=float, help="blast: absolute pressure of a bursting gas vessel [Pa]")
    g.add_argument("--vessel-v", type=float, help="blast: vessel volume [m3]")
    g.add_argument("--gamma", type=float, default=None, help="blast: gas gamma for the Brode energy / hot sphere (default 1.4); nozzle: ideal-gas gamma")
    g.add_argument("--radius", type=float, help="blast: radius of the hot sphere in the CFD mesh [m]")
    g.add_argument("--symmetry", type=float, default=1.0, help="blast: 1/this of the sphere is in the domain (8 = octant)")
    g.add_argument("--surface", action="store_true", help="blast: surface burst (W x 1.8)")
    g.add_argument("--overpressure", type=lambda t: [float(v) for v in t.split(",")], default=[5, 10, 20, 35, 70, 100],
                   help="blast: overpressures [kPa], comma list")
    g.add_argument("--distance", type=lambda t: [float(v) for v in t.split(",")], default=[], help="blast: distances [m], comma list")
    g.add_argument("--fluid", help="bleve: propane or gasoline (illustrative property values)")
    g.add_argument("--mass", type=float, help="bleve: liquid mass [kg]")
    g.add_argument("--Tb", type=float, help="bleve: boiling point [C]")
    g.add_argument("--Tc", type=float, help="bleve: critical temperature [C]")
    g.add_argument("--cp", type=float, help="bleve: liquid cp [kJ/kg/K]")
    g.add_argument("--hfg", type=float, help="bleve: heat of vaporisation [kJ/kg]")
    g.add_argument("--Trupt", type=float, help="bleve: rupture temperature [C]")
    g.add_argument("--antoine", type=lambda t: [float(v) for v in t.split(",")], help="bleve: Antoine A,B,C (P in bar, T in K)")
    g.add_argument("--prupt", type=float, help="bleve: rupture pressure [bar] -> rupture temperature")
    g.add_argument("--alpha", type=float, help="bleve: thermal expansion [1/K] (hydraulic pressure rise)")
    g.add_argument("--beta", type=float, help="bleve: compressibility [1/MPa]")
    g.add_argument("--dT-heat", type=float, help="bleve: heating of the liquid-full vessel [K]")
    g = ap.add_argument_group("vce")
    g.add_argument("--M-total", type=float, default=7.5, help="vce: liquid mass [kg] (default 7.5)")
    g.add_argument("--M0", type=float, default=0.09, help="vce: first ignitable vapour mass [kg] (default 0.09)")
    g.add_argument("--growth-factor", type=float, default=1.257, help="vce: mass growth factor r per feedback step (default 1.257)")
    g.add_argument("--alpha-plume", dest="alpha_plume", type=float, default=0.1, help="vce: plume entrainment coefficient (default 0.1)")
    g.add_argument("--B0", type=float, default=0.061, help="vce: plume buoyancy flux [m4/s3] (default 0.061)")
    g.add_argument("--z", type=lambda t: [float(v) for v in t.split(",")], default=[1.0, 5.0, 10.0], help="vce: plume heights [m], comma list")
    g = ap.add_argument_group("mixing")
    g.add_argument("--diffusivity", type=float, default=2.2e-5, help="mixing: molecular diffusivity [m2/s] (default 2.2e-5)")
    g.add_argument("--viscosity", type=float, default=1.56e-5, help="mixing: kinematic viscosity of air [m2/s]")
    g.add_argument("--rho-air", type=float, default=1.18, help="mixing: air density [kg/m3]")
    g.add_argument("--d-rho", type=float, default=0.0, help="mixing: density difference of the gas vs air, > 0 = buoyant [kg/m3]")
    g.add_argument("--x0", type=float, help="mixing: initial uniform mole fraction of the released gas in the column (0..1)")
    g.add_argument("--times", type=lambda t: [float(v) for v in t.split(",")], help="mixing: times [s], comma list")
    g.add_argument("--points", type=int, default=10, help="mixing: profile intervals (default 10)")
    g.add_argument("--lel", type=float, help="mixing: lower explosive limit [vol %%]")
    g.add_argument("--uel", type=float, help="mixing: upper explosive limit [vol %%]")
    g.add_argument("--emit-regions", type=float, metavar="T", help="mixing: print case.py regions for the column at time T [s]")
    g.add_argument("--gas", help="mixing: species name of the released gas (H2 CH4 C2H6 C3H8 C2H4 C2H2 CO NH3 CH3OH): its handbook LEL/UEL are used when --lel/--uel are not given; --emit-regions default H2")
    g = ap.add_argument_group("nozzle / rocket / oxfuel / pde")
    g.add_argument("--expansion", choices=["equilibrium", "frozen", "ideal"], default="equilibrium",
                   help="nozzle: shifting equilibrium (default), frozen composition, or constant-gamma ideal gas")
    g.add_argument("--pc", type=float, help="nozzle: chamber pressure [Pa]")
    g.add_argument("--Tt", type=float, help="nozzle: chamber (total) temperature [K] for an ideal gas without a CASE")
    g.add_argument("--R", type=float, help="nozzle: gas constant [J/(kg K)] for an ideal gas without a CASE")
    g.add_argument("--p0", type=float, help="nozzle: ambient pressure [Pa] (default 101325; 0 = vacuum)")
    g.add_argument("--eps", type=float, help="nozzle: exit / throat area ratio")
    g.add_argument("--pe", type=float, help="nozzle: exit pressure [Pa]")
    g.add_argument("--optimum", action="store_true", help="nozzle: exit pressure = ambient pressure")
    g.add_argument("--ambient", type=lambda t: [float(v) for v in t.split(",")], help="nozzle: ambient pressures [Pa] for the optimum area ratio table")
    g.add_argument("--At", type=float, help="nozzle: throat area [m2]")
    g.add_argument("--thrust", type=float, help="nozzle: required thrust [N] (sets the throat area); rocket: engine thrust [N]")
    g.add_argument("--mdot", type=float, help="nozzle: required mass flow [kg/s] (sets the throat area)")
    g.add_argument("--contraction", type=float, default=4.0, help="nozzle: chamber / throat area ratio (default 4)")
    g.add_argument("--lstar", type=float, help="nozzle: characteristic length L* = chamber volume / throat area [m]")
    g.add_argument("--converge-angle", type=float, default=30.0, help="nozzle: convergent half angle [deg] (default 30)")
    g.add_argument("--half-angle", type=float, default=15.0, help="nozzle: divergent cone half angle [deg] (default 15)")
    g.add_argument("--angles", type=lambda t: [float(v) for v in t.split(",")], help="nozzle: half angles [deg] of the sweep")
    g.add_argument("--max-length", type=float, help="nozzle: longest divergent section allowed [m]")
    g.add_argument("--lambda-min", type=float, help="nozzle: smallest divergence efficiency accepted")
    g.add_argument("--isp", type=float, help="rocket: specific impulse [s]")
    g.add_argument("--dv", type=float, help="rocket: velocity increment [m/s]")
    g.add_argument("--m0", type=float, help="rocket: initial mass [kg]")
    g.add_argument("--mf", type=float, help="rocket: final mass [kg]")
    g.add_argument("--structure-fraction", type=float, help="rocket: structure / (structure + propellant) of the stage")
    g.add_argument("--oxidizer", default="O2", help="oxfuel: O2 (liquid oxygen, default) or air")
    g.add_argument("--phi", type=float, default=1.0, help="oxfuel: equivalence ratio (default 1)")
    g.add_argument("--fill", type=float, default=1.0, help="pde: fraction of the tube filled with the charge (default 1)")
    g.add_argument("--fill-velocity", type=float, help="pde: velocity of the fresh charge [m/s]")
    g.add_argument("--blowdown", type=float, help="pde: blow-down time [s] (with --fill-velocity gives the frequency)")
    g.add_argument("--frequency", type=float, help="pde: pulse frequency [Hz]")
    g.add_argument("--impulse", type=float, help="pde: impulse of one pulse [N s] (from `post thrust`)")
    g.add_argument("--fuel", help="pde: fuel species (comma list) for the fuel-based Isp")
    g.add_argument("--cell-size", type=float, help="pde: detonation cell size [m] instead of factor x induction length")
    g.add_argument("--model", action="store_true", help="pde: single-cycle impulse model (Wintenberger et al.): I, Isp, thrust, tube-length trade")
    g.add_argument("--decay-beta", type=float, default=PM.BETA, help="pde --model: pressure-decay parameter beta of the model (default 0.53)")
    g.add_argument("--isentrope", choices=["equilibrium", "frozen"], default="equilibrium",
                   help="pde --model: product isentrope of the Taylor wave (equilibrium integral, or constant gamma)")
    g.add_argument("--dead-time", type=float, help="pde --model: fixed time per cycle that does not scale with the length [s]")
    g.add_argument("--exhaust-factor", type=float, default=10.0, help="pde --model: detonation + exhaust time in units of L/U_CJ (default 10)")
    g.add_argument("--purge-factor", type=float, default=0.0, help="pde --model: purge time as a fraction of the fill time (default 0)")
    g.add_argument("--optimize", action="store_true", help="pde: model + design search over tube diameter and length (needs --fill-velocity; --dead-time recommended)")
    g.add_argument("--d-range", type=lambda t: [float(v) for v in t.split(",")], help="pde --optimize: MIN,MAX tube diameter [m] (default 13 lambda to 5 x 13 lambda)")
    g.add_argument("--l-range", type=lambda t: [float(v) for v in t.split(",")], help="pde --optimize: MIN,MAX tube length [m] (default 7 lambda to 700 lambda)")
    g.add_argument("--target-thrust", type=float, help="pde --optimize: required average thrust [N]")
    g.add_argument("--objective", choices=["thrust", "volume", "thrust-per-volume"], default="volume",
                   help="pde --optimize: smallest volume reaching --target-thrust (default), largest thrust, or largest thrust per volume")
    g.add_argument("--grid", type=int, default=40, help="pde --optimize: grid points per dimension (default 40)")
    g.add_argument("--min-ld", type=float, help="pde --optimize: smallest allowed length / diameter")
    g.add_argument("--thrust-fraction", type=float, default=0.9, help="pde --model: fraction of the long-tube thrust used to choose the length (default 0.9)")
    return ap


# input checks of the propulsion / hazard commands: a clear message instead of a traceback or a meaningless number
_RULES = {
    "nozzle": dict(pos=("pc", "Tt", "R", "pe", "At", "thrust", "mdot", "lstar", "max_length", "contraction"),
                   nonneg=("p0",), gt1=("gamma", "contraction"), open01=("lambda_min",), angle=("half_angle", "converge_angle"),
                   angle_list=("angles",)),
    "rocket": dict(pos=("isp", "m0", "mf", "thrust"), nonneg=("dv",), frac=("structure_fraction",)),
    "oxfuel": dict(pos=("phi",)),
    "blast": dict(pos=("energy", "tnt_mass", "tnt_energy", "vessel_p", "vessel_v", "radius", "symmetry"), gt1=("gamma",), unit=("efficiency",)),
    "bleve": dict(pos=("mass", "cp", "hfg", "prupt", "alpha", "beta"), unit=("efficiency",), nonneg=("dT_heat",)),
    "mixing": dict(pos=("length", "diffusivity", "viscosity", "rho_air", "points"), frac=("x0",), nonneg=("d_rho",)),
    "cellsize": dict(pos=("factor", "cells_per_induction", "diameter", "length")),
    "pde": dict(pos=("diameter", "length", "fill", "fill_velocity", "frequency", "impulse", "cell_size", "factor", "exhaust_factor",
                     "target_thrust", "min_ld"), nonneg=("p0", "dead_time", "purge_factor", "decay_beta", "blowdown"),
                unit=("fill",), open01=("thrust_fraction",), pair=("d_range", "l_range")),
}


def _validate(args):
    r = _RULES.get(args.what)
    if not r:
        return

    def get(n):
        return getattr(args, n, None)

    def opt(n):
        return "--" + n.replace("_", "-")
    for n in r.get("pos", ()):
        v = get(n)
        if v is not None and not v > 0:
            raise NativeFoamError("%s must be > 0 (got %g)" % (opt(n), v))
    for n in r.get("nonneg", ()):
        v = get(n)
        if v is not None and v < 0:
            raise NativeFoamError("%s must be >= 0 (got %g)" % (opt(n), v))
    for n in r.get("gt1", ()):
        v = get(n)
        if v is not None and not v > 1.0:
            raise NativeFoamError("%s must be > 1 (got %g)" % (opt(n), v))
    for n in r.get("unit", ()):
        v = get(n)
        if v is not None and not 0.0 < v <= 1.0:
            raise NativeFoamError("%s must lie in (0, 1] (got %g)" % (opt(n), v))
    for n in r.get("frac", ()):
        v = get(n)
        if v is not None and not 0.0 <= v < 1.0:
            raise NativeFoamError("%s must lie in [0, 1) (got %g)" % (opt(n), v))
    for n in r.get("open01", ()):
        v = get(n)
        if v is not None and not 0.0 < v < 1.0:
            raise NativeFoamError("%s must lie between 0 and 1 (got %g)" % (opt(n), v))
    for n in r.get("angle", ()):
        v = get(n)
        if v is not None and not 0.0 < v < 90.0:
            raise NativeFoamError("%s must lie between 0 and 90 degrees (got %g)" % (opt(n), v))
    for n in r.get("angle_list", ()):
        for v in get(n) or []:
            if not 0.0 < v < 90.0:
                raise NativeFoamError("%s: every angle must lie between 0 and 90 degrees (got %g)" % (opt(n), v))
    for n in r.get("pair", ()):
        v = get(n)
        if v is not None and (len(v) != 2 or not (0.0 < v[0] <= v[1])):
            raise NativeFoamError("%s needs two numbers MIN,MAX with 0 < MIN <= MAX" % opt(n))
    if args.what == "pde" and args.grid is not None and args.grid < 2:
        raise NativeFoamError("--grid must be >= 2")
    if args.what == "bleve" and args.Trupt is not None and args.Tb is not None and args.Trupt <= args.Tb:
        raise NativeFoamError("--Trupt must exceed the boiling point --Tb: a liquid below its boiling point does not flash")
    if args.what == "rocket" and args.m0 and args.mf and args.mf >= args.m0:
        raise NativeFoamError("--mf must be smaller than --m0")
    if args.what == "mixing" and args.times and any(t < 0 for t in args.times):
        raise NativeFoamError("--times must be >= 0")


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    try:
        if args.T:
            if args.what == "ignition":
                args.T_list = args.T
                args.T = None
            else:
                args.T = float(args.T)
        else:
            args.T = None
        _validate(args)
        if args.what == "vce":
            return cmd_vce(args)
        if args.what == "rocket":
            return cmd_rocket(args)
        if args.what == "oxfuel":
            return cmd_oxfuel(args)
        if args.what == "nozzle":
            return cmd_nozzle(args)
        if args.what in ("blast", "bleve", "mixing"):
            if args.what == "blast":
                if args.efficiency is None:
                    args.efficiency = 1.0
                return cmd_blast(args)
            return cmd_bleve(args) if args.what == "bleve" else cmd_mixing(args)
        s = setup(args)
        fn = {"mixture": cmd_mixture, "equilibrium": cmd_equilibrium, "cj": cmd_cj, "znd": cmd_znd,
              "ignition": cmd_ignition, "budget": cmd_budget, "cellsize": cmd_cellsize,
              "flammability": cmd_flammability, "pde": cmd_pde}[args.what]
        return fn(s, args)
    except (NativeFoamError, ValueError) as e:
        sys.stderr.write("nativefoam calc: error: %s\n" % e)
        return 2
