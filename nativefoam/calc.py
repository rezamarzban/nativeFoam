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
    print("  against measured cell sizes of your mixture (e.g. the Caltech detonation database) when you have them.")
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
            print("  against a measured cell size of your mixture when you have one.")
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
    print("\nscaled distances used by the massTransfer BLEVE script")
    for name, Z in (("glass breakage", 14.5), ("eardrum damage", 3.7), ("lung injury", 2.8)):
        print("  %-15s Z = %-5g p_s = %7.2f kPa   R = %.4g m" % (name, Z, HZ.kinney_graham(Z) * HZ.P_ATM / 1e3, Z * w13))
    for R in args.distance:
        Z = R / w13
        print("  at R = %g m: Z = %.3f, p_s = %.4g kPa" % (R, Z, HZ.kinney_graham(Z) * HZ.P_ATM / 1e3))
    return W


def cmd_blast(args):
    gamma = args.gamma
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
    print("  (gamma = %g is yours to choose; for a combustion kernel use the real mixture's gamma from `calc mixture`)" % gamma)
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
    print("  fireball (flashed mass %.4g kg)        : D = %.3g m (5.8 m^1/3);  duration %.3g s (Roberts 0.45 m^1/3) to %.3g s (massTransfer 0.9 m^1/4)"
          % (mf, HZ.fireball_diameter(mf), HZ.fireball_duration_roberts(mf), HZ.fireball_duration_massTransfer(mf)))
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
                                                   else "NOT air: the limits are for fuel in AIR (21 % O2); in your oxidiser they differ strongly"))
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
    print("Vapour-cloud burn-up of %g kg liquid, first ignitable vapour %g kg (models of massTransfer/gasoline_cylinder_VCE.py)" % (args.M_total, args.M0))
    print("\ndiscrete explosion-feedback model, growth factor r = %g, burn time of a mass M: 0.9 M^0.25 s" % args.growth_factor)
    print("  %5s %10s %24s" % ("step", "time [s]", "cumulative burned [kg]"))
    for i, t, c in rows:
        print("  %5d %10.2f %24.2f" % (i, t, c))
    print("  (the last step is capped by the remaining liquid as in the script, so the sum can exceed the liquid mass slightly)")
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
                                     "cellsize", "blast", "bleve", "mixing", "flammability", "vce"])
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
    g.add_argument("--gamma", type=float, default=1.4, help="blast: gas gamma for the Brode energy / hot sphere (default 1.4)")
    g.add_argument("--radius", type=float, help="blast: radius of the hot sphere in the CFD mesh [m]")
    g.add_argument("--symmetry", type=float, default=1.0, help="blast: 1/this of the sphere is in the domain (8 = octant)")
    g.add_argument("--surface", action="store_true", help="blast: surface burst (W x 1.8)")
    g.add_argument("--overpressure", type=lambda t: [float(v) for v in t.split(",")], default=[5, 10, 20, 35, 70, 100],
                   help="blast: overpressures [kPa], comma list")
    g.add_argument("--distance", type=lambda t: [float(v) for v in t.split(",")], default=[], help="blast: distances [m], comma list")
    g.add_argument("--fluid", help="bleve: propane or gasoline (property values of the massTransfer script)")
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
    g.add_argument("--M-total", type=float, default=7.5, help="vce: liquid mass [kg] (default 7.5, the script)")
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
    g.add_argument("--lel", type=float, help="mixing: lower explosive limit [vol%]")
    g.add_argument("--uel", type=float, help="mixing: upper explosive limit [vol%]")
    g.add_argument("--emit-regions", type=float, metavar="T", help="mixing: print case.py regions for the column at time T [s]")
    g.add_argument("--gas", help="mixing: species name of the released gas (H2 CH4 C2H6 C3H8 C2H4 C2H2 CO NH3 CH3OH): its handbook LEL/UEL are used when --lel/--uel are not given; --emit-regions default H2")
    return ap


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
        if args.what == "vce":
            return cmd_vce(args)
        if args.what in ("blast", "bleve", "mixing"):
            if args.what == "blast":
                if args.efficiency is None:
                    args.efficiency = 1.0
                return cmd_blast(args)
            return cmd_bleve(args) if args.what == "bleve" else cmd_mixing(args)
        s = setup(args)
        fn = {"mixture": cmd_mixture, "equilibrium": cmd_equilibrium, "cj": cmd_cj, "znd": cmd_znd,
              "ignition": cmd_ignition, "budget": cmd_budget, "cellsize": cmd_cellsize,
              "flammability": cmd_flammability}[args.what]
        return fn(s, args)
    except (NativeFoamError, ValueError) as e:
        sys.stderr.write("nativefoam calc: error: %s\n" % e)
        return 2
