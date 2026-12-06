"""Pre-run calculators for a mixture/case (they read the same case.py as nativefoam).

    nativefoam calc mixture     [CASE]   properties of the initial mixture (density, gamma, sound speed ...)
    nativefoam calc equilibrium [CASE]   adiabatic flame temperature / equilibrium composition
    nativefoam calc cj          [CASE]   Chapman-Jouguet speed and state, von Neumann state
    nativefoam calc znd         [CASE]   ZND reaction-zone lengths and mesh-resolution advice
    nativefoam calc ignition    [CASE]   constant-pressure autoignition delay
    nativefoam calc budget      [CASE]   time step and number of steps the case needs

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
    ap.add_argument("what", choices=["mixture", "equilibrium", "cj", "znd", "ignition", "budget"])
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
        s = setup(args)
        fn = {"mixture": cmd_mixture, "equilibrium": cmd_equilibrium, "cj": cmd_cj, "znd": cmd_znd,
              "ignition": cmd_ignition, "budget": cmd_budget}[args.what]
        return fn(s, args)
    except (NativeFoamError, ValueError) as e:
        sys.stderr.write("nativefoam calc: error: %s\n" % e)
        return 2
