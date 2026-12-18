"""Tests of the calculators (calc), post-processing (post) and GIF animation (gif)."""
import io
import contextlib
import math
import os
import random
import shutil
import struct
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)

from nativefoam import (NativeFoamError, mechanism as M, thermo as TH, kinetics as K,       # noqa: E402
                        equilibrium as EQ, detonation as DT, reactor as RX, cli, calc, post,
                        animate, gifenc, draw, foamio, propulsion as PR, pde_model as PM)
import synth   # noqa: E402

H2 = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]
EXAMPLES = os.path.join(ROOT, "examples")


def quiet(fn, *a, **k):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = fn(*a, **k)
    return rc, buf.getvalue()


class H2Air(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mech = M.load("NH3-33").subset(H2)
        cls.th = TH.Thermo(cls.mech)
        cls.kin = K.Kinetics(cls.mech, cls.th)
        cls.eq = EQ.Equilibrium(cls.th)
        cls.Y = cls.th.dict_to_Y({"H2": 2, "O2": 1, "N2": 3.76})


class ThermoTests(H2Air):
    def test_formation_enthalpies(self):
        full = TH.Thermo(M.load("NH3-33"))
        for name, kj in (("H2O", -241.83), ("NH3", -45.9), ("H", 218.0), ("N2", 0.0), ("O2", 0.0)):
            s = full.sp[full.index[name]]
            self.assertAlmostEqual(TH.RU * 298.15 * s.h_RT(298.15) / 1e6, kj, delta=0.1, msg=name)

    def test_air(self):
        Y = self.th.dict_to_Y({"N2": 0.79, "O2": 0.21})
        self.assertAlmostEqual(self.th.gamma(300, Y), 1.4, delta=0.003)
        self.assertAlmostEqual(self.th.sound_speed(300, Y), 347.5, delta=1.5)
        self.assertAlmostEqual(self.th.rho(300, 101325, Y), 1.172, delta=0.002)   # W = 28.85

    def test_T_from_h(self):
        h = self.th.h(1234.5, self.Y)
        self.assertAlmostEqual(self.th.T_from_h(h, self.Y), 1234.5, places=6)


class KineticsTests(H2Air):
    def test_parse_all_reactions_of_both_mechanisms(self):
        self.assertEqual(len(self.kin.reactions), 30)
        full = M.load("NH3-33")
        k = K.Kinetics(full, TH.Thermo(full))
        self.assertEqual(len(k.reactions), 251)
        kinds = set(r.kind for r in k.reactions)
        self.assertEqual(kinds, {"Arrhenius", "ThirdBodyArrhenius", "ArrheniusTroeFallOff",
                                 "ArrheniusLindemannFallOff"})

    def test_detailed_balance_at_equilibrium(self):
        """At the independently computed equilibrium every reversible reaction satisfies Kc and the
        net production rates vanish (checks thermo + Kc + rates + the equilibrium solver together)."""
        b = self.eq.element_amounts(self.Y)
        for T, p in ((1500, 1e5), (2500, 1e5), (3500, 2e6)):
            st = self.eq.tp(T, p, b, y0=self.Y)
            g = [s.g_RT(T) for s in self.th.sp]
            C = [p / (TH.RU * T) * x for x in st.X]
            for r in self.kin.reactions:
                if not r.reversible:
                    continue
                if any(C[i] <= 1e-300 for i, _ in r.nu):
                    continue
                lhs = sum(v * math.log(C[i]) for i, v in r.nu)
                self.assertAlmostEqual(lhs, math.log(self.kin.Kc(r, T, g)), places=8, msg=r.equation)
            w = self.kin.production_rates(T, C)
            self.assertLess(max(abs(v) for v in w), 1e-6)

    def test_unsupported_type_is_reported(self):
        m = M.load("NH3-33").subset(H2)
        m.reactions_text = m.reactions_text.replace("reversibleArrhenius", "reversibleFoo", 1)
        with self.assertRaises(NativeFoamError):
            K.Kinetics(m, self.th)


class EquilibriumTests(H2Air):
    def test_flame_temperature(self):
        st = self.eq.hp(self.th.h(300, self.Y), 101325, self.Y)
        self.assertTrue(2350 < st.T < 2440, st.T)             # stoichiometric H2-air, ~2380-2400 K
        b0, b1 = self.eq.element_amounts(self.Y), self.eq.element_amounts(st.Y)
        for a, c in zip(b0, b1):
            self.assertAlmostEqual(a, c, delta=1e-9 * max(b0))
        self.assertAlmostEqual(sum(st.Y), 1.0, places=9)

    def test_low_temperature_refused(self):
        with self.assertRaises(NativeFoamError):
            self.eq.tp(300, 1e5, self.eq.element_amounts(self.Y), y0=self.Y)

    def test_full_mechanism(self):
        full = M.load("NH3-33")
        th = TH.Thermo(full)
        eq = EQ.Equilibrium(th)
        Y = th.dict_to_Y({"NH3": 4, "O2": 3, "AR": 1})
        st = eq.hp(th.h(300, Y), 101325, Y)
        self.assertTrue(2000 < st.T < 3500, st.T)


class DetonationTests(H2Air):
    @classmethod
    def setUpClass(cls):
        super(DetonationTests, cls).setUpClass()
        cls.cj, cls.vn = DT.chapman_jouguet(cls.th, cls.eq, cls.Y, 300.0, 101325.0)

    def test_cj_values(self):
        cj = self.cj
        # stoichiometric H2-air, 1 atm, 300 K (literature, with NOx: D ~1.97 km/s, p ~15.6 atm, T ~2950 K)
        self.assertTrue(1950 < cj.D < 2000, cj.D)
        self.assertTrue(14.5 < cj.p / 101325 < 17.0, cj.p / 101325)
        self.assertTrue(2900 < cj.T < 3010, cj.T)
        # CJ condition: wave-frame speed equals the (equilibrium) sound speed, below the frozen one
        self.assertTrue(0.95 * cj.c_frozen < cj.w < cj.c_frozen)

    def test_von_neumann(self):
        vn = self.vn
        self.assertTrue(vn.p > self.cj.p)
        self.assertAlmostEqual(vn.rho * vn.w, vn.rho1 * self.cj.D, delta=1e-6 * vn.rho1 * self.cj.D)
        # momentum
        self.assertAlmostEqual(vn.p + vn.rho * vn.w ** 2, vn.p1 + vn.rho1 * self.cj.D ** 2,
                               delta=1e-6 * vn.Pm)

    def test_inert_mixture_has_no_cj_state(self):
        Y = self.th.dict_to_Y({"N2": 0.79, "O2": 0.21})
        with self.assertRaises(NativeFoamError) as c:
            DT.chapman_jouguet(self.th, self.eq, Y, 300.0, 101325.0)
        self.assertIn("no detonation", str(c.exception))

    def test_subsonic_shock_rejected(self):
        with self.assertRaises(NativeFoamError):
            DT.frozen_shock(self.th, self.Y, 300.0, 101325.0, 100.0)

    def test_znd(self):
        z = DT.znd(self.th, self.kin, self.Y, 300.0, 101325.0, self.cj.D, cj=self.cj)
        self.assertGreater(z.reached, 0.97)
        self.assertTrue(5e-5 < z.x_ind < 1e-3, z.x_ind)
        self.assertTrue(z.x10 < z.x50 < z.x90)
        T_end = z.profile["T"][-1]
        self.assertAlmostEqual(T_end / self.cj.T, 1.0, delta=0.02)
        # the wave-frame state satisfies mass and momentum all along the profile
        pr = z.profile
        for k in (0, len(pr["t"]) // 2, -1):
            self.assertAlmostEqual(pr["rho"][k] * pr["w"][k], z.vn.m, delta=1e-6 * z.vn.m)
            self.assertAlmostEqual(pr["p"][k] + pr["rho"][k] * pr["w"][k] ** 2, z.vn.Pm, delta=1e-6 * z.vn.Pm)

    def test_overdriven_is_faster_reacting(self):
        z1 = DT.znd(self.th, self.kin, self.Y, 300.0, 101325.0, self.cj.D * 1.05, cj=self.cj)
        z0 = DT.znd(self.th, self.kin, self.Y, 300.0, 101325.0, self.cj.D * 1.0, cj=self.cj)
        self.assertLess(z1.x_ind, z0.x_ind)


class IgnitionTests(H2Air):
    def test_delay_trend_and_end_state(self):
        a = RX.ignition(self.th, self.kin, 1000.0, 101325.0, self.Y, t_max=0.01)
        b = RX.ignition(self.th, self.kin, 1200.0, 101325.0, self.Y, t_max=0.01)
        self.assertTrue(1e-5 < b.tau < a.tau < 1e-2, (a.tau, b.tau))
        eq = self.eq.hp(self.th.h(1200.0, self.Y), 101325.0, self.Y)
        self.assertAlmostEqual(b.T_final / eq.T, 1.0, delta=0.01)

    def test_cold_mixture_does_not_ignite(self):
        r = RX.ignition(self.th, self.kin, 400.0, 101325.0, self.Y, t_max=1e-3)
        self.assertIsNone(r.tau)


class CalcCli(unittest.TestCase):
    def test_commands(self):
        ex = os.path.join(EXAMPLES, "tube1d")
        for what, expect in (("mixture", "sound speed"), ("equilibrium", "T = 23"), ("cj", "D_CJ"),
                             ("budget", "time step")):
            rc, out = quiet(calc.main, [what, ex])
            self.assertEqual(rc, 0, what)
            self.assertIn(expect, out, what)

    def test_ignition_list_and_overrides(self):
        rc, out = quiet(calc.main, ["ignition", "--mechanism", "NH3-33", "--species", ",".join(H2),
                                    "--composition", "H2:2,O2:1,N2:3.76", "--T", "1100,1300", "--tmax", "0.01"])
        self.assertEqual(rc, 0)
        self.assertIn("1100.0", out)
        self.assertIn("1300.0", out)

    def test_znd_resolution_advice(self):
        rc, out = quiet(calc.main, ["znd", os.path.join(EXAMPLES, "tube1d")])
        self.assertEqual(rc, 0)
        self.assertIn("induction length", out)
        self.assertIn("cells per induction length", out)
        self.assertIn("very coarse", out)          # 0.25 mm cells vs ~0.2 mm induction length

    def test_routing_through_main_cli(self):
        rc, out = quiet(cli.main, ["calc", "mixture", os.path.join(EXAMPLES, "shocktube_air")])
        self.assertEqual(rc, 0)
        self.assertIn("gamma", out)

    def test_errors(self):
        for argv in (["cj"], ["mixture", "--composition", "XX:1"], ["budget", "--composition", "N2:1"]):
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf):
                rc = calc.main(argv)
            self.assertEqual(rc, 2, argv)


class HazardFormulas(unittest.TestCase):
    """nativefoam.hazard: closed forms checked against known values and independent solutions."""

    def test_kinney_graham_is_monotonic_and_matches_the_script_thresholds(self):
        from nativefoam import hazard as H
        zs = [0.1, 0.5, 1, 2, 3.7, 10, 14.5, 30]
        ps = [H.kinney_graham(z) for z in zs]
        self.assertTrue(all(a > b for a, b in zip(ps, ps[1:])))
        # typical scaled distances: glass breakage ~ 6 kPa, eardrum ~ 50 kPa, lung ~ 100 kPa
        self.assertAlmostEqual(H.kinney_graham(14.5) * H.P_ATM / 1e3, 6.3, delta=0.3)
        self.assertAlmostEqual(H.kinney_graham(3.7) * H.P_ATM / 1e3, 52.6, delta=1.0)
        self.assertAlmostEqual(H.kinney_graham(2.8) * H.P_ATM / 1e3, 96.0, delta=2.0)

    def test_scaled_distance_inverts_the_fit(self):
        from nativefoam import hazard as H
        for ratio in (0.03, 0.1, 0.5, 2.0):
            self.assertAlmostEqual(H.kinney_graham(H.scaled_distance_for(ratio)), ratio, delta=1e-6 * ratio)
        with self.assertRaises(NativeFoamError):
            H.scaled_distance_for(1e-9)

    def test_brode_energy_and_sphere(self):
        from nativefoam import hazard as H
        E = H.brode_energy(1e7, 1.0, 1.4)
        self.assertAlmostEqual(E, (1e7 - H.P_ATM) / 0.4, delta=1.0)
        self.assertAlmostEqual(H.sphere_volume(H.sphere_radius(2.5)), 2.5, places=12)
        r = 0.4
        p = H.hot_sphere_pressure(E, r, 1.4)           # energy conserved: (p - p0) V / (gamma - 1) = E
        self.assertAlmostEqual((p - H.P_ATM) * H.sphere_volume(r) / 0.4, E, delta=1e-6 * E)

    def test_bleve_numbers_of_the_propane_script(self):
        from nativefoam import hazard as H
        f = H.flash_fraction(2.5, 80 + 42, 375.0)
        self.assertAlmostEqual(f, 0.8133, places=3)
        self.assertAlmostEqual(H.superheat_limit_temperature(96.7 + 273.15) - 273.15, 57.87, places=1)
        self.assertAlmostEqual(H.hydraulic_pressure_rise(0.0025, 0.0015, 50), 83.33, places=1)
        self.assertAlmostEqual(H.antoine_temperature(30, 4.53678, 1149.36, 24.906) - 273.15, 77.6, delta=0.1)
        self.assertEqual(H.flash_fraction(2.5, 500, 100), 1.0)

    def test_diffusion_series_matches_finite_differences(self):
        from nativefoam import hazard as H
        L, D, n = 2.0, 2.2e-5, 81
        z = [L * i / (n - 1) for i in range(n)]
        dz = z[1] - z[0]
        dt = 0.2 * dz * dz / D
        c, t = [1.0] * n, 0.0
        while t < 12000.0:
            new = c[:]
            new[0] = c[0] + D * dt / dz ** 2 * 2 * (c[1] - c[0])
            for i in range(1, n - 1):
                new[i] = c[i] + D * dt / dz ** 2 * (c[i + 1] - 2 * c[i] + c[i - 1])
            new[-1] = 0.0
            c, t = new, t + dt
        for i in (0, 20, 40, 60):
            self.assertAlmostEqual(c[i], H.diffusion_profile(z[i], t, L, D, 1.0), delta=2e-3)
        self.assertEqual(H.diffusion_profile(1.0, 0.0, L, D, 3.0), 3.0)

    def test_shrinking_core_and_flammable_span(self):
        from nativefoam import hazard as H
        self.assertEqual(H.shrinking_core_moles(2.0, 40.0, 0.0), 0.0)
        self.assertEqual(H.shrinking_core_moles(2.0, 40.0, 50.0), 2.0)
        self.assertAlmostEqual(H.shrinking_core_moles(2.0, 40.0, 20.0), 2.0 * (1 - 0.125))
        self.assertEqual(H.flammable_span([0, 1, 2, 3], [5, 4, 2, 0.5], 2.5, 80), (0, 1))
        self.assertIsNone(H.flammable_span([0, 1], [1, 0.5], 2.5, 80))


class HazardCli(unittest.TestCase):
    def test_blast_vessel_and_energy(self):
        rc, out = quiet(calc.main, ["blast", "--vessel-p", "1e7", "--vessel-v", "1", "--symmetry", "8"])
        self.assertEqual(rc, 0)
        self.assertIn("TNT equivalent W = 5.38 kg", out)
        self.assertIn("glass breakage", out)
        self.assertIn('regions = [dict(shape="sphere"', out)
        rc, out = quiet(calc.main, ["blast", "--tnt-mass", "1", "--distance", "10"])
        self.assertEqual(rc, 0)
        self.assertIn("at R = 10 m", out)
        rc, out = quiet(calc.main, ["blast", "--energy", "5e6", "--radius", "0.05"])
        self.assertIn("WARNING", out)                      # 5 MJ in a 5 cm sphere exceeds the thermo range

    def test_bleve_propane_matches_the_script(self):
        rc, out = quiet(calc.main, ["bleve", "--fluid", "propane", "--mass", "10", "--prupt", "30",
                                    "--alpha", "0.0025", "--beta", "0.0015", "--dT-heat", "50"])
        self.assertEqual(rc, 0)
        self.assertIn("0.813", out)
        self.assertIn("762.5 kJ", out)                     # blast energy of the script
        self.assertIn("W = 0.1658 kg", out)                # TNT equivalent of the script
        self.assertIn("77.6 C", out)
        self.assertIn("83.33 MPa", out)

    def test_mixing_dimensionless_numbers_and_profile(self):
        rc, out = quiet(calc.main, ["mixing", "--length", "2", "--d-rho", "0.5", "--x0", "0.0428", "--times", "0,3600",
                                    "--lel", "2.5", "--uel", "80", "--emit-regions", "3600", "--gas", "C2H2"])
        self.assertEqual(rc, 0)
        self.assertIn("Sc = 0.709", out)
        self.assertIn("flammable span", out)
        self.assertIn("composition=dict(C2H2=", out)
        self.assertEqual(out.count("dict(shape=\"box\""), 10)
        self.assertIn("max=(2.02, 1, 1)", out)             # the last layer reaches past the tube end

    def test_cellsize_of_tube1d(self):
        rc, out = quiet(calc.main, ["cellsize", os.path.join(EXAMPLES, "tube1d"), "--diameter", "0.05", "--length", "1"])
        self.assertEqual(rc, 0)
        self.assertIn("lambda = A * Delta_i", out)
        self.assertIn("d_c ~ 13 lambda", out)
        self.assertIn("cells per induction length", out)
        self.assertIn("cells in 2-D", out)
        rc, out = quiet(calc.main, ["cellsize", os.path.join(EXAMPLES, "tube1d"), "--factor", "20"])
        self.assertIn("A = 20", out)

    def test_errors(self):
        for argv in (["blast"], ["bleve"], ["bleve", "--fluid", "water", "--mass", "1"], ["mixing"], ["cellsize"]):
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf):
                rc = calc.main(argv)
            self.assertEqual(rc, 2, argv)


class SyntheticCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp()
        with contextlib.redirect_stdout(io.StringIO()):
            cls.d1 = synth.make(os.path.join(EXAMPLES, "tube1d"), os.path.join(cls.root, "tube"))
            cls.d2 = synth.make(os.path.join(EXAMPLES, "channel2d"), os.path.join(cls.root, "ch"),
                                times=(0, 5e-6, 1e-5, 1.5e-5))
            cls.d3 = synth.make(os.path.join(EXAMPLES, "blast3d"), os.path.join(cls.root, "b3"),
                                speed=1500, x0=0.0, width=0.006, times=(0, 4e-6, 8e-6))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root)


class PostTests(SyntheticCase):
    def test_reader(self):
        c = foamio.Case(self.d1)
        self.assertEqual(c.n_cells, 400)
        self.assertEqual([d for _, d in c.times][:3], ["0", "5e-06", "1e-05"])
        self.assertEqual(c.resolve_time("latest"), "3e-05")
        self.assertEqual(c.resolve_time(1.1e-5), "1e-05")
        self.assertAlmostEqual(sum(c.volumes), 0.1 * 0.01 * 0.02, places=12)
        self.assertEqual(len(c.get("Umag", "3e-05")), 400)
        self.assertTrue(all(0 <= m < 1 for m in c.get("Mach", "3e-05")))
        with self.assertRaises(NativeFoamError):
            c.get("U", "3e-05")

    def test_front_speed(self):
        rc, out = quiet(post.main, ["front", self.d1, "--cj"])
        self.assertEqual(rc, 0)
        self.assertIn("1900.0 m/s", out)
        self.assertIn("front speed / D_CJ = 0.96", out)

    def test_front_other_axis_and_threshold(self):
        rc, out = quiet(post.main, ["front", self.d1, "--threshold", "2e6", "--window", "0"])
        self.assertEqual(rc, 0)
        self.assertIn("p > 2e+06", out)

    def test_probe_profile_history_integrals_csv(self):
        csvf = os.path.join(self.root, "probe.csv")
        rc, out = quiet(post.main, ["probe", self.d1, "--at", "0.04,0.005,0", "--fields", "p,T,H2",
                                    "--csv", csvf])
        self.assertEqual(rc, 0)
        with open(csvf) as fh:
            rows = fh.read().split("\n")
        self.assertEqual(rows[0], "time,p,T,H2")
        self.assertEqual(len(rows) - 1, 7 + 1)                  # header + 7 times + trailing newline
        rc, out = quiet(post.main, ["profile", self.d1, "--from", "0,0.005,0", "--to", "0.1,0.005,0", "-n", "50",
                                    "--csv", os.path.join(self.root, "prof.csv")])
        self.assertEqual(rc, 0)
        rc, out = quiet(post.main, ["history", self.d1])
        self.assertIn("p_max", out)
        rc, out = quiet(post.main, ["integrals", self.d1, "--species"])
        self.assertIn("m_H2O", out)
        o = os.path.join(self.root, "cells.csv")
        rc, out = quiet(post.main, ["csv", self.d1, "--time", "3e-05", "--fields", "p,T", "-o", o])
        self.assertEqual(rc, 0)
        with open(o) as fh:
            lines = fh.read().strip().split("\n")
        self.assertEqual(len(lines), 401)
        self.assertEqual(lines[0], "x,y,z,p,T")

    def test_info_and_errors(self):
        rc, out = quiet(post.main, ["info", self.d1])
        self.assertIn("cells     : 400", out)
        buf = io.StringIO()
        with contextlib.redirect_stderr(buf):
            self.assertEqual(post.main(["info", os.path.join(self.root, "nothing")]), 2)

    def test_nearest_matches_brute_force(self):
        random.seed(3)
        pts = [(random.random(), random.random(), random.random()) for _ in range(500)]
        near = post.Nearest(pts)
        for _ in range(60):
            q = (random.random() * 1.2 - .1, random.random(), random.random())
            k, d = near.find(q)
            best = min(range(len(pts)), key=lambda i: sum((pts[i][j] - q[j]) ** 2 for j in range(3)))
            self.assertEqual(k, best)
        flat = [(x / 100.0, 0.0, 0.0) for x in range(100)]       # a 1-D row
        self.assertEqual(post.Nearest(flat).find((0.5049, 0, 0))[0], 50)

    def test_parallel_case_is_refused_clearly(self):
        d = os.path.join(self.root, "par")
        shutil.copytree(self.d1, d)
        for t in os.listdir(d):
            if t not in ("constant", "system"):
                shutil.rmtree(os.path.join(d, t))
        os.makedirs(os.path.join(d, "processor0"))
        with self.assertRaises(NativeFoamError) as c:
            foamio.Case(d)
        self.assertIn("reconstructPar", str(c.exception))


# ----------------------------------------------------- independent GIF reader
def read_gif(path):
    """Minimal GIF89a reader written from the specification (does not use gifenc)."""
    with open(path, "rb") as fh:
        data = fh.read()
    assert data[:6] == b"GIF89a"
    w, h, packed, bg, asp = struct.unpack("<HHBBB", data[6:13])
    pos = 13
    ncol = 2 << (packed & 7)
    pal = [tuple(data[pos + 3 * i:pos + 3 * i + 3]) for i in range(ncol)]
    pos += 3 * ncol
    frames, delays, loop = [], [], None
    while data[pos] != 0x3B:
        b = data[pos]
        if b == 0x21:
            label = data[pos + 1]
            pos += 2
            blocks = []
            while data[pos] != 0:
                blocks.append(data[pos + 1:pos + 1 + data[pos]])
                pos += 1 + data[pos]
            pos += 1
            if label == 0xF9:
                delays.append(struct.unpack("<H", blocks[0][1:3])[0])
            elif label == 0xFF and blocks[0] == b"NETSCAPE2.0":
                loop = struct.unpack("<H", blocks[1][1:3])[0]
        elif b == 0x2C:
            left, top, iw, ih, ipk = struct.unpack("<HHHHB", data[pos + 1:pos + 10])
            pos += 10
            mcs = data[pos]
            pos += 1
            payload = bytearray()
            while data[pos] != 0:
                payload += data[pos + 1:pos + 1 + data[pos]]
                pos += 1 + data[pos]
            pos += 1
            frames.append(lzw_decode(bytes(payload), mcs, iw * ih))
        else:
            raise AssertionError("bad block %x" % b)
    return w, h, pal, frames, delays, loop


def lzw_decode(payload, mcs, npix):
    clear, eoi = 1 << mcs, (1 << mcs) + 1
    out = []
    table = None
    size = mcs + 1
    buf = bits = 0
    pos = 0
    prev = None
    while len(out) < npix:
        while bits < size:
            buf |= payload[pos] << bits
            pos += 1
            bits += 8
        code = buf & ((1 << size) - 1)
        buf >>= size
        bits -= size
        if code == clear:
            table = [[i] for i in range(clear)] + [None, None]
            size = mcs + 1
            prev = None
            continue
        if code == eoi:
            break
        if prev is None:
            entry = table[code]
        elif code < len(table):
            entry = table[code]
            table.append(prev + [entry[0]])
        else:
            entry = prev + [prev[0]]
            table.append(entry)
        out.extend(entry)
        prev = entry
        if len(table) >= (1 << size) and size < 12:
            size += 1
    return bytes(out[:npix])


class GifTests(unittest.TestCase):
    def test_lzw_roundtrip_including_table_resets(self):
        random.seed(7)
        for data in (bytes((x * y // 7) % 256 for y in range(120) for x in range(150)),
                     bytes(random.randrange(256) for _ in range(30000)),
                     bytes([5]) * 20000, bytes([1, 2, 3]) * 5000, b"\x07"):
            self.assertEqual(lzw_decode(gifenc.lzw_encode(data), 8, len(data)), data)

    def test_write_and_read_back(self):
        d = tempfile.mkdtemp()
        try:
            frames = [bytes((i + x) % 256 for y in range(40) for x in range(60)) for i in range(3)]
            pal = [(i, i, i) for i in range(256)]
            path = os.path.join(d, "a.gif")
            gifenc.write_gif(path, frames, 60, 40, pal, [10, 10, 80])
            w, h, p, got, delays, loop = read_gif(path)
            self.assertEqual((w, h, loop), (60, 40, 0))
            self.assertEqual(got, frames)
            self.assertEqual(delays, [10, 10, 80])
            self.assertEqual(p[17], (17, 17, 17))
            with self.assertRaises(NativeFoamError):
                gifenc.write_gif(path, [b"xx"], 60, 40, pal, 10)
        finally:
            shutil.rmtree(d)

    def test_colormaps_and_font(self):
        for name in draw.CMAPS:
            cm = draw.colormap(name)
            self.assertEqual(len(cm), draw.N_CMAP)
            self.assertTrue(all(0 <= c <= 255 for rgb in cm for c in rgb))
        cv = draw.Canvas(60, 20)
        cv.text(2, 2, "T = 1.5E-05 S [PA]", draw.BLACK, 1)
        self.assertIn(draw.BLACK, cv.px)
        t = draw.log_ticks(1e5, 3e6)
        self.assertEqual(t, [1e5, 2e5, 5e5, 1e6, 2e6])
        self.assertEqual(draw.nice_ticks(0, 0.1, 5)[0], 0)


class GifAnimation(SyntheticCase):
    def run_gif(self, case, field, *extra):
        out = os.path.join(self.root, "%s_%s.gif" % (os.path.basename(case), field))
        rc, text = quiet(animate.main, [case, field, "-o", out] + list(extra))
        self.assertEqual(rc, 0, text)
        return read_gif(out), text

    def test_line_plot_1d(self):
        (w, h, pal, frames, delays, loop), text = self.run_gif(self.d1, "p", "--trace-first")
        self.assertEqual((w, h), (720, 360))
        self.assertEqual(len(frames), 7)
        self.assertIn("line plot", text)
        self.assertEqual(len(set(frames)), 7)               # the front moves: every frame differs
        self.assertGreater(delays[-1], delays[0])           # hold on the last frame

    def test_map_2d_and_options(self):
        (w, h, pal, frames, delays, loop), text = self.run_gif(self.d2, "T", "--cmap", "inferno",
                                                              "--every", "2", "--size", "500")
        self.assertEqual(w, 500)
        self.assertEqual(len(frames), 2)
        self.assertIn("map plot", text)
        used = set(frames[0])
        self.assertGreater(len(used), 5)                    # colours, text and axes are all there

    def test_3d_slice_and_log_and_derived(self):
        (w, h, *_), text = self.run_gif(self.d3, "p", "--slice", "z=0.025", "--log")
        self.assertEqual(h > 300, True)
        self.assertIn("map plot", text)
        (_, _, _, frames, _, _), text = self.run_gif(self.d1, "Mach")
        self.assertEqual(len(frames), 7)
        self.run_gif(self.d1, "Umag", "--no-zero", "--max-frames", "3", "--range", "0,900")

    def test_3d_default_slice_message(self):
        _, text = self.run_gif(self.d3, "T")
        self.assertIn("showing the slice z", text)

    def test_errors(self):
        for argv in ([self.d1, "nosuchfield"], [self.d1, "p", "--size", "50"],
                     [self.d3, "p", "--slice", "z=7"], [self.d3, "p", "--slice", "bad"]):
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf):
                self.assertEqual(animate.main(argv + ["-o", os.path.join(self.root, "x.gif")]), 2, argv)


if __name__ == "__main__":
    unittest.main()


class CiPostprocess(unittest.TestCase):
    """tools/ci_postprocess.py, the post-processing step of the GitHub workflow."""

    def run_on(self, example):
        import subprocess
        d = tempfile.mkdtemp()
        try:
            quiet(synth.make, os.path.join(EXAMPLES, example), os.path.join(d, "foam"),
                  times=(0.0, 5e-6, 1e-5), x0=0.01, speed=1900.0)
            shutil.copy(os.path.join(EXAMPLES, example, "case.py"), d)
            summary = os.path.join(d, "gh_summary.md")
            env = dict(os.environ, GITHUB_STEP_SUMMARY=summary)
            r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "ci_postprocess.py"), d],
                               capture_output=True, text=True, env=env)
            post_dir = os.path.join(d, "foam", "post")
            files = sorted(os.listdir(post_dir)) if os.path.isdir(post_dir) else []
            md = open(os.path.join(post_dir, "SUMMARY.md")).read() if "SUMMARY.md" in files else ""
            gh = open(summary).read() if os.path.isfile(summary) else ""
            return r, files, md, gh
        finally:
            shutil.rmtree(d)

    def test_one_dimensional_reacting_case(self):
        r, files, md, gh = self.run_on("tube1d")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        for f in ("post_info.txt", "history.csv", "p.gif", "T.gif", "rho.gif", "Umag.gif", "front.csv", "profile.csv",
                  "integrals.csv", "SUMMARY.md"):
            self.assertIn(f, files)
        self.assertIn("reacting: front compared with D_CJ", md)
        self.assertEqual(md.strip(), gh.strip())               # the same text goes to $GITHUB_STEP_SUMMARY
        self.assertNotIn("FAILED", md)

    def test_two_dimensional_non_reacting_case(self):
        r, files, md, gh = self.run_on("ramp2d")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("non-reacting", md)
        for f in ("p.gif", "Mach.gif", "magGradrho.gif", "cells_last.csv"):
            self.assertIn(f, files)

    def test_core_failure_gives_exit_code_1(self):
        import subprocess
        d = tempfile.mkdtemp()
        try:
            shutil.copytree(os.path.join(EXAMPLES, "tube1d"), os.path.join(d, "c"))
            quiet(synth.make, os.path.join(EXAMPLES, "tube1d"), os.path.join(d, "c", "foam"), times=(0.0, 5e-6, 1e-5))
            for t in os.listdir(os.path.join(d, "c", "foam")):          # no results: remove the time directories
                if t[0].isdigit():
                    shutil.rmtree(os.path.join(d, "c", "foam", t))
            r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "ci_postprocess.py"), os.path.join(d, "c")],
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 1)
            self.assertIn("FAILED", open(os.path.join(d, "c", "foam", "post", "SUMMARY.md")).read())
        finally:
            shutil.rmtree(d)



class PropulsionFormulas(unittest.TestCase):
    """nativefoam.propulsion: ideal nozzle (reference numbers of the NASA rocket-thrust summary), real-gas expansion, geometry, rocket equation, O/F."""

    def test_ideal_nozzle_reproduces_the_reference_case(self):
        # rocket_numerical.py: pt 7 MPa, Tt 3300 K, p0 101325 Pa, A* 0.05 m2, Ae 0.1 m2, gamma 1.3, R 375
        r = PR.ideal_nozzle(7e6, 3300.0, 101325.0, 1.3, 375.0, eps=2.0)
        self.assertAlmostEqual(r["mdot"] * 0.05, 209.94, places=2)
        self.assertAlmostEqual(r["Me"], 2.13, places=2)
        self.assertAlmostEqual(r["Te"], 1967.37, delta=0.05)
        self.assertAlmostEqual(r["pe"], 744242.95, delta=2.0)
        self.assertAlmostEqual(r["Ve"], 2081.11, delta=0.05)
        self.assertAlmostEqual(r["F"] * 0.05, 501197.60, delta=1.0)
        self.assertAlmostEqual(r["CF"] * 7e6, r["F"], delta=1e-6 * r["F"])               # F = CF pt A*
        self.assertAlmostEqual(r["Isp"], r["F"] / (r["mdot"] * PR.G0), places=9)
        self.assertGreater(r["Isp_vac"], r["Isp"])

    def test_area_mach_pressure_relations_invert(self):
        g = 1.25
        for eps in (1.5, 4.0, 25.0, 100.0):
            M = PR.mach_from_area_ratio(eps, g)
            self.assertGreater(M, 1.0)
            self.assertAlmostEqual(PR.area_ratio(M, g), eps, delta=1e-9 * eps)
            self.assertAlmostEqual(PR.mach_from_pressure_ratio(PR.pressure_ratio(M, g), g), M, places=9)
        Ms = PR.mach_from_area_ratio(2.0, g, supersonic=False)
        self.assertLess(Ms, 1.0)
        self.assertAlmostEqual(PR.area_ratio(Ms, g), 2.0, delta=1e-9)
        self.assertEqual(PR.mach_from_area_ratio(1.0, g), 1.0)
        with self.assertRaises(NativeFoamError):
            PR.mach_from_area_ratio(0.5, g)

    def test_optimum_expansion_matches_ambient_pressure(self):
        eps = PR.optimum_area_ratio(7e6, 101325.0, 1.3)
        r = PR.ideal_nozzle(7e6, 3300.0, 101325.0, 1.3, 375.0, eps=eps)
        self.assertAlmostEqual(r["pe"], 101325.0, delta=1.0)
        # that is the maximum of the thrust over the area ratio
        lo = PR.ideal_nozzle(7e6, 3300.0, 101325.0, 1.3, 375.0, eps=eps * 0.8)["CF"]
        hi = PR.ideal_nozzle(7e6, 3300.0, 101325.0, 1.3, 375.0, eps=eps * 1.25)["CF"]
        self.assertGreater(r["CF"], lo)
        self.assertGreater(r["CF"], hi)
        r2 = PR.ideal_nozzle(7e6, 3300.0, 101325.0, 1.3, 375.0, pe=101325.0)
        self.assertAlmostEqual(r2["eps"], eps, delta=1e-9 * eps)

    def test_characteristic_velocity(self):
        # c* = pt A* / mdot for the choked flow
        g, R, Tt = 1.2, 400.0, 3000.0
        r = PR.ideal_nozzle(5e6, Tt, 0.0, g, R, eps=10.0)
        self.assertAlmostEqual(r["cstar"], 5e6 / r["mdot"], delta=1e-6)
        self.assertAlmostEqual(r["Isp"], r["Isp_vac"], places=9)                  # vacuum: the same number

    def test_entropy_differential(self):
        mech = M.load("NH3-33").subset(H2)
        th = TH.Thermo(mech)
        Y = th.dict_to_Y({"H2": 2, "O2": 1, "N2": 3.76})
        X = th.Y_to_X(Y)
        T, p = 1500.0, 2e5
        dT, dp = 1.0, 100.0
        ds = PR.entropy(th, T + dT, p + dp, X) - PR.entropy(th, T, p, X)
        self.assertAlmostEqual(ds, th.cp(T, Y) * dT / T - th.R_mix(Y) * dp / p, delta=2e-3 * abs(th.cp(T, Y) * dT / T))

    def test_real_gas_nozzle_h2_o2(self):
        mech = M.load("NH3-33").subset(H2)
        th = TH.Thermo(mech)
        eq = EQ.Equilibrium(th)
        Y = th.dict_to_Y({"H2": 1 / 2.016, "O2": 6 / 31.998})                      # O/F = 6 by mass
        res = {}
        for mode in (True, False):
            ch = PR.Chamber(th, eq, Y, 300.0, 7e6, equilibrium=mode)
            res[mode] = PR.real_nozzle(ch, 101325.0, eps=10.0)
            r = res[mode]
            self.assertAlmostEqual(ch.Tc, 3598.0, delta=40.0)                      # adiabatic flame temperature at 70 bar
            self.assertAlmostEqual(r["eps"], 10.0, delta=1e-6)
            self.assertAlmostEqual(r["F"], r["mdot"] * r["Ve"] + (r["pe"] - 101325.0) * 10.0, delta=1e-6 * r["F"])
            e = r["exit"]                                                            # isentropic: same entropy as the chamber
            self.assertAlmostEqual(PR.entropy(th, e["T"], e["p"], e["X"]), ch.sc, delta=1e-6 * abs(ch.sc))
            self.assertAlmostEqual(r["throat"]["V"] ** 2 / 2.0, ch.state.h - r["throat"]["h"], delta=1e-6 * ch.state.h)
        self.assertGreater(res[True]["Isp"], res[False]["Isp"])                    # shifting equilibrium recovers recombination heat
        self.assertGreater(res[True]["cstar"], res[False]["cstar"])
        self.assertAlmostEqual(res[True]["cstar"], 2363.0, delta=60.0)             # H2/O2 at O/F 6, 70 bar: c* about 2.36 km/s
        self.assertGreater(res[True]["Isp_vac"], 400.0)
        with self.assertRaises(NativeFoamError):
            PR.real_nozzle(PR.Chamber(th, eq, Y, 300.0, 7e6, equilibrium=False), 101325.0, eps=1e6)

    def test_nozzle_geometry(self):
        self.assertAlmostEqual(PR.divergence_efficiency(15.0), 0.98296, places=5)
        self.assertEqual(PR.divergence_efficiency(0.0), 1.0)
        for lam in (0.99, 0.98, 0.95):
            self.assertAlmostEqual(PR.divergence_efficiency(PR.angle_for_efficiency(lam)), lam, places=12)
        with self.assertRaises(NativeFoamError):
            PR.angle_for_efficiency(0.3)
        Rt, Re = 0.05, 0.2
        L = PR.conical_length(Rt, Re, 15.0)
        self.assertAlmostEqual(L, 0.15 / math.tan(math.radians(15.0)), places=12)
        self.assertAlmostEqual(PR.bell_length(Rt, Re), 0.8 * L, places=12)
        self.assertAlmostEqual(PR.diameter(math.pi * 0.25 ** 2), 0.5, places=12)
        # truncated-cone volume against numerical integration
        Rc, beta = 0.1, 30.0
        Lc = PR.convergent_length(Rc, Rt, beta)
        n, v = 20000, 0.0
        for i in range(n):
            x = (i + 0.5) / n * Lc
            v += math.pi * (Rc - (Rc - Rt) * x / Lc) ** 2 * Lc / n
        self.assertAlmostEqual(PR.convergent_volume(Rc, Rt, beta), v, delta=1e-6 * v)
        At, Ac = math.pi * Rt ** 2, math.pi * Rc ** 2
        Lcyl, Vc = PR.chamber_length(1.0, At, Ac, Rc, Rt, beta)
        self.assertAlmostEqual(Vc, 1.0 * At, places=12)
        self.assertAlmostEqual(Lcyl * Ac + PR.convergent_volume(Rc, Rt, beta), Vc, places=12)
        with self.assertRaises(NativeFoamError):
            PR.chamber_length(0.01, At, Ac, Rc, Rt, beta)

    def test_rocket_equation(self):
        mr = PR.mass_ratio(9500.0, 300.0)
        self.assertAlmostEqual(PR.delta_v(300.0, 1000.0 * mr, 1000.0), 9500.0, places=6)
        self.assertAlmostEqual(PR.final_mass(1000.0 * mr, 9500.0, 300.0), 1000.0, places=9)
        # g0 = 9.81 is also common
        self.assertAlmostEqual(1000.0 * PR.mass_ratio(9500.0, 300.0, g0=9.81), 1000.0 * math.exp(9500.0 / 2943.0), places=6)
        self.assertLess(PR.payload_fraction(9500.0, 300.0, 0.1), 0.0)               # single stage cannot reach LEO with 10 % structure
        self.assertAlmostEqual(PR.payload_fraction(3000.0, 300.0, 0.1), math.exp(-3000.0 / (300.0 * PR.G0)) * 1.1 - 0.1, places=12)

    def test_stoichiometric_oxidiser_fuel_ratio(self):
        r = PR.stoichiometric_of("C3H8")
        self.assertAlmostEqual(r["a"], 5.0)
        self.assertAlmostEqual(r["OF_O2"], 3.628, delta=0.005)                       # 3.64 with rounded atomic masses
        self.assertAlmostEqual(PR.stoichiometric_of("H2")["OF_O2"], 7.937, delta=0.002)
        self.assertAlmostEqual(PR.stoichiometric_of("CH4")["OF_O2"], 3.989, delta=0.005)
        self.assertAlmostEqual(PR.stoichiometric_of("CH3OH")["OF_O2"], 1.498, delta=0.003)
        self.assertAlmostEqual(PR.stoichiometric_of("C2H5OH")["OF_O2"], 2.084, delta=0.003)
        self.assertAlmostEqual(PR.stoichiometric_of("C8H18")["OF_O2"], 3.502, delta=0.005)
        self.assertAlmostEqual(PR.stoichiometric_of("CH4")["AF_air"], 17.12, delta=0.02)
        self.assertAlmostEqual(PR.stoichiometric_of("C3H8", "O2", 0.8)["OF"], 3.628 / 0.8, delta=0.01)
        self.assertAlmostEqual(PR.stoichiometric_of("CH1.95")["OF_O2"], 3.40, delta=0.02)    # RP-1 like
        self.assertEqual(PR.parse_formula("C2H5OH"), {"C": 2.0, "H": 6.0, "O": 1.0})
        for bad in ("", "C3H8x", "Xx2", "co2"):
            with self.assertRaises(NativeFoamError):
                PR.parse_formula(bad)
        with self.assertRaises(NativeFoamError):
            PR.stoichiometric_of("CO2")                                              # no oxygen needed

    def test_pde_cycle_bookkeeping(self):
        c = PR.pde_cycle(0.85, 0.05, 0.5, 0.8, 1980.0, fill_velocity=50.0, blowdown_time=2e-3)
        self.assertAlmostEqual(c["volume"], math.pi / 4 * 0.05 ** 2 * 0.5, places=12)
        self.assertAlmostEqual(c["mass"], 0.85 * c["volume"] * 0.8, places=12)
        self.assertAlmostEqual(c["t_det"], 0.5 * 0.8 / 1980.0, places=12)
        self.assertAlmostEqual(c["t_fill"], 0.01, places=12)
        self.assertAlmostEqual(c["period"], c["t_det"] + 2e-3 + 0.01, places=12)
        self.assertAlmostEqual(c["frequency"], 1.0 / c["period"], places=9)
        self.assertNotIn("frequency", PR.pde_cycle(0.85, 0.05, 0.5, 1.0, 1980.0, fill_velocity=50.0))


class PdeImpulseModel(unittest.TestCase):
    """nativefoam.pde_model against the closed forms and the tables of the published model (Wintenberger et al. 2003, erratum 2004)."""

    def test_one_gamma_example_of_the_paper(self):
        g, M_ = 1.2, 5.6                                  # q / R T1 = 40 gamma 1.2: M_CJ = 5.6, P_CJ / P1 = 17.5
        U = M_
        P2 = (1.0 + g * M_ * M_) / (g + 1.0)
        self.assertAlmostEqual(P2, 17.5, delta=0.1)
        c2 = U * (1.0 + g * M_ * M_) / ((g + 1.0) * M_ * M_)
        P3, c3 = PM.frozen_plateau(g, c2, U, P2)
        a = PM.alpha_parameter(g, c2, c3, U)
        self.assertAlmostEqual(a, 1.10, delta=0.02)                              # "alpha ~ 1.1"
        self.assertTrue(0.324 <= P3 / P2 <= 0.40)                                # 0.324 ... 0.375 quoted for real mixtures
        self.assertAlmostEqual(PM.alpha_one_gamma(g, M_), a, places=12)
        iv = (P3 - 1.0) * (1.0 / U + (a + PM.BETA) / c3) * U                    # I/V * U_CJ / P1
        self.assertAlmostEqual(iv, 22.6, delta=0.05 * 22.6)                      # numerical simulation of the paper: 22.6
        self.assertAlmostEqual(PM.k_factor(U, c3, a), 4.16, delta=0.05)

    def test_frozen_plateau_is_the_taylor_wave_relation(self):
        g, c2, U, P2 = 1.17, 1100.0, 1975.0, 15.6e5
        P3, c3 = PM.frozen_plateau(g, c2, U, P2)
        self.assertAlmostEqual(c3, 0.5 * ((g + 1.0) * c2 - (g - 1.0) * U), places=9)                # Eq. 12
        bracket = 1.0 - (g - 1.0) / (g + 1.0) * (1.0 - U / c3)                                      # Eq. 29
        self.assertAlmostEqual(P3 / P2, bracket ** (-2.0 * g / (g - 1.0)), places=12)
        self.assertLess(P3, P2)

    def test_alpha_is_about_1_1_for_detonations(self):
        for g in (1.12, 1.17, 1.25):
            for M_ in (4.5, 6.0, 8.0):
                self.assertTrue(1.0 < PM.alpha_one_gamma(g, M_) < 1.2, (g, M_))

    def test_impulse_scales_with_volume_and_effective_energy(self):
        i1 = PM.impulse(0.002, 0.5, 1e5, 6e5, 1975.0, 1030.0, 1.1)
        self.assertAlmostEqual(PM.impulse(0.002, 1.0, 1e5, 6e5, 1975.0, 1030.0, 1.1), 2.0 * i1, places=9)
        self.assertAlmostEqual(PM.impulse(0.004, 0.5, 1e5, 6e5, 1975.0, 1030.0, 1.1), 2.0 * i1, places=9)
        self.assertEqual(PM.impulse(0.002, 0.5, 6e5, 6e5, 1975.0, 1030.0, 1.1), 0.0)
        # Eq. 45 and Isp ~ 0.058 sqrt(q) of the erratum (stoichiometric H2-air: q 4.17 MJ/kg -> about 118 s)
        self.assertAlmostEqual(PM.isp_from_energy(4.17e6), 118.4, delta=0.5)
        q = PM.effective_energy(1.2, 287.0, 300.0, 5.0)
        self.assertAlmostEqual(q, 1.2 * 287.0 * 300.0 / (2.0 * (1.44 - 1.0)) * (5.0 - 0.2) ** 2, places=6)

    def test_cycle_and_length_trade(self):
        U, uf, td = 1975.0, 50.0, 0.005
        self.assertAlmostEqual(PM.cycle_time(0.5, U, uf, td, 10.0), 10 * 0.5 / U + 0.5 / uf + td, places=12)
        self.assertAlmostEqual(PM.cycle_time(0.5, U, None, 0.0, 10.0), 10 * 0.5 / U, places=12)
        k = 10.0 / U + 1.0 / uf
        for frac in (0.5, 0.9, 0.99):
            L = PM.length_for_thrust_fraction(frac, U, uf, td)
            self.assertAlmostEqual(L / (k * L + td) / (1.0 / k), frac, places=12)              # T/T_inf as a function of L
        with self.assertRaises(NativeFoamError):
            PM.length_for_thrust_fraction(1.0, U, uf, td)

    def _impulse_of(self, mech_name, species, comp, step=0.98):
        mech = M.load(mech_name)
        if species:
            mech = mech.subset(species)
        th = TH.Thermo(mech)
        eq = EQ.Equilibrium(th)
        Y = th.dict_to_Y(comp)
        cj, vn = DT.chapman_jouguet(th, eq, Y, 300.0, 101325.0)
        pl = PM.ProductIsentrope(th, eq, Y, cj).plateau(cj.D - cj.w, step)
        a = PM.alpha_parameter(pl["gamma_e"], cj.w, pl["c3"], cj.D)
        isp = PM.impulse(1.0, 1.0, 101325.0, pl["p3"], cj.D, pl["c3"], a) / (th.rho(300.0, 101325.0, Y) * PM.G0)
        return cj, pl, isp

    def test_equilibrium_isentrope_reproduces_the_erratum_table(self):
        # erratum Table 2, 1 bar and 300 K: U_CJ [m/s], gamma_e, mixture-based Isp [s]
        for name, species, comp, U, g, isp_ref in (
                ("H2-O2", H2, {"H2": 2, "O2": 1}, 2840.0, 1.129, 189.0),
                ("H2-air", H2, {"H2": 2, "O2": 1, "N2": 3.76}, 1971.0, 1.163, 124.0)):
            cj, pl, isp = self._impulse_of("NH3-33", species, comp)
            self.assertAlmostEqual(cj.D, U, delta=0.01 * U, msg=name)
            self.assertAlmostEqual(pl["gamma_e"], g, delta=0.006, msg=name)
            self.assertAlmostEqual(isp, isp_ref, delta=0.025 * isp_ref, msg=name)

    def test_equilibrium_isentrope_hydrocarbons_with_gri30(self):
        for name, comp, U, g, isp_ref in (("C2H4-air", {"C2H4": 1, "O2": 3, "N2": 11.28}, 1825.0, 1.161, 118.0),
                                          ("C3H8-air", {"C3H8": 1, "O2": 5, "N2": 18.8}, 1801.0, 1.166, 116.0)):
            cj, pl, isp = self._impulse_of("GRI30", None, comp)
            self.assertAlmostEqual(cj.D, U, delta=0.01 * U, msg=name)
            self.assertAlmostEqual(pl["gamma_e"], g, delta=0.006, msg=name)
            self.assertAlmostEqual(isp, isp_ref, delta=0.025 * isp_ref, msg=name)

    def test_plateau_is_converged_in_the_pressure_step(self):
        _, a, i1 = self._impulse_of("NH3-33", H2, {"H2": 2, "O2": 1, "N2": 3.76}, 0.97)
        _, b, i2 = self._impulse_of("NH3-33", H2, {"H2": 2, "O2": 1, "N2": 3.76}, 0.99)
        self.assertAlmostEqual(a["p3"], b["p3"], delta=2e-3 * b["p3"])
        self.assertAlmostEqual(i1, i2, delta=3e-3 * i2)
        # the equilibrium plateau is close to the constant-gamma analytic one
        cj, pl, _ = self._impulse_of("NH3-33", H2, {"H2": 2, "O2": 1, "N2": 3.76})
        p3f, c3f = PM.frozen_plateau(pl["gamma_e"], cj.w, cj.D, cj.p)
        self.assertAlmostEqual(p3f, pl["p3"], delta=0.02 * pl["p3"])
        self.assertAlmostEqual(c3f, pl["c3"], delta=0.01 * pl["c3"])


class PdeDesignSearch(unittest.TestCase):
    """nativefoam.pde_model: trial-and-error and exact search over the tube size."""
    IV, U, UF, TD = 1041.2, 1977.6, 50.0, 0.005

    def test_tube_performance_is_consistent(self):
        t = PM.tube_performance(self.IV, 0.1, 0.5, self.U, self.UF, self.TD)
        self.assertAlmostEqual(t["V"], math.pi / 4 * 0.1 ** 2 * 0.5, places=12)
        self.assertAlmostEqual(t["I"], self.IV * t["V"], places=9)
        self.assertAlmostEqual(t["tau"], PM.cycle_time(0.5, self.U, self.UF, self.TD), places=12)
        self.assertAlmostEqual(t["T"], t["I"] / t["tau"], places=9)
        self.assertAlmostEqual(t["f"], 1.0 / t["tau"], places=12)

    def test_exact_smallest_tube_reaches_the_target_and_beats_the_grid(self):
        drng, lrng = (0.0785, 0.4), (0.042, 4.0)
        ex = PM.smallest_tube_for_thrust(self.IV, 100.0, self.U, self.UF, drng, lrng, self.TD)
        self.assertAlmostEqual(ex["T"], 100.0, delta=1e-9)
        self.assertAlmostEqual(ex["L"], 0.042, places=12)                         # shortest admissible length
        self.assertTrue(drng[0] <= ex["D"] <= drng[1])
        grid, feas, best = PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="volume", target=100.0, n=40)
        self.assertTrue(all(g["T"] >= 100.0 for g in feas))
        self.assertGreaterEqual(best["V"], ex["V"] * (1 - 1e-9))                  # the exact optimum is never worse than a grid point
        self.assertAlmostEqual(best["V"], ex["V"], delta=0.1 * ex["V"])             # and the grid is close to it

    def test_exact_search_lengthens_the_tube_when_the_diameter_is_limited(self):
        drng, lrng = (0.05, 0.08), (0.042, 4.0)
        ex = PM.smallest_tube_for_thrust(self.IV, 100.0, self.U, self.UF, drng, lrng, self.TD)
        self.assertIsNotNone(ex)
        self.assertGreater(ex["L"], 0.042)
        self.assertAlmostEqual(ex["D"], 0.08, delta=1e-6)                         # the diameter limit is active
        self.assertAlmostEqual(ex["T"], 100.0, delta=1e-6)
        self.assertIsNone(PM.smallest_tube_for_thrust(self.IV, 1e6, self.U, self.UF, drng, lrng, self.TD))

    def test_objectives_and_constraints(self):
        drng, lrng = (0.08, 0.4), (0.04, 4.0)
        g, f, best = PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="thrust", n=12)
        self.assertAlmostEqual(best["D"], 0.4, places=9)                          # thrust grows with D and L: the corner
        self.assertAlmostEqual(best["L"], 4.0, places=9)
        g, f, best = PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="thrust-per-volume", n=12)
        self.assertAlmostEqual(best["L"], 0.04, places=9)                         # T/V = I_V / tau falls with L
        g, f, best = PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="volume", target=100.0, n=30, min_ld=3.0)
        self.assertTrue(all(x["L"] >= 3.0 * x["D"] - 1e-12 for x in g))
        self.assertTrue(best["L"] >= 3.0 * best["D"] - 1e-12)
        self.assertIsNone(PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="volume", target=1e7, n=8)[2])
        with self.assertRaises(NativeFoamError):
            PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="volume")
        with self.assertRaises(NativeFoamError):
            PM.search_designs(self.IV, self.U, self.UF, drng, lrng, self.TD, objective="weight")


class PdeModelCli(unittest.TestCase):
    PDE = os.path.join(EXAMPLES, "pde_h2_air")

    def test_model_output_for_h2_air(self):
        rc, out = quiet(calc.main, ["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--model", "--fuel", "H2",
                                    "--fill-velocity", "50", "--dead-time", "0.005"])
        self.assertEqual(rc, 0)
        self.assertIn("single-cycle impulse model (Wintenberger", out)
        self.assertIn("gamma_e = 1.1671", out)
        self.assertIn("mixture-based Isp = I / (rho1 V g) = 125.0 s", out)
        self.assertIn("fuel-based Isp (H2, mass fraction 0.02852) = 4382 s", out)
        self.assertIn("the model applies", out)
        self.assertIn("f = 57.05 Hz", out)
        self.assertIn("length for 90 % of that limit: L = 1.796 m", out)
        self.assertIn("no diameter or length maximises them", out)

    def test_model_flags_a_reflected_shock_for_stoichiometric_h2_o2(self):
        rc, out = quiet(calc.main, ["pde", "--mechanism", "NH3-33", "--species", ",".join(H2), "--composition", "H2:2,O2:1",
                                    "--diameter", "0.1", "--length", "1", "--model"])
        self.assertEqual(rc, 0)
        self.assertIn("mixture-based Isp = I / (rho1 V g) = 190.4 s", out)
        self.assertIn("WARNING: the CJ state lies below the shock adiabat", out)

    def test_frozen_isentrope_and_given_frequency(self):
        rc, out = quiet(calc.main, ["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--model", "--isentrope", "frozen",
                                    "--frequency", "20"])
        self.assertEqual(rc, 0)
        self.assertIn("constant gamma = 1.1671", out)
        self.assertIn("mixture-based Isp = I / (rho1 V g) = 125.8 s", out)
        self.assertIn("thrust at the given frequency 20 Hz: T = I f = 20.578 N", out)

    def test_optimize_output(self):
        rc, out = quiet(calc.main, ["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--optimize", "--fill-velocity", "50",
                                    "--dead-time", "0.005", "--target-thrust", "100"])
        self.assertEqual(rc, 0)
        self.assertIn("design search: impulse per volume I_V = 1041.2 N s/m3", out)
        self.assertIn("smallest tube that reaches 100 N (exact", out)
        self.assertIn("D = 0.13242 m, L = 0.04225 m", out)
        self.assertIn("note: L / D < 1", out)
        self.assertIn("thrust T [N] of a few tubes of the grid", out)
        self.assertIn("baseline tube of the command (D 0.05 m, L 0.5 m): T = 58.318 N", out)
        rc, out = quiet(calc.main, ["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--optimize", "--fill-velocity", "50",
                                    "--dead-time", "0.005", "--target-thrust", "100", "--min-ld", "3", "--grid", "80"])
        self.assertIn("with --min-ld the exact solution is not given", out)
        self.assertIn("D = 0.078464 m, L = 0.24284 m (L/D = 3.09)", out)

    def test_optimize_errors(self):
        for extra in ([], ["--fill-velocity", "50", "--objective", "volume"],
                      ["--fill-velocity", "50", "--d-range", "0.2,0.1", "--target-thrust", "10"]):
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                rc = calc.main(["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--optimize"] + extra)
            self.assertEqual(rc, 2, extra)

    def test_model_needs_a_full_tube(self):
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(calc.main(["pde", self.PDE, "--diameter", "0.05", "--length", "0.5", "--model", "--fill", "0.5"]), 2)


class PropulsionCli(unittest.TestCase):
    def test_nozzle_ideal_gas_reference_case(self):
        rc, out = quiet(calc.main, ["nozzle", "--pc", "7e6", "--Tt", "3300", "--gamma", "1.3", "--R", "375", "--eps", "2",
                                    "--At", "0.05"])
        self.assertEqual(rc, 0)
        self.assertIn("mass flow 209.94 kg/s", out)
        self.assertIn("thrust 5.012e+05 N", out)
        self.assertIn("under-expanded", out)
        self.assertIn("divergence efficiency 0.9830", out)
        self.assertIn("half angle sweep", out)

    def test_nozzle_angle_constraints(self):
        rc, out = quiet(calc.main, ["nozzle", "--pc", "7e6", "--Tt", "3300", "--gamma", "1.3", "--R", "375", "--eps", "30",
                                    "--p0", "101325", "--thrust", "1e5", "--lambda-min", "0.98", "--max-length", "0.5",
                                    "--ambient", "101325,20000", "--lstar", "1.0"])
        self.assertEqual(rc, 0)
        self.assertIn("lambda >= 0.98 needs a half angle <= 16.26 deg", out)
        self.assertIn("a length limit of 0.5 m needs a half angle >=", out)
        self.assertIn("optimum Ae/A* for an ambient pressure of 101325 Pa", out)
        self.assertIn("WARNING: p_e / p_0 < 0.4", out)
        self.assertIn("L* = 1 m", out)

    def test_nozzle_real_gas_frozen_and_equilibrium(self):
        base = ["nozzle", "--mechanism", "NH3-33", "--species", ",".join(H2), "--composition", "H2:0.49603,O2:0.18751",
                "--pc", "7e6", "--eps", "10"]
        rc, fro = quiet(calc.main, base + ["--expansion", "frozen"])
        self.assertEqual(rc, 0)
        rc, eqm = quiet(calc.main, base + ["--expansion", "equilibrium"])
        rc2, idl = quiet(calc.main, base + ["--expansion", "ideal"])
        self.assertEqual((rc, rc2), (0, 0))
        self.assertIn("frozen-flow nozzle", fro)
        self.assertIn("equilibrium-flow nozzle", eqm)
        self.assertIn("ideal-gas nozzle", idl)

        def isp(t):
            return float(t.split("Isp = ")[1].split(" s")[0])
        self.assertGreater(isp(eqm), isp(fro))
        self.assertAlmostEqual(isp(idl), isp(fro), delta=0.1 * isp(fro))              # three models, same order of magnitude

    def test_nozzle_errors(self):
        for argv in (["nozzle"], ["nozzle", "--pc", "7e6"], ["nozzle", "--pc", "7e6", "--Tt", "3000", "--gamma", "1.2", "--R", "400"],
                     ["nozzle", "--pc", "7e6", "--Tt", "3000", "--gamma", "1.2", "--R", "400", "--eps", "5", "--pe", "1e5"],
                     ["nozzle", "--pc", "7e6", "--Tt", "3000", "--gamma", "1.2", "--R", "400", "--optimum", "--p0", "0"],
                     ["nozzle", "--pc", "7e6", "--Tt", "3000", "--gamma", "1.2", "--R", "400", "--eps", "0.5"]):
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf), contextlib.redirect_stdout(io.StringIO()):
                rc = calc.main(argv)
            self.assertEqual(rc, 2, argv)

    def test_rocket_and_oxfuel_cli(self):
        rc, out = quiet(calc.main, ["rocket", "--isp", "300", "--dv", "3000", "--m0", "10000", "--structure-fraction", "0.1",
                                    "--thrust", "250000"])
        self.assertEqual(rc, 0)
        self.assertIn("mass ratio m0 / mf = 2.7724", out)
        self.assertIn("burn time", out)
        self.assertIn("payload fraction", out)
        rc, out = quiet(calc.main, ["rocket", "--isp", "300", "--m0", "5000", "--mf", "1000"])
        self.assertIn("dv = 4734.96 m/s", out)
        rc, out = quiet(calc.main, ["oxfuel"])
        self.assertIn("propane (LPG)", out)
        self.assertIn("3.628", out)
        rc, out = quiet(calc.main, ["oxfuel", "CH3OH", "--oxidizer", "air", "--phi", "0.5"])
        self.assertIn("12.858", out)                                                   # 6.429 / 0.5
        for argv in (["rocket"], ["rocket", "--isp", "300"], ["oxfuel", "C3H8", "--oxidizer", "N2O"], ["oxfuel", "Zz9"]):
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(calc.main(argv), 2, argv)

    def test_pde_cli(self):
        rc, out = quiet(calc.main, ["pde", os.path.join(EXAMPLES, "pde_h2_air"), "--diameter", "0.05", "--length", "0.075",
                                    "--fill-velocity", "50", "--blowdown", "3e-4", "--impulse", "0.5", "--fuel", "H2"])
        self.assertEqual(rc, 0)
        self.assertIn("charge: mass 0.0001251 kg", out)
        self.assertIn("D_CJ = 1977.6 m/s", out)
        self.assertIn("NOT satisfied", out)
        self.assertIn("up to 544.1 Hz", out)
        self.assertIn("Isp (whole charge) = 407.6 s", out)
        self.assertIn("rectangular channel", out)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(calc.main(["pde", os.path.join(EXAMPLES, "pde_h2_air")]), 2)


class ThrustPost(unittest.TestCase):
    """post thrust: pressure forces on wall patches, integrated over time, checked against area x pressure."""

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp()
        cls.d = os.path.join(cls.root, "pde")
        with contextlib.redirect_stdout(io.StringIO()):
            cli.run([os.path.join(EXAMPLES, "pde_h2_air"), "-o", cls.d, "--force"])
        with open(os.path.join(cls.d, "0", "p")) as f:
            base = f.read()
        n = foamio.Case(cls.d).n_cells
        for t, val in ((1e-4, 201325.0), (2e-4, 301325.0), (3e-4, 101325.0)):
            os.makedirs(os.path.join(cls.d, "%g" % t))
            head = base[:base.index("internalField")]
            with open(os.path.join(cls.d, "%g" % t, "p"), "w") as f:
                f.write(head + "internalField   uniform %g;\n" % val)
        cls.case = foamio.Case(cls.d)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root)

    def head_area(self):
        a = post._patch_forces(self.case, ["head"])["head"]
        return a, sum(math.sqrt(S[0] ** 2 + S[1] ** 2 + S[2] ** 2) for _, S in a)

    def test_head_force_is_overpressure_times_area(self):
        faces, area = self.head_area()
        self.assertAlmostEqual(area, 0.025 * (self.case.bbox()[2][1] - self.case.bbox()[2][0]), delta=1e-9)
        out = os.path.join(self.root, "h.csv")
        rc, text = quiet(post.main, ["thrust", self.d, "--patches", "head", "--csv", out])
        self.assertEqual(rc, 0)
        with open(out) as f:
            rows = [l.split(",") for l in f.read().strip().split("\n")[1:]]
        thr = [float(r[1]) for r in rows]
        self.assertAlmostEqual(thr[0], (3e6 - 101325.0) * area, delta=1e-6 * 3e6 * area)     # t = 0: the 3 MPa ignition slab touches the head
        # time 1e-4: dp = 1e5 on the head: thrust = dp * area in the exhaust (+x) opposite direction -> positive
        self.assertAlmostEqual(thr[1], 1e5 * area, delta=1e-6 * 1e5 * area)
        self.assertAlmostEqual(thr[2], 2e5 * area, delta=1e-6 * 2e5 * area)
        self.assertAlmostEqual(thr[3], 0.0, places=6)
        # impulse by the trapezoid rule
        imp = 0.5 * (thr[0] + thr[1]) * 1e-4 + 0.5 * (thr[1] + thr[2]) * 1e-4 + 0.5 * (thr[2] + thr[3]) * 1e-4
        self.assertAlmostEqual(float(rows[-1][-1]), imp, delta=1e-9 * abs(imp) + 1e-12)
        self.assertIn("peak thrust", text)

    def test_converging_wall_pushes_the_other_way_and_scale(self):
        rc, text = quiet(post.main, ["thrust", self.d, "--patches", "head,convWall,bellWall,chamberWall", "--tmin", "1e-4", "--tmax", "1e-4"])
        self.assertEqual(rc, 0)
        faces = post._patch_forces(self.case, ["head", "convWall", "bellWall", "chamberWall"])
        fx = dict((n, sum(S[0] for _, S in f)) for n, f in faces.items())
        self.assertLess(fx["head"], 0.0)                                         # outward normal of the head points to -x
        self.assertGreater(fx["convWall"], 0.0)                                  # the converging wall faces the exhaust
        self.assertLess(fx["bellWall"], 0.0)                                     # the flared wall faces the head
        self.assertAlmostEqual(fx["chamberWall"], 0.0, delta=1e-12)              # a straight wall carries no axial force
        total = -1e5 * sum(fx[n] for n in ("head", "convWall", "bellWall", "chamberWall"))
        self.assertIn("%.6g" % total, text)
        rc, text2 = quiet(post.main, ["thrust", self.d, "--patches", "head,convWall,bellWall", "--tmin", "1e-4", "--tmax", "1e-4",
                                      "--scale", "2", "--reverse"])
        self.assertIn("exhaust direction -x", text2)
        self.assertIn("%.6g" % (-2.0 * total), text2)                            # reversed exhaust direction flips the sign, scale doubles it

    def test_specific_impulse_from_the_charge(self):
        rc, text = quiet(post.main, ["thrust", self.d, "--patches", "head", "--charge-mass", "0.001"])
        self.assertIn("Isp = I / (m g0)", text)
        self.assertIn("specific impulse (whole charge)", text)
        rc, text = quiet(post.main, ["thrust", self.d, "--patches", "head", "--fuel", "H2", "--tmin", "0", "--tmax", "3e-4"])
        self.assertIn("charge in the mesh at t = 0", text)
        self.assertIn("specific impulse (fuel only)", text)
        # mass of the charge = density x volume of the mesh
        th = self.case.thermo
        Ys = self.case.mass_fractions("0")
        p0f, T0f, vol = self.case.get("p", "0"), self.case.get("T", "0"), self.case.volumes
        m = sum(p0f[i] * th.mean_W(Ys[i]) / (8314.462618 * T0f[i]) * vol[i] for i in range(self.case.n_cells))
        self.assertAlmostEqual(float(text.split("charge in the mesh at t = 0: ")[1].split(" kg")[0]), m, delta=2e-3 * m)

    def test_errors(self):
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(post.main(["thrust", self.d, "--patches", "nosuchpatch"]), 2)

    def test_ci_step_finds_the_thrust_patches(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("ci_postprocess", os.path.join(ROOT, "tools", "ci_postprocess.py"))
        ci = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ci)
        names = ci.boundary_patches(self.case.dir)
        for n in ("head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet"):
            self.assertIn(n, names)


class CellSizeGavrikov(unittest.TestCase):
    """nativefoam.cellsize: the correlation of Gavrikov et al. (2000) and the ZND quantities it needs."""

    def test_correlation_value(self):
        from nativefoam import cellsize as CS
        # independent evaluation of the published formula at X = Ea/(R T_ps) = 5, Y = T_vN/T_0 = 5
        ratio, X, Y = CS.gavrikov_ratio(5.0 * 2000.0, 2000.0, 1500.0, 300.0)
        self.assertEqual((X, Y), (5.0, 5.0))
        self.assertAlmostEqual(ratio, 15.4201, places=3)
        with self.assertRaises(NativeFoamError):
            CS.gavrikov_ratio(-1.0, 2000.0, 1500.0, 300.0)

    def test_mach_length_interpolates_the_075_point(self):
        from nativefoam import cellsize as CS

        class Th(object):
            def sound_speed(self, T, Y):
                return 500.0

        class Z(object):
            profile = {"x": [0.0, 1.0, 2.0, 3.0], "w": [250.0, 300.0, 400.0, 480.0], "T": [1] * 4, "Y": [0] * 4}
        # M = 0.5, 0.6, 0.8, 0.96: M = 0.75 lies between x = 1 (0.6) and x = 2 (0.8), at 0.75 of the way
        self.assertAlmostEqual(CS.mach_length(Z(), Th(), 0.75), 1.75, places=12)
        self.assertIsNone(CS.mach_length(Z(), Th(), 0.99))

    def test_initiation_energy_and_channel_width(self):
        from nativefoam import cellsize as CS
        self.assertAlmostEqual(CS.critical_initiation_energy(1.0, 2000.0, 0.01), 200.0 * 1.0 * 4e6 * 1e-6)
        lo, hi = CS.critical_channel_width(0.01)
        self.assertEqual((round(lo, 12), round(hi, 12)), (0.03, 0.06))

    def test_h2_air_cli(self):
        rc, out = quiet(calc.main, ["cellsize", "--mechanism", "NH3-33", "--species", ",".join(H2), "--composition", "H2:2,O2:1,N2:3.76"])
        self.assertEqual(rc, 0)
        self.assertIn("kinetic correlation of Gavrikov", out)
        import re
        lam = float(re.search(r"lambda = [0-9.]+ x delta = ([0-9.e-]+) m", out).group(1))
        self.assertAlmostEqual(lam, 8.58e-3, delta=0.4e-3)       # about 10 mm measured for stoichiometric H2-air at 1 atm
        self.assertIn("direct initiation energy E_c", out)
        self.assertIn("critical channel width", out)
        rc, out = quiet(calc.main, ["cellsize", "--mechanism", "NH3-33", "--species", ",".join(H2), "--composition", "H2:2,O2:1,N2:3.76",
                                    "--no-gavrikov"])
        self.assertNotIn("Gavrikov", out)
        rc, out = quiet(calc.main, ["cellsize", "--mechanism", "NH3-33", "--species", ",".join(H2), "--composition", "H2:2,O2:1,N2:3.76",
                                    "--use", "gavrikov"])
        self.assertIn("<- used below", out.split("kinetic correlation")[1].split("size criteria")[0])


class FlammabilityLimits(unittest.TestCase):
    def test_le_chatelier_and_jones(self):
        from nativefoam import flammability as FL
        self.assertAlmostEqual(FL.le_chatelier({"H2": 0.5, "CH4": 0.5}, {"H2": 4.0, "CH4": 5.0}), 1.0 / (0.5 / 4 + 0.5 / 5), places=12)
        self.assertAlmostEqual(FL.le_chatelier({"H2": 3.0}, {"H2": 4.0}), 4.0, places=12)       # one fuel: its own limit
        cst = FL.stoichiometric_percent(2.0)                                                      # methane
        self.assertAlmostEqual(cst, 100.0 / (1.0 + 2.0 / 0.21), places=9)
        lo, hi = FL.jones_limits(cst)
        self.assertAlmostEqual(lo / cst, 0.55)
        self.assertAlmostEqual(hi / cst, 3.5)

    def test_temperature_and_pressure_rules(self):
        from nativefoam import flammability as FL
        lo, hi = FL.limits_at_temperature(5.0, 15.0, 191.8, 200.0)       # methane at 200 C: LEL falls by 0.75 x 175 / 191.8 vol %
        self.assertAlmostEqual(lo, 5.0 - 0.75 * 175.0 / 191.8, places=9)
        self.assertAlmostEqual(hi, 15.0 + 0.75 * 175.0 / 191.8, places=9)
        self.assertAlmostEqual(lo / 5.0, 1.0 - 7.9e-4 * 175.0, delta=0.01)   # Zabetakis: about -7.2e-4 to -7.8e-4 per K (relative)
        self.assertEqual(FL.limits_at_temperature(5.0, 15.0, 191.8, 25.0), (5.0, 15.0))
        self.assertAlmostEqual(FL.uel_at_pressure(15.0, 0.1), 15.0 + 20.6 * (math.log10(0.1) + 1.0))
        self.assertAlmostEqual(FL.uel_at_pressure(15.0, 1.0), 35.6)

    def test_heat_of_combustion_from_thermo_matches_handbook(self):
        from nativefoam import flammability as FL
        for fuel, kj in (("H2", 241.8), ("CH4", 802.3), ("C2H6", 1428.6), ("C3H8", 2043.1), ("C2H4", 1323.0), ("C2H2", 1256.9),
                         ("CO", 283.0), ("NH3", 316.3)):
            self.assertAlmostEqual(FL.heat_of_combustion(fuel)[0] / 1e3, kj, delta=0.005 * kj, msg=fuel)
        with self.assertRaises(NativeFoamError):
            FL.heat_of_combustion("XYZ")

    def test_cli_inside_below_and_non_air(self):
        sp = "H2,H,O,O2,OH,H2O,HO2,H2O2,C,CH,CH2,CH2S,CH3,CH4,CO,CO2,HCO,CH2O,CH2OH,CH3O,CH3OH,C2H,C2H2,C2H3,C2H4,C2H5,C2H6,HCCO,CH2CO,HCCOH,N2,AR"
        base = ["flammability", "--mechanism", "GRI30", "--species", sp, "--composition"]
        rc, out = quiet(calc.main, base + ["CH4:1,O2:2,N2:7.52"])
        self.assertEqual(rc, 0)
        self.assertIn("INSIDE the flammable range 5-15", out)
        self.assertIn("phi = 1.000", out)
        rc, out = quiet(calc.main, base + ["CH4:0.03,O2:0.2037,N2:0.7663"])             # 3 vol % methane in air
        self.assertIn("below the LEL", out)
        rc, out = quiet(calc.main, base + ["CH4:0.2,O2:0.8"])                           # methane in pure oxygen
        self.assertIn("NOT air", out)
        rc, out = quiet(calc.main, base + ["CH4:1,O2:2,N2:7.52", "--T", "473"])
        self.assertIn("at T = 473 K", out)
        rc, out = quiet(calc.main, base + ["N2:1,O2:0.25"])
        self.assertEqual(rc, 2)

    def test_mixing_uses_the_handbook_limits_of_a_named_gas(self):
        rc, out = quiet(calc.main, ["mixing", "--length", "2", "--x0", "0.3", "--gas", "C2H2", "--times", "600"])
        self.assertEqual(rc, 0)
        self.assertIn("handbook limits of C2H2 in air: LEL 2.5, UEL 100", out)
        rc, out = quiet(calc.main, ["mixing", "--length", "2", "--x0", "0.3", "--times", "600"])          # no --gas: no limits
        self.assertNotIn("handbook limits", out)


class VapourCloudModel(unittest.TestCase):
    def test_discrete_model_matches_the_script(self):
        from nativefoam import vce
        rows = vce.feedback_steps(7.5, 0.09, 1.257)
        self.assertEqual(len(rows), 12)
        self.assertAlmostEqual(rows[0][1], 0.49, places=2)
        self.assertAlmostEqual(rows[10][2], 3.99, delta=0.01)
        self.assertAlmostEqual(rows[-1][1], 8.57, delta=0.02)
        self.assertAlmostEqual(rows[-1][2], 7.60, delta=0.02)
        with self.assertRaises(NativeFoamError):
            vce.feedback_steps(7.5, 0.09, 0.9)

    def test_continuous_model_and_plume(self):
        from nativefoam import vce
        t, rows = vce.continuous_model(7.5, 0.09)
        self.assertAlmostEqual(t, 3.5, places=6)
        self.assertAlmostEqual(rows[-1][1], 6.018, places=3)
        self.assertAlmostEqual(rows[-1][2], 7.5, places=9)
        r, u, g = vce.plume(1.0)
        self.assertAlmostEqual((round(r, 2), round(u, 2), round(g, 3)), (0.12, 6.82, 0.621))
        r, u, g = vce.plume(10.0)
        self.assertAlmostEqual((round(r, 2), round(u, 2), round(g, 3)), (1.2, 3.17, 0.013))

    def test_cli(self):
        rc, out = quiet(calc.main, ["vce"])
        self.assertEqual(rc, 0)
        self.assertIn("total time 3.5 s", out)
        self.assertIn("z =     1 m: radius 0.12 m, velocity 6.82 m/s", out)
        rc, out = quiet(calc.main, ["vce", "--M-total", "20", "--M0", "0.2", "--growth-factor", "1.3", "--z", "2"])
        self.assertEqual(rc, 0)
        self.assertIn("vapour plume", out)


class CalcHelp(unittest.TestCase):
    """`nativefoam calc --help` once crashed: a literal '%' in an option's help text (argparse treats it as a format character)."""

    def test_help_text_formats(self):
        text = calc.build_parser().format_help()
        self.assertIn("--lel", text)
        self.assertIn("[vol %]", text)

    def test_help_exits_cleanly(self):
        with self.assertRaises(SystemExit) as cm:
            quiet(calc.main, ["--help"])
        self.assertEqual(cm.exception.code, 0)


class CalcValidation(unittest.TestCase):
    """Invalid input of the propulsion / hazard commands gives a one-line error (exit code 2), never a traceback or a meaningless number."""
    PDE = os.path.join(EXAMPLES, "pde_h2_air")
    NOZ = ["nozzle", "--pc", "7e6", "--Tt", "3000", "--gamma", "1.2", "--R", "400", "--eps", "5"]
    TUBE = ["pde", PDE, "--diameter", "0.05", "--length", "0.5"]

    def rejected(self, argv):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            rc = calc.main(argv)
        self.assertEqual(rc, 2, argv)
        self.assertIn("nativefoam calc: error:", err.getvalue())

    def test_nozzle(self):
        for bad in (["--pc", "-1"], ["--gamma", "0.9"], ["--gamma", "1.0"], ["--Tt", "0"], ["--R", "-5"], ["--thrust", "-5"], ["--At", "0"],
                    ["--At", "0.01", "--half-angle", "0"], ["--At", "0.01", "--half-angle", "90"], ["--At", "0.01", "--contraction", "0.5"],
                    ["--At", "0.01", "--max-length", "0"], ["--At", "0.01", "--angles", "10,95"], ["--At", "0.01", "--lambda-min", "1.5"], ["--p0", "-1"]):
            self.rejected(self.NOZ + bad)

    def test_rocket_oxfuel_blast_bleve_mixing_cellsize(self):
        for argv in (["rocket", "--isp", "-300", "--dv", "3000", "--m0", "1000"], ["rocket", "--isp", "300", "--m0", "1000", "--mf", "2000"],
                     ["rocket", "--isp", "300", "--dv", "3000", "--structure-fraction", "2"], ["oxfuel", "--phi", "0"], ["oxfuel", "H2", "--phi", "-1"],
                     ["blast", "--energy", "-5"], ["blast", "--energy", "1e6", "--gamma", "0.9", "--radius", "0.1"], ["blast", "--energy", "1e6", "--radius", "0"],
                     ["mixing", "--length", "0"], ["mixing", "--length", "1", "--x0", "1.0"], ["mixing", "--length", "1", "--x0", "0.2", "--points", "0"],
                     ["bleve", "--fluid", "propane", "--mass", "-3"], ["bleve", "--fluid", "propane", "--mass", "3", "--Trupt", "-50"],
                     ["cellsize", os.path.join(EXAMPLES, "tube1d"), "--factor", "0"]):
            self.rejected(argv)

    def test_pde(self):
        opt = ["--optimize", "--fill-velocity", "50"]
        for bad in (self.TUBE[:3] + ["-1", "--model"], self.TUBE + ["--model", "--decay-beta", "-1"], self.TUBE + ["--model", "--exhaust-factor", "0"],
                    self.TUBE + opt + ["--d-range", "0.1"], self.TUBE + opt + ["--l-range", "1,2,3"], self.TUBE + opt + ["--d-range", "0.2,0.1"],
                    self.TUBE + opt + ["--grid", "1", "--target-thrust", "10"], self.TUBE + ["--optimize", "--fill-velocity", "-5", "--target-thrust", "10"]):
            self.rejected(bad)

    def test_legitimate_edge_values_still_work(self):
        rc, out = quiet(calc.main, self.NOZ + ["--p0", "0"])                               # vacuum
        self.assertEqual(rc, 0)
        rc, out = quiet(calc.main, self.TUBE + ["--model", "--p0", "0"])                   # a tube firing into vacuum
        self.assertEqual(rc, 0)
        rc, out = quiet(calc.main, ["mixing", "--length", "1", "--x0", "0", "--d-rho", "0"])
        self.assertEqual(rc, 0)
        rc, out = quiet(calc.main, ["rocket", "--isp", "300", "--dv", "0", "--m0", "1000"])
        self.assertEqual(rc, 0)
