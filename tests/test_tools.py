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
                        animate, gifenc, draw, foamio)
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
        # massTransfer's scaled distances: glass breakage ~ 6 kPa, eardrum ~ 50 kPa, lung ~ 100 kPa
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
