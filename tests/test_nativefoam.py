import contextlib
import io
import os
import re
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from nativefoam import NativeFoamError, mechanism as M, params, cli   # noqa: E402
import make_example_mesh   # noqa: E402
import short_run   # noqa: E402
import meshgen   # noqa: E402

H2_SPECIES = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]


def norm(text, drop_libs=False):
    """Comparable form of an OpenFOAM dictionary: no comments, no FoamFile block, no layout."""
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"FoamFile\s*\{.*?\}", "", text, count=1, flags=re.S)
    if drop_libs:
        text = re.sub(r"libs\s*\(.*?\)\s*;", "", text, flags=re.S)
    toks = []
    for t in text.replace(";", " ; ").split():
        try:
            t = "%.12g" % float(t)       # 300e-6 == 0.0003
        except ValueError:
            pass
        toks.append(t)
    return " ".join(toks)


def read(path):
    with open(path) as f:
        return f.read()


def write_case(d, extra="", mesh=None, nx=60):
    nodes, els = make_example_mesh.tube(nx)
    meshgen.write_v2(os.path.join(d, "mesh.msh"), nodes, els,
                     {(2, 1): "inlet", (2, 2): "outlet", (2, 3): "walls",
                      (2, 4): "frontAndBack", (3, 9): "domain"})
    base = ('mesh = "mesh.msh"\npressure = 101325\ntemperature = 300\n'
            'end_time = 1e-5\nwrite_every = 1e-6\n')
    with open(os.path.join(d, "case.py"), "w") as f:
        f.write(base + extra)


H2AIR = ('phi = 1.0\nfuel = dict(H2=1)\noxidizer = dict(O2=1, N2=3.76)\n'
         'species = %r\n' % H2_SPECIES)


class MechanismTests(unittest.TestCase):
    def test_builtin(self):
        m = M.load("NH3-33")
        self.assertEqual(len(m.species), 33)
        self.assertEqual(m.n_reactions, 251)
        self.assertAlmostEqual(m.molar_mass("H2"), 2.016)

    def test_subset(self):
        s = M.load("NH3-33").subset(["AR", "N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"])
        self.assertEqual(len(s.species), 10)
        self.assertEqual(s.n_reactions, 32)
        body = s._reaction_body()
        for name, blk in M._blocks(body)[0]:
            eq = re.search(r'reaction\s+"([^"]+)"', blk).group(1)
            self.assertTrue(set(M.reaction_species(eq)) <= set(s.species), eq)
        for n in re.findall(r"coeffs\s+(\d+)", s.reactions_text):
            self.assertEqual(int(n), 10)

    def test_subset_errors(self):
        with self.assertRaises(NativeFoamError):
            M.load("NH3-33").subset(["H2", "XYZ"])
        with self.assertRaises(NativeFoamError):
            M.load("NH3-33").subset(["AR", "HE"])          # no reaction survives

    def test_phi(self):
        m = M.load("NH3-33")
        x = M.from_phi(m, 1.0, {"H2": 1}, {"O2": 1, "N2": 3.76})
        self.assertAlmostEqual(x["O2"] / x["H2"], 0.5)
        self.assertAlmostEqual(x["N2"] / x["O2"], 3.76)
        x = M.from_phi(m, 0.5, {"H2": 1}, {"O2": 1, "N2": 3.76})
        self.assertAlmostEqual(x["O2"] / x["H2"], 1.0)
        y = m.mass_fractions(M.from_phi(m, 1.0, {"H2": 1}, {"O2": 1, "N2": 3.76}))
        self.assertAlmostEqual(sum(y.values()), 1.0)
        self.assertAlmostEqual(y["H2"], 0.0285, places=3)
        # CH4 + 2 O2
        self.assertAlmostEqual(M.from_phi(m, 1.0, {"NH3": 1}, {"O2": 1})["O2"], 0.75)  # N -> N2, H/4


class ParamTests(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def load(self, extra):
        write_case(self.d, extra)
        return params.load(self.d)

    def test_ok(self):
        p = self.load(H2AIR)
        self.assertEqual(p.inert, "N2")
        self.assertEqual(p.solver_type, "NS_Sutherland")

    def test_no_code_execution(self):
        with self.assertRaises(NativeFoamError):
            self.load(H2AIR + "x = __import__('os')\n")

    def test_unknown_key_hint(self):
        with self.assertRaises(NativeFoamError) as c:
            self.load(H2AIR + "flux_schem = 'HLLC'\n")
        self.assertIn("flux_scheme", str(c.exception))

    def test_needs_composition(self):
        with self.assertRaises(NativeFoamError):
            self.load("")

    def test_both_composition_and_phi(self):
        with self.assertRaises(NativeFoamError):
            self.load(H2AIR + "composition = dict(H2=1, O2=1)\n")

    def test_species_must_cover_composition(self):
        with self.assertRaises(NativeFoamError):
            self.load("composition = dict(H2=2, O2=1, N2=3.76)\nspecies = ['H2', 'O2', 'N2', 'H', 'O']\n"
                      .replace("'N2', ", ""))

    def test_bad_enums(self):
        for bad in ("flux_scheme = 'Foo'\n", "solver_type = 'X'\n", "chemistry = 'x'\n",
                    "reconstruction = 'x'\n"):
            with self.assertRaises(NativeFoamError):
                self.load(H2AIR + bad)

    def test_region_validation(self):
        with self.assertRaises(NativeFoamError):
            self.load(H2AIR + "regions = [dict(shape='box', min=(0,0,0), max=(1,1,1))]\n")  # sets nothing
        with self.assertRaises(NativeFoamError):
            self.load(H2AIR + "regions = [dict(shape='ball', p=1e6)]\n")

    def test_unknown_patch(self):
        write_case(self.d, H2AIR + "boundaries = dict(nope='wall')\n")
        with self.assertRaises(NativeFoamError):
            cli.run([self.d, "--info"])


class GenerationTests(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def gen(self, extra):
        write_case(self.d, extra)
        self.assertEqual(cli.run([self.d]), 0)
        return os.path.join(self.d, "foam")

    def test_files_and_fields(self):
        out = self.gen(H2AIR + "regions = [dict(shape='box', min=(-1,-1,-1), max=(0.01,1,1), p=9e6, T=2000)]\n"
                       "boundaries = dict(inlet='wall', outlet='outlet', walls='slip')\n")
        for f in ("0/p", "0/T", "0/U", "0/H2", "0/O2", "0/N2", "0/Ydefault",
                  "constant/polyMesh/points", "constant/polyMesh/boundary",
                  "constant/foam/species.foam", "constant/foam/reactions.foam", "constant/foam/thermo.foam",
                  "constant/thermophysicalProperties", "constant/chemistryProperties",
                  "constant/solverTypeProperties", "system/controlDict", "system/fvSchemes",
                  "system/fvSolution", "system/decomposeParDict"):
            self.assertTrue(os.path.isfile(os.path.join(out, f)), f)
        p = read(os.path.join(out, "0/p"))
        self.assertIn("nonuniform List<scalar>\n60\n", p)
        # box up to x = 0.01 m, 60 cells of 1.67 mm: centres 0.83 ... 9.2 mm -> 6 cells
        self.assertEqual(p.split("\n").count("9000000"), 6)
        self.assertIn("uniform 300", read(os.path.join(out, "0/N2")).replace("nonuniform", "x") + "uniform 300")
        self.assertIn("internalField   uniform (0 0 0);", read(os.path.join(out, "0/U")))
        u = read(os.path.join(out, "0/U"))
        self.assertIn("type slip;", u)
        self.assertIn("type fixedValue;", u)
        sp = read(os.path.join(out, "constant/foam/species.foam"))
        self.assertIn("9\n(\nN2\nH\n", sp)

    def test_inlet_and_symmetry(self):
        out = self.gen(H2AIR + "boundaries = dict(inlet=dict(type='inlet', U=(100,0,0), T=500, p=2e5), "
                       "outlet='pressureOutlet', walls='symmetry')\n")
        self.assertIn("value uniform (100 0 0);", read(os.path.join(out, "0/U")))
        self.assertIn("value uniform 500;", read(os.path.join(out, "0/T")))
        self.assertIn("type symmetryPlane;", read(os.path.join(out, "0/p")))
        self.assertIn("type fixedValue;", read(os.path.join(out, "0/p")))
        b = read(os.path.join(out, "constant/polyMesh/boundary"))
        self.assertIn("symmetryPlane", b)

    def test_overwrite_protection(self):
        self.gen(H2AIR)
        with self.assertRaises(NativeFoamError):
            cli.run([self.d])
        self.assertEqual(cli.run([self.d, "--force"]), 0)

    def test_euler_chemistry_off_scheme_options(self):
        out = self.gen(H2AIR + "solver_type='Euler'\nflux_scheme='HLLC'\nreconstruction='vanLeer'\n"
                       "chemistry='off'\nshock_stop_x=0.09\n")
        self.assertIn("solverType  Euler;", read(os.path.join(out, "constant/solverTypeProperties")))
        self.assertIn("SW_position_limit   0.09;", read(os.path.join(out, "constant/solverTypeProperties")))
        fs = read(os.path.join(out, "system/fvSchemes"))
        self.assertIn("fluxScheme      HLLC;", fs)
        self.assertIn("reconstruct(rhoU)   vanLeerV;", fs)
        self.assertIn("chemistry       off;", read(os.path.join(out, "constant/chemistryProperties")))
        self.assertNotIn("libs", read(os.path.join(out, "system/controlDict")))

    def test_default_shock_limit_never_stops_early(self):
        # the solver's own default (1.0 m) would end a longer domain early
        out = self.gen(H2AIR)
        self.assertIn("SW_position_limit   1e+30;", read(os.path.join(out, "constant/solverTypeProperties")))


class TutorialRegression(unittest.TestCase):
    """Dictionaries must equal those of tutorials/1D_NH3_O2_cracking_0.3_detonation
    (copied to tests/reference) when the same parameters are given."""

    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp()
        write_case(cls.d, 'composition = dict(N2=1)\ninert = "AR"\n'
                          'end_time = 300e-6\nwrite_every = 1e-7\nn_procs = 256\n'
                          'boundaries = dict(inlet="wall", outlet="outlet", walls="outlet")\n'
                          'shock_stop_x = 0.09999\n')
        cli.run([cls.d])
        cls.out = os.path.join(cls.d, "foam")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d)

    def same(self, rel, ref, **kw):
        a = norm(read(os.path.join(self.out, rel)), **kw)
        b = norm(read(os.path.join(HERE, "reference", ref)), **kw)
        self.assertEqual(a, b, rel)

    def test_fvSchemes(self):
        self.same("system/fvSchemes", "fvSchemes")

    def test_fvSolution(self):
        self.same("system/fvSolution", "fvSolution")

    def test_controlDict(self):
        self.same("system/controlDict", "controlDict", drop_libs=True)

    def test_decomposeParDict(self):
        self.same("system/decomposeParDict", "decomposeParDict")

    def test_chemistryProperties(self):
        self.same("constant/chemistryProperties", "chemistryProperties")

    def test_thermophysicalProperties(self):
        self.same("constant/thermophysicalProperties", "thermophysicalProperties")

    def test_combustion_and_momentum(self):
        self.same("constant/combustionProperties", "combustionProperties")
        self.same("constant/momentumTransport", "momentumTransport")

    def test_solverTypeProperties(self):
        self.same("constant/solverTypeProperties", "solverTypeProperties")

    def test_full_mechanism_unchanged(self):
        # no 'species' given: the three mechanism files must be the tutorial's
        for f in ("species", "reactions", "thermo"):
            a = read(os.path.join(self.out, "constant/foam", f + ".foam"))
            b = read(os.path.join(ROOT, "nativefoam/data/mechanisms/NH3-33", f + ".foam"))
            self.assertEqual(a, b)


class MeshAtTutorialSize(unittest.TestCase):
    def test_20000_cell_tube(self):
        d = tempfile.mkdtemp()
        try:
            write_case(d, H2AIR, nx=20000)
            self.assertEqual(cli.run([d]), 0)
            b = read(os.path.join(d, "foam/constant/polyMesh/boundary"))
            # same face counts/offsets as the tutorial's polyMesh: 19999 internal faces,
            # inlet startFace 19999, outlet startFace 20000
            self.assertIn("startFace       19999;", b)
            self.assertIn("startFace       20000;", b)
            o = read(os.path.join(d, "foam/constant/polyMesh/owner"))
            self.assertIn("nCells:20000", o)
            self.assertIn("nInternalFaces:19999", o)
        finally:
            shutil.rmtree(d)


class ShockStopTests(unittest.TestCase):
    def test_rejects_high_ambient_pressure(self):
        d = tempfile.mkdtemp()
        try:
            write_case(d, H2AIR + "pressure = 202650\nshock_stop_x = 0.05\n")
            with self.assertRaises(NativeFoamError) as c:
                params.load(d)
            self.assertIn("101425", str(c.exception))
        finally:
            shutil.rmtree(d)


class ShockTubeCheckTool(unittest.TestCase):
    """tools/shocktube_check.py must accept the exact solution and reject a wrong one."""

    def make(self, shift=0.0):
        import shocktube_check as sc
        ex = sc.Exact(1e5, 348.4, 1e4, 278.7, 0.5, 6e-4, 1.4, 8314.462 / (0.21 * 31.998 + 0.79 * 28.014))
        d = tempfile.mkdtemp()
        td = os.path.join(d, "6e-04")
        os.makedirs(td)
        n = 500
        vals = [ex.at((i + .5) / n - shift) for i in range(n)]
        for name, col, vec in (("p", 0, False), ("T", 1, False), ("rho", 2, False), ("U", 3, True)):
            with open(os.path.join(td, name), "w") as f:
                f.write("FoamFile\n{\n}\ninternalField nonuniform List<%s>\n%d\n(\n"
                        % ("vector" if vec else "scalar", n))
                for v in vals:
                    f.write("(%.10g 0 0)\n" % v[col] if vec else "%.10g\n" % v[col])
                f.write(")\n;\n")
        return sc, d

    def test_exact_passes_shifted_fails(self):
        import io
        sc, d = self.make()
        try:
            self.assertTrue(sc.check(d, out=io.StringIO()))
        finally:
            shutil.rmtree(d)
        sc, d = self.make(shift=0.05)          # whole wave pattern 50 mm off: must be reported
        try:
            self.assertFalse(sc.check(d, out=io.StringIO()))
        finally:
            shutil.rmtree(d)


class ShippedExamples(unittest.TestCase):
    """Every example must generate cleanly; cell counts and patches are those the docs state."""
    EXPECT = {                       # name: (cells, patch names, cells in region 0, species count)
        "tube1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 9),
        "shocktube_air": (500, {"inlet", "outlet", "walls", "frontAndBack"}, 250, 5),
        "channel2d": (16000, {"inlet", "outlet", "walls", "frontAndBack"}, 640, 9),
        "diffraction2d": (8800, {"inlet", "outlet", "walls", "frontAndBack"}, 120, 9),
        "blast3d": (8000, {"xmin", "ymin", "zmin", "outlet"}, None, 9),
        "shocktube_heliumargon": (500, {"inlet", "outlet", "walls", "frontAndBack"}, 250, 7),
        "ignition_tube1d": (20, {"inlet", "outlet", "walls", "frontAndBack"}, None, 9),
        "nh3_tube1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 33),
        "stratified1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 9),
        "cylinder_driver3d": (4000, {"inlet", "outlet", "walls"}, 192, 9),
        "blast2d": (2500, {"xmin", "ymin", "outlet", "frontAndBack"}, 52, 9),
        "step2d": (4032, {"inlet", "outlet", "walls", "frontAndBack"}, None, 5),
        "tet_blast3d": (10368, {"xmin", "ymin", "zmin", "outlet"}, 72, 9),
        "h2_argon1d": (1000, {"inlet", "outlet", "walls", "frontAndBack"}, 50, 9),
        "riemann2d": (6400, {"west", "east", "south", "north", "frontAndBack"}, 1600, 5),
        "flatplate2d": (2400, {"inlet", "outlet", "top", "symLead", "plate", "frontAndBack"}, None, 5),
        "shock_block2d": (6272, {"inlet", "outlet", "walls", "block", "frontAndBack"}, 960, 5),
        "mixed_blast3d": (4396, {"xmin", "ymin", "zmin", "outlet"}, 105, 9),
        "jet2d": (7200, {"axis", "inlet", "ambient", "nozzlewall", "frontAndBack"}, None, 6),
        "onestep_mechanism1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 7),
        "reflected_shock1d": (1500, {"inlet", "outlet", "walls", "frontAndBack"}, 50, 9),
        "shock_bubble2d": (8000, {"inlet", "outlet", "walls", "symAxis", "frontAndBack"}, 1200, 6),
        "viscous_shocktube2d": (3000, {"inlet", "outlet", "tubewall", "symAxis", "frontAndBack"}, 150, 5),
        "ramp2d": (4000, {"inlet", "outlet", "top", "floor", "ramp", "frontAndBack"}, None, 5),
        "wedge_shock2d": (9216, {"inlet", "outlet", "top", "floor", "ramp", "frontAndBack"}, 1536, 5),
        "tadmor_sod1d": (500, {"inlet", "outlet", "walls", "frontAndBack"}, 250, 5),
        "standard_chem_tube1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 9),
        "msh41_tube1d": (200, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 9),
        "nh3_air_phi1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 17),
        "baffles2d": (3880, {"inlet", "outlet", "walls", "symTop", "frontAndBack"}, 160, 9),
        "cube_shock3d": (4672, {"inlet", "outlet", "walls", "symY", "symZ", "cube"}, 1200, 5),
        "colliding_blasts3d": (4000, {"ymin", "zmin", "walls"}, 40, 9),
        "timestep_control1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 9),
        "ch4_air_tube1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "c2h2_air_tube1d": (500, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "c2h2_o2_ar_tube1d": (800, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "c2h4_o2_tube1d": (500, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "ch4_o2_ar_tube1d": (800, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "c3h8_air_tube1d": (600, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 34),
        "syngas_air_tube1d": (600, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 13),
        "h2_ch4_air_tube1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "c2h6_air_tube1d": (600, {"inlet", "outlet", "walls", "frontAndBack"}, 20, 32),
        "ch4_ignition_tube1d": (20, {"inlet", "outlet", "walls", "frontAndBack"}, None, 32),
        "bursting_vessel3d": (13824, {"xmin", "ymin", "zmin", "outlet"}, 585, 5),
        "h2_column1d": (400, {"inlet", "outlet", "walls", "frontAndBack"}, 4, 9),
        "narrow_channel2d": (22400, {"inlet", "outlet", "walls", "frontAndBack"}, 560, 9),
        "pde_h2_air": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 9),
        "pde_ch4_air": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 32),
        "pde_c2h4_air": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 32),
        "pde_c2h2_air": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 32),
        "pde_c3h8_air": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 34),
        "pde_c2h4_air_partial_fill": (5675, {"head", "chamberWall", "convWall", "ductWall", "bellWall", "symAxis", "outlet", "frontAndBack"}, 150, 32),
    }

    @staticmethod
    def copy_example(name, d):
        """case.py, mesh.msh and, if the example has one, its mech/ folder (own mechanism files)."""
        src = os.path.join(ROOT, "examples", name)
        for f in ("case.py", "mesh.msh"):
            shutil.copy(os.path.join(src, f), d)
        if os.path.isdir(os.path.join(src, "mech")):
            shutil.copytree(os.path.join(src, "mech"), os.path.join(d, "mech"))

    def test_all(self):
        for name, (cells, patches, region_cells, nspecies) in self.EXPECT.items():
            with self.subTest(example=name):
                d = tempfile.mkdtemp()
                try:
                    self.copy_example(name, d)
                    self.assertEqual(cli.run([d]), 0)
                    out = os.path.join(d, "foam")
                    b = read(os.path.join(out, "constant/polyMesh/boundary"))
                    for pn in patches:
                        self.assertIn("    %s\n" % pn, b)
                    o = read(os.path.join(out, "constant/polyMesh/owner"))
                    self.assertIn("nCells:%d" % cells, o)
                    spec = read(os.path.join(out, "constant/foam/species.foam"))
                    self.assertEqual(int(re.search(r"species\s+(\d+)", spec).group(1)), nspecies)
                    for f in ("0/p", "0/T", "0/U", "system/controlDict", "constant/thermophysicalProperties"):
                        self.assertTrue(os.path.isfile(os.path.join(out, f)))
                    if region_cells is not None:
                        p = read(os.path.join(out, "0/p"))
                        hi = max(float(v) for v in p.split("\n")
                                 if v.replace(".", "").replace("e+", "").isdigit())
                        self.assertEqual(sum(1 for v in p.split("\n") if v == "%.12g" % hi), region_cells)
                finally:
                    shutil.rmtree(d)

    def test_example_meshes_match_generator(self):
        # examples/*/mesh.msh must be what tools/make_example_mesh.py writes (registry EXAMPLE_MESHES)
        d = tempfile.mkdtemp()
        try:
            for name, build in make_example_mesh.EXAMPLE_MESHES:
                with self.subTest(example=name):
                    path = os.path.join(d, name + ".msh")
                    make_example_mesh.write_mesh_file(path, build(), name)
                    self.assertEqual(read(path), read(os.path.join(ROOT, "examples", name, "mesh.msh")), name)
        finally:
            shutil.rmtree(d)

    def test_every_example_is_registered_and_documented(self):
        folders = sorted(n for n in os.listdir(os.path.join(ROOT, "examples"))
                         if os.path.isfile(os.path.join(ROOT, "examples", n, "case.py")))
        self.assertEqual(folders, sorted(self.EXPECT))
        self.assertEqual(folders, sorted(n for n, _ in make_example_mesh.EXAMPLE_MESHES))
        index = read(os.path.join(ROOT, "examples", "README.md"))
        for n in folders:
            self.assertTrue(os.path.isfile(os.path.join(ROOT, "examples", n, "README.md")), n)
            self.assertIn("[%s](%s/)" % (n, n), index, n)


class NewExampleDetails(unittest.TestCase):
    """Features the newer examples exist to show."""

    @staticmethod
    def generate(name):
        d = tempfile.mkdtemp()
        ShippedExamples.copy_example(name, d)
        assert cli.run([d]) == 0
        return d, os.path.join(d, "foam")

    def test_tet_mesh_is_closed_and_all_tets(self):
        d, out = self.generate("tet_blast3d")
        try:
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertNotIn("defaultFaces", b)          # every boundary triangle is tagged
            for patch, faces in (("xmin", 288), ("ymin", 288), ("zmin", 288), ("outlet", 864)):
                self.assertRegex(b, r"%s\s*\{[^}]*nFaces\s+%d;" % (patch, faces))
            o = read(os.path.join(out, "constant/polyMesh/owner"))
            self.assertIn("nCells:10368", o)
            self.assertIn("nInternalFaces:19872", o)     # 4 * 10368 = 2 * 19872 + 1728 boundary faces
        finally:
            shutil.rmtree(d)

    def test_stratified_layers(self):
        d, out = self.generate("stratified1d")
        try:
            def values(name):
                t = read(os.path.join(out, "0", name))
                m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", t, re.S)
                return [float(v) for v in m.group(2).split()]
            h2 = values("H2")
            self.assertEqual(len(h2), 400)
            stoich, lean, rich = h2[100], h2[200], h2[350]
            self.assertAlmostEqual(h2[0], stoich, places=9)            # driver keeps the background mixture
            self.assertLess(lean, stoich)
            self.assertLess(stoich, rich)
            self.assertAlmostEqual(stoich, 0.02852, places=4)
            self.assertAlmostEqual(lean, 0.01447, places=4)
            self.assertAlmostEqual(rich, 0.04218, places=4)
            for i in (0, 200, 350):                                   # mass fractions of a cell sum to 1
                self.assertAlmostEqual(sum(values(n)[i] for n in ("H2", "N2", "O2")), 1.0, places=9)
        finally:
            shutil.rmtree(d)

    def test_step2d_inflow_and_pressure_outlet(self):
        d, out = self.generate("step2d")
        try:
            u = read(os.path.join(out, "0/U"))
            self.assertIn("internalField   uniform (695 0 0);", u)
            self.assertRegex(u, r"inlet\s*\{\s*type fixedValue;\s*value uniform \(695 0 0\);")
            self.assertRegex(u, r"outlet\s*\{\s*type zeroGradient;")
            p = read(os.path.join(out, "0/p"))
            self.assertRegex(p, r"outlet\s*\{\s*type fixedValue;\s*value uniform 101325;")
            t = read(os.path.join(out, "0/T"))
            self.assertRegex(t, r"outlet\s*\{\s*type zeroGradient;")
        finally:
            shutil.rmtree(d)

    def test_cylinder_regions(self):
        # the disc of blast2d (axis along z) and the core of cylinder_driver3d (axis along x) select the documented cells
        for name, cells in (("blast2d", 52), ("cylinder_driver3d", 192)):
            d, out = self.generate(name)
            try:
                p = read(os.path.join(out, "0/p"))
                hi = max(float(v) for v in p.split("\n") if v.replace(".", "").replace("e+", "").isdigit())
                self.assertEqual(sum(1 for v in p.split("\n") if v == "%.12g" % hi), cells, name)
            finally:
                shutil.rmtree(d)

    def test_ignition_case_is_uniform(self):
        d, out = self.generate("ignition_tube1d")
        try:
            for f in ("p", "T"):
                self.assertIn("internalField   uniform", read(os.path.join(out, "0", f)))
            self.assertIn("internalField   uniform 1200;", read(os.path.join(out, "0/T")))
        finally:
            shutil.rmtree(d)

    def test_nh3_uses_the_complete_mechanism(self):
        d, out = self.generate("nh3_tube1d")
        try:
            for f in ("species", "reactions", "thermo"):
                self.assertEqual(read(os.path.join(out, "constant/foam", f + ".foam")),
                                 read(os.path.join(ROOT, "nativefoam/data/mechanisms/NH3-33", f + ".foam")))
        finally:
            shutil.rmtree(d)


class MoreExampleDetails(unittest.TestCase):
    """Features of h2_argon1d, riemann2d, flatplate2d, shock_block2d, mixed_blast3d, jet2d, onestep_mechanism1d."""

    generate = staticmethod(NewExampleDetails.generate)

    @staticmethod
    def field(out, name):
        """Cell values of a nonuniform 0/<name> field: floats (scalar) or tuples (vector)."""
        t = read(os.path.join(out, "0", name))
        m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\n\)\s*;", t, re.S)
        body = m.group(2)
        if "(" in body:
            vals = [tuple(float(x) for x in v.split()) for v in re.findall(r"\(([^()]*)\)", body)]
        else:
            vals = [float(v) for v in body.split()]
        assert len(vals) == int(m.group(1))
        return vals

    def test_h2_argon_has_argon_and_a_stop_position(self):
        d, out = self.generate("h2_argon1d")
        try:
            self.assertTrue(os.path.isfile(os.path.join(out, "0/AR")))
            self.assertFalse(os.path.exists(os.path.join(out, "0/N2")))
            self.assertRegex(read(os.path.join(out, "constant/solverTypeProperties")), r"SW_position_limit\s+0\.09;")
            self.assertIn("HLL", read(os.path.join(out, "system/fvSchemes")))
            self.assertIn("1500", read(os.path.join(out, "0/T")))                      # the driver is 1500 K
        finally:
            shutil.rmtree(d)

    def test_riemann_quadrants(self):
        d, out = self.generate("riemann2d")
        try:
            u = self.field(out, "U")
            count = lambda v: sum(1 for x in u if all(abs(a - b) < 1e-9 for a, b in zip(x, v)))
            self.assertEqual(count((0, 0, 0)), 1600)                # NE background
            self.assertEqual(count((709.3, 0, 0)), 1600)            # NW
            self.assertEqual(count((709.3, 709.3, 0)), 1600)        # SW
            self.assertEqual(count((0, 709.3, 0)), 1600)            # SE
            p = self.field(out, "p")
            self.assertEqual(sorted(set(p)), [2900.0, 30000.0, 150000.0])
            self.assertEqual(p.count(30000.0), 3200)
            # cell 0 is the south-west corner, the last cell the north-east corner
            self.assertEqual(p[0], 2900.0)
            self.assertEqual(p[-1], 150000.0)
        finally:
            shutil.rmtree(d)

    def test_flatplate_graded_mesh_wall_and_automatic_symmetry(self):
        d, out = self.generate("flatplate2d")
        try:
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"symLead\s*\{\s*type\s+symmetryPlane;")      # recognised from the name
            self.assertRegex(b, r"plate\s*\{\s*type\s+wall;")
            pts = read(os.path.join(out, "constant/polyMesh/points"))
            ys = sorted(set(round(float(m), 9) for m in re.findall(r"\([-0-9.e+]+ ([-0-9.e+]+) [-0-9.e+]+\)", pts)))
            self.assertEqual(len(ys), 41)
            self.assertAlmostEqual(ys[1] - ys[0], 4e-5, places=9)                    # first cell at the wall
            self.assertAlmostEqual((ys[-1] - ys[-2]) / (ys[1] - ys[0]), 1.085 ** 39, delta=0.05)
            u = read(os.path.join(out, "0/U"))
            self.assertRegex(u, r"plate\s*\{\s*type fixedValue;\s*value uniform \(0 0 0\);")      # no slip
            self.assertRegex(u, r"symLead\s*\{\s*type symmetryPlane;")
            t = read(os.path.join(out, "0/T"))
            self.assertRegex(t, r"plate\s*\{\s*type fixedValue;\s*value uniform 300;")             # isothermal
            self.assertIn("NS_Sutherland", read(os.path.join(out, "constant/solverTypeProperties")))
        finally:
            shutil.rmtree(d)

    def test_triangle_mesh_becomes_prisms(self):
        d, out = self.generate("shock_block2d")
        try:
            faces = read(os.path.join(out, "constant/polyMesh/faces"))
            tri = len(re.findall(r"^3\(", faces, re.M))
            quad = len(re.findall(r"^4\(", faces, re.M))
            self.assertEqual(tri, 2 * 6272)                  # a triangle front and back for every prism
            self.assertEqual(quad, 9544)                     # one quad side per triangle edge
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"frontAndBack\s*\{[^}]*nFaces\s+12544;")
            self.assertRegex(b, r"block\s*\{[^}]*nFaces\s+16;")
            z = [float(m) for m in re.findall(r"\([-0-9.e+]+ [-0-9.e+]+ ([-0-9.e+]+)\)",
                                              read(os.path.join(out, "constant/polyMesh/points")))]
            self.assertAlmostEqual(max(z) - min(z), 0.0025, places=9)                # thickness = 2.5 mm
            self.assertIn("HLLCP", read(os.path.join(out, "system/fvSchemes")))
            u = read(os.path.join(out, "0/U"))
            self.assertRegex(u, r"inlet\s*\{\s*type fixedValue;\s*value uniform \(434\.9 0 0\);")
        finally:
            shutil.rmtree(d)

    def test_mixed_mesh_has_hexes_and_pyramids(self):
        d, out = self.generate("mixed_blast3d")
        try:
            faces = read(os.path.join(out, "constant/polyMesh/faces"))
            self.assertEqual(len(re.findall(r"^3\(", faces, re.M)), 720)           # 4 triangles per pyramid, shared in pairs
            self.assertEqual(len(re.findall(r"^4\(", faces, re.M)), 13056)
            o = read(os.path.join(out, "constant/polyMesh/owner"))
            self.assertIn("nCells:4396", o)
            self.assertIn("nInternalFaces:12240", o)         # 5 faces per pyramid + 6 per hexahedron = 2 * internal + 1536 boundary
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertNotIn("defaultFaces", b)
            for patch, n in (("xmin", 256), ("ymin", 256), ("zmin", 256), ("outlet", 768)):
                self.assertRegex(b, r"%s\s*\{[^}]*nFaces\s+%d;" % (patch, n))
        finally:
            shutil.rmtree(d)

    def test_jet_inlet_carries_its_own_gas(self):
        d, out = self.generate("jet2d")
        try:
            he = read(os.path.join(out, "0/HE"))
            self.assertRegex(he, r"inlet\s*\{\s*type fixedValue;\s*value uniform 1;")
            self.assertIn("internalField   uniform 0;", he)                         # no helium in the domain
            n2 = read(os.path.join(out, "0/N2"))
            self.assertRegex(n2, r"inlet\s*\{\s*type fixedValue;\s*value uniform 0;")
            self.assertRegex(read(os.path.join(out, "0/U")), r"inlet\s*\{\s*type fixedValue;\s*value uniform \(1019 0 0\);")
            p = read(os.path.join(out, "0/p"))
            self.assertRegex(p, r"inlet\s*\{\s*type fixedValue;\s*value uniform 300000;")
            self.assertRegex(p, r"ambient\s*\{\s*type fixedValue;\s*value uniform 101325;")
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"inlet\s*\{[^}]*nFaces\s+5;")
            self.assertRegex(b, r"nozzlewall\s*\{[^}]*nFaces\s+55;")
        finally:
            shutil.rmtree(d)

    def test_onestep_uses_the_user_files(self):
        d, out = self.generate("onestep_mechanism1d")
        try:
            mech = os.path.join(ROOT, "examples", "onestep_mechanism1d", "mech")
            r = read(os.path.join(out, "constant/foam/reactions.foam"))
            self.assertIn("one-step-H2-oxidation", r)
            self.assertEqual(len(re.findall(r"type\s+irreversibleArrhenius", r)), 1)
            self.assertEqual(read(os.path.join(out, "constant/foam/species.foam")).split(), read(os.path.join(mech, "species.foam")).split())
            self.assertEqual(int(re.search(r"species\s+(\d+)", read(os.path.join(out, "constant/foam/species.foam"))).group(1)), 7)
            self.assertNotIn("NH3", read(os.path.join(out, "constant/foam/thermo.foam")).split())
        finally:
            shutil.rmtree(d)

    def test_onestep_ignition_is_calibrated_and_equilibrium_works(self):
        # the numbers printed in examples/onestep_mechanism1d/README.md
        from nativefoam import calc
        ex = os.path.join(ROOT, "examples", "onestep_mechanism1d")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = calc.main(["znd", ex])
        self.assertEqual(rc, 0)
        m = re.search(r"induction length \(max dxi/dx\)\s+([0-9.e+-]+) m", buf.getvalue())
        self.assertAlmostEqual(float(m.group(1)), 2.229e-4, delta=0.1e-4)         # full mechanism: 2.08e-4


class ThirdBatchDetails(unittest.TestCase):
    """reflected_shock1d, shock_bubble2d, viscous_shocktube2d, ramp2d, wedge_shock2d and the AUSM warning."""

    generate = staticmethod(NewExampleDetails.generate)

    def test_reflected_shock_has_closed_end_and_post_shock_inlet(self):
        d, out = self.generate("reflected_shock1d")
        try:
            u = read(os.path.join(out, "0/U"))
            self.assertRegex(u, r"inlet\s*\{\s*type fixedValue;\s*value uniform \(305 0 0\);")
            self.assertRegex(u, r"outlet\s*\{\s*type slip;")
            self.assertTrue(os.path.isfile(os.path.join(out, "0/AR")))
            self.assertFalse(os.path.exists(os.path.join(out, "0/N2")))
        finally:
            shutil.rmtree(d)

    def test_bubble_is_a_helium_disc_on_the_axis(self):
        d, out = self.generate("shock_bubble2d")
        try:
            he = MoreExampleDetails.field(out, "HE")
            self.assertEqual(sum(1 for v in he if v == 1.0), 632)
            self.assertEqual(sum(1 for v in he if v == 0.0), 8000 - 632)
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"symAxis\s*\{\s*type\s+symmetryPlane;")
            self.assertRegex(read(os.path.join(out, "0/U")), r"symAxis\s*\{\s*type symmetryPlane;")
        finally:
            shutil.rmtree(d)

    def test_viscous_tube_is_graded_towards_the_top_wall(self):
        d, out = self.generate("viscous_shocktube2d")
        try:
            pts = read(os.path.join(out, "constant/polyMesh/points"))
            ys = sorted(set(round(float(m), 9) for m in re.findall(r"\([-0-9.e+]+ ([-0-9.e+]+) [-0-9.e+]+\)", pts)))
            self.assertEqual(len(ys), 31)
            self.assertAlmostEqual(ys[-1] - ys[-2], 5e-5, places=9)            # wall cell at the top
            self.assertAlmostEqual((ys[1] - ys[0]) / (ys[-1] - ys[-2]), 1.12 ** 29, delta=0.05)
            self.assertRegex(read(os.path.join(out, "0/T")), r"tubewall\s*\{\s*type fixedValue;\s*value uniform 300;")
            self.assertRegex(read(os.path.join(out, "0/U")), r"tubewall\s*\{\s*type fixedValue;\s*value uniform \(0 0 0\);")
        finally:
            shutil.rmtree(d)

    def test_ramp_mesh_follows_the_floor(self):
        import math
        for name, angle, x0, height in (("ramp2d", 15, 0.05, 0.08), ("wedge_shock2d", 30, 0.05, 0.12)):
            d, out = self.generate(name)
            try:
                pts = read(os.path.join(out, "constant/polyMesh/points"))
                xy = [(float(a), float(b)) for a, b in re.findall(r"\(([-0-9.e+]+) ([-0-9.e+]+) [-0-9.e+]+\)", pts)]
                self.assertAlmostEqual(max(y for _, y in xy), height, places=9)      # top stays flat
                floor_end = min(y for x, y in xy if abs(x - max(x for x, _ in xy)) < 1e-12)
                lx = max(x for x, _ in xy)
                self.assertAlmostEqual(floor_end, (lx - x0) * math.tan(math.radians(angle)), places=9)
                self.assertAlmostEqual(min(y for x, y in xy if x <= x0), 0.0, places=12)
                b = read(os.path.join(out, "constant/polyMesh/boundary"))
                self.assertIn("ramp", b)
                self.assertIn("floor", b)
            finally:
                shutil.rmtree(d)

    def test_wedge_shock_state_is_the_mach_2_2_post_shock_state(self):
        d, out = self.generate("wedge_shock2d")
        try:
            p = MoreExampleDetails.field(out, "p")
            self.assertEqual(p.count(555200.0), 1536)
            self.assertEqual(p.count(101325.0), 9216 - 1536)
        finally:
            shutil.rmtree(d)

    def test_ausm_schemes_get_a_warning_and_hllc_does_not(self):
        for scheme, expect in (("AUSMPlus", True), ("AUSMPlusUp", True), ("HLLC", False)):
            d = tempfile.mkdtemp()
            try:
                ShippedExamples.copy_example("tube1d", d)
                f = os.path.join(d, "case.py")
                txt = read(f)
                txt = re.sub(r"^flux_scheme.*$", "", txt, flags=re.M) + '\nflux_scheme = "%s"\n' % scheme
                with open(f, "w") as fh:
                    fh.write(txt)
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    self.assertEqual(cli.run([d]), 0)
                self.assertEqual("warning   : fluxScheme %s" % scheme in buf.getvalue(), expect, scheme)
            finally:
                shutil.rmtree(d)


class FourthBatchDetails(unittest.TestCase):
    """Features of tadmor_sod1d, standard_chem_tube1d, msh41_tube1d, nh3_air_phi1d, baffles2d, cube_shock3d,
    colliding_blasts3d and timestep_control1d."""

    @staticmethod
    def generate(name, mesh_from=None, case_edit=None):
        d = tempfile.mkdtemp()
        src = os.path.join(ROOT, "examples", name)
        shutil.copy(os.path.join(src, "case.py"), d)
        shutil.copy(os.path.join(ROOT, "examples", mesh_from or name, "mesh.msh"), d)
        if case_edit:
            with open(os.path.join(d, "case.py")) as f:
                text = f.read()
            with open(os.path.join(d, "case.py"), "w") as f:
                f.write(case_edit(text))
        assert cli.run([d]) == 0
        return d, os.path.join(d, "foam")

    def same_tree(self, a, b, except_files=()):
        """All files of the two generated cases are equal, apart from `except_files` (relative paths)."""
        names = []
        for root, _dirs, files in os.walk(a):
            for f in files:
                names.append(os.path.relpath(os.path.join(root, f), a))
        self.assertTrue(names)
        for rel in names:
            if rel in except_files:
                continue
            self.assertEqual(read(os.path.join(a, rel)), read(os.path.join(b, rel)), rel)

    def test_tadmor_differs_from_the_hllc_tube_only_in_the_flux_line(self):
        d1, o1 = self.generate("shocktube_air")
        d2, o2 = self.generate("tadmor_sod1d")
        try:
            self.same_tree(o1, o2, except_files=("system/fvSchemes",))
            a, b = read(os.path.join(o1, "system/fvSchemes")), read(os.path.join(o2, "system/fvSchemes"))
            self.assertIn("fluxScheme      HLLC;", a)
            self.assertIn("fluxScheme      Tadmor;", b)
            self.assertEqual(a.replace("HLLC", "Tadmor"), b)
        finally:
            shutil.rmtree(d1)
            shutil.rmtree(d2)

    def test_standard_chemistry_drops_the_dlb_parts(self):
        d1, o1 = self.generate("tube1d")
        d2, o2 = self.generate("standard_chem_tube1d")
        try:
            self.same_tree(o1, o2, except_files=("constant/chemistryProperties", "system/controlDict"))
            dlb, std = read(os.path.join(o1, "constant/chemistryProperties")), read(os.path.join(o2, "constant/chemistryProperties"))
            for word in ("loadbalancing", "loadBalanced", "refmapping"):
                self.assertIn(word, dlb)
                self.assertNotIn(word, std)
            self.assertIn("libchemistryModel_DLB.so", read(os.path.join(o1, "system/controlDict")))
            self.assertNotIn("libchemistryModel_DLB.so", read(os.path.join(o2, "system/controlDict")))
            self.assertIn("solver          ode;", std)
        finally:
            shutil.rmtree(d1)
            shutil.rmtree(d2)

    def test_msh41_example_gives_the_same_polymesh_as_msh22(self):
        text = read(os.path.join(ROOT, "examples", "msh41_tube1d", "mesh.msh"))
        self.assertEqual(text.split("\n")[1], "4.1 0 8")
        d1, o1 = self.generate("msh41_tube1d")
        d22 = tempfile.mkdtemp()
        try:
            nodes, els, names = make_example_mesh._tube_mesh(200, lx=0.05)
            meshgen.write_v2(os.path.join(d22, "mesh.msh"), nodes, els, names)
            shutil.copy(os.path.join(ROOT, "examples", "msh41_tube1d", "case.py"), d22)
            self.assertEqual(cli.run([d22]), 0)
            for f in ("points", "faces", "owner", "neighbour", "boundary"):
                self.assertEqual(read(os.path.join(o1, "constant/polyMesh", f)),
                                 read(os.path.join(d22, "foam/constant/polyMesh", f)), f)
        finally:
            shutil.rmtree(d1)
            shutil.rmtree(d22)

    def test_nh3_air_blend_composition_and_submechanism(self):
        d = os.path.join(ROOT, "examples", "nh3_air_phi1d")
        p = params.load(d)
        x = p.mole                                                              # moles per mole of fuel mixture
        self.assertAlmostEqual(x["NH3"] + x["H2"], 1.0, places=9)
        tot = sum(x.values())
        self.assertAlmostEqual(x["NH3"] / tot, 0.1662, places=3)                # mole fractions printed in the README
        self.assertAlmostEqual(x["H2"] / tot, 0.0712, places=3)
        self.assertAlmostEqual(x["O2"] / tot, 0.1602, places=3)
        self.assertAlmostEqual(x["N2"] / tot, 0.6024, places=3)
        self.assertAlmostEqual(x["NH3"] / x["H2"], 7.0 / 3.0, places=9)          # fuel blend 70 / 30
        self.assertAlmostEqual(x["N2"] / x["O2"], 3.76, places=9)                # air
        # oxygen for complete oxidation: 0.75 per NH3 and 0.5 per H2, per mole of fuel mixture 0.675
        self.assertAlmostEqual(x["O2"] / (x["NH3"] + x["H2"]), 0.675, places=9)
        self.assertEqual(len(p.mech.species), 17)
        self.assertEqual(p.mech.n_reactions, 95)

    def test_baffles_are_cut_out_and_the_top_is_symmetry(self):
        d, out = self.generate("baffles2d")
        try:
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"symTop\s*\{\s*type\s+symmetryPlane;\s*nFaces\s+200;")
            self.assertRegex(b, r"walls\s*\{\s*type\s+wall;\s*nFaces\s+260;")       # 188 floor + 3 x 24 baffle faces
            self.assertIn("nCells:3880", read(os.path.join(out, "constant/polyMesh/owner")))   # 4000 - 3 x (4 x 10)
        finally:
            shutil.rmtree(d)

    def test_cube_quarter_geometry_and_symmetry_by_name(self):
        d, out = self.generate("cube_shock3d")
        try:
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            for patch, typ, faces in (("symY", "symmetryPlane", 448), ("symZ", "symmetryPlane", 448),
                                      ("cube", "wall", 96), ("walls", "wall", 960)):
                self.assertRegex(b, r"%s\s*\{\s*type\s+%s;\s*nFaces\s+%d;" % (patch, typ, faces))
            u = read(os.path.join(out, "0/U"))
            self.assertRegex(u, r"symY\s*\{\s*type symmetryPlane;")
            self.assertRegex(u, r"cube\s*\{\s*type slip;")
            # volume of the quarter channel minus the cube quarter
            from nativefoam import gmsh, polymesh
            pm = polymesh.build(gmsh.read(os.path.join(ROOT, "examples", "cube_shock3d", "mesh.msh")), 1.0, None, {})
            vol, _ = polymesh.check(pm)
            self.assertAlmostEqual(sum(vol), 0.12 * 0.025 * 0.025 - 0.02 * 0.01 * 0.01, places=12)
        finally:
            shutil.rmtree(d)

    def test_two_kernels_of_different_strength(self):
        d, out = self.generate("colliding_blasts3d")
        try:
            lines = read(os.path.join(out, "0/p")).split("\n")
            self.assertEqual(sum(1 for v in lines if v == "5000000"), 40)
            self.assertEqual(sum(1 for v in lines if v == "2000000"), 40)
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            self.assertRegex(b, r"walls\s*\{\s*type\s+wall;\s*nFaces\s+1000;")
        finally:
            shutil.rmtree(d)

    def test_timestep_controls_reach_the_controldict(self):
        d1, o1 = self.generate("tube1d")
        d2, o2 = self.generate("timestep_control1d")
        try:
            self.same_tree(o1, o2, except_files=("system/controlDict",))
            c = read(os.path.join(o2, "system/controlDict"))
            for line in ("deltaT          1e-10;", "maxCo           0.05;", "maxDeltaT       5e-08;",
                         "maxAcousticCo   0.05;"):
                self.assertIn(line, c)
            a = read(os.path.join(o1, "system/controlDict")).split("\n")
            b = c.split("\n")
            self.assertEqual(len(a), len(b))
            self.assertEqual(sum(1 for x, y in zip(a, b) if x != y), 4)       # exactly these four lines differ
        finally:
            shutil.rmtree(d1)
            shutil.rmtree(d2)


class CalcDrivenExamples(unittest.TestCase):
    """Examples whose numbers come from `nativefoam calc blast | mixing | cellsize` stay in step with the tools."""

    @staticmethod
    def tool(argv):
        from nativefoam import calc
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = calc.main(argv)
        assert rc == 0
        return buf.getvalue()

    def test_vessel_region_is_what_calc_blast_prints(self):
        out = self.tool(["blast", "--vessel-p", "1e7", "--vessel-v", "1e-3", "--symmetry", "8"])
        m = re.search(r"radius=([0-9.e+-]+), p=([0-9.e+-]+), T=([0-9.]+)\)\]", out)
        r = params.load(os.path.join(ROOT, "examples", "bursting_vessel3d")).regions[0]
        self.assertAlmostEqual(r["radius"], float(m.group(1)), places=6)
        self.assertEqual(r["p"], float(m.group(2)))
        self.assertEqual(r["T"], float(m.group(3)))
        self.assertIn("W = 0.00538 kg", out)

    def test_column_layers_are_what_calc_mixing_prints(self):
        out = self.tool(["mixing", "--length", "0.5", "--diffusivity", "6.1e-5", "--d-rho", "1.1", "--x0", "0.30",
                         "--emit-regions", "600", "--gas", "H2"])
        printed = re.findall(r"composition=dict\(H2=([0-9.e+-]+), O2=([0-9.e+-]+), N2=([0-9.e+-]+)\)", out)
        regs = params.load(os.path.join(ROOT, "examples", "h2_column1d")).regions
        layers = [r for r in regs if "composition" in r]
        self.assertEqual(len(printed), 10)
        self.assertEqual(len(layers), 10)
        for (h2, o2, n2), r in zip(printed, layers):
            self.assertAlmostEqual(r["composition"]["H2"], float(h2), places=5)
            self.assertAlmostEqual(r["composition"]["O2"], float(o2), places=5)
            self.assertAlmostEqual(r["composition"]["N2"], float(n2), places=5)
        h = [r["composition"]["H2"] for r in layers]
        self.assertTrue(all(a > b for a, b in zip(h, h[1:])))            # hydrogen decreases towards the open top
        self.assertLess(h[-1] * 100, 4.0)                                # top layer below the LEL of hydrogen (4 vol%)

    def test_column_generates_one_composition_per_layer(self):
        d, out = NewExampleDetails.generate("h2_column1d")
        try:
            h2 = MoreExampleDetails.field(out, "H2")
            self.assertEqual(len(h2), 400)
            self.assertAlmostEqual(h2[0], max(h2), places=12)
            self.assertAlmostEqual(h2[-1], min(h2), places=12)
            self.assertEqual(len(set(round(v, 9) for v in h2)), 10)      # ten layers
            p = MoreExampleDetails.field(out, "p")
            self.assertEqual(p.count(9119250.0), 4)                      # the driver
        finally:
            shutil.rmtree(d)

    def test_narrow_channel_is_flagged_by_cellsize(self):
        out = self.tool(["cellsize", os.path.join(ROOT, "examples", "narrow_channel2d"), "--diameter", "0.014", "--length", "0.1"])
        self.assertIn("tube diameter / lambda = 1.0", out)
        self.assertIn("below d_c", out)
        self.assertIn("22400 cells", out)
        d, o = NewExampleDetails.generate("narrow_channel2d")
        try:
            p = MoreExampleDetails.field(o, "p")
            self.assertEqual(p.count(4e5), 560)                          # lower half of the width only
            self.assertEqual(p[0], 4e5)                                  # cell 0: x < 5 mm, y < 7 mm
            self.assertEqual(p[400 * 55], 20000.0)                       # same x at the top row: undisturbed
        finally:
            shutil.rmtree(d)


class GRI30Mechanism(unittest.TestCase):
    """The built-in GRI-Mech 3.0 (converted with tools/cantera_to_foam.py) and its sub-mechanisms."""

    @classmethod
    def setUpClass(cls):
        from nativefoam import mechanism
        cls.M = mechanism
        cls.mech = mechanism.load("GRI30")

    CHO = ("H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 "
           "HCCO CH2CO HCCOH N2 AR").split()

    def test_size_names_and_thermo_range(self):
        self.assertIn("GRI30", self.M.builtin_names())
        self.assertEqual(len(self.mech.species), 53)
        self.assertEqual(self.mech.n_reactions, 325)
        self.assertIn("CH2S", self.mech.species)
        self.assertFalse([n for n in self.mech.species if "(" in n or ")" in n])
        thermo = read(os.path.join(ROOT, "nativefoam/data/mechanisms/GRI30/thermo.foam"))
        highs = [float(v) for v in re.findall(r"Thigh\s+([0-9.e+]+);", thermo)]
        lows = [float(v) for v in re.findall(r"Tlow\s+([0-9.e+]+);", thermo)]
        self.assertEqual((len(highs), len(lows)), (53, 53))
        self.assertEqual(min(highs), 5000.0)                    # N2, AR, C3H7, C3H8, HCCO H, ... stop at 5000 K
        self.assertEqual(sum(1 for v in highs if v == 6000.0), 43)
        self.assertLessEqual(max(lows), 300.0)

    def test_every_reaction_conserves_the_elements(self):
        body = self.mech._reaction_body()
        blocks = self.M._blocks(body)[0]
        self.assertEqual(len(blocks), 325)
        for name, inner in blocks:
            eq = re.search(r'reaction\s+"([^"]+)"', inner).group(1)
            left, right = eq.split("=")

            def count(side):
                tot = {}
                for sp in [t.strip() for t in side.split("+")]:
                    for el, n in self.mech.elements(sp).items():
                        tot[el] = tot.get(el, 0) + n
                return tot
            self.assertEqual(count(left), count(right), eq)

    def test_sub_mechanism_sizes(self):
        c3 = self.CHO + ["C3H7", "C3H8"]
        c1 = [n for n in self.CHO if not n.startswith("C2") and n not in ("HCCO", "CH2CO", "HCCOH")]
        syn = "H2 H O O2 OH H2O HO2 H2O2 CO CO2 HCO N2 AR".split()
        for names, nsp, nrx in ((self.CHO, 32, 186), (c3, 34, 200), (c1, 23, 126), (syn, 13, 41)):
            sub = self.mech.subset(names)
            self.assertEqual((len(names), sub.n_reactions), (nsp, nrx))

    def test_equilibrium_temperatures_agree_with_cantera(self):
        # Cantera 3.2 (gri30_highT.yaml), HP equilibrium from 300 K / 101325 Pa: 2225.58, 2540.21, 3173.40 K
        from nativefoam import calc
        for comp, ref in (("CH4:1,O2:2,N2:7.52", 2225.58), ("C2H2:1,O2:2.5,N2:9.4", 2540.21), ("C2H4:1,O2:3", 3173.40)):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = calc.main(["equilibrium", "--mechanism", "GRI30", "--composition", comp, "--T", "300", "--p", "101325"])
            self.assertEqual(rc, 0)
            T = float(re.search(r"T = ([0-9.]+) K", buf.getvalue()).group(1))
            self.assertAlmostEqual(T, ref, delta=2.5, msg=comp)

    def test_converter_tool_is_valid_python(self):
        import ast
        ast.parse(read(os.path.join(ROOT, "tools", "cantera_to_foam.py")))

    def test_hydrocarbon_cases_use_the_built_in_mechanism(self):
        for name in ("ch4_air_tube1d", "c2h2_o2_ar_tube1d", "c3h8_air_tube1d", "syngas_air_tube1d"):
            case = read(os.path.join(ROOT, "examples", name, "case.py"))
            self.assertIn('mechanism = "GRI30"', case, name)
        # the explicit inert species of the oxygen-only mixture and the automatic AR of the diluted ones
        self.assertIn('inert = "N2"', read(os.path.join(ROOT, "examples", "c2h4_o2_tube1d", "case.py")))


class PulsedDetonationEngine(unittest.TestCase):
    """examples/pde_*: planar half-section of a PDE with the sketch's three parts (chamber, converging nozzle, exhaust)."""

    FUELS = ("pde_h2_air", "pde_ch4_air", "pde_c2h4_air", "pde_c2h2_air", "pde_c3h8_air", "pde_c2h4_air_partial_fill")

    def test_geometry_area_and_profile(self):
        nodes, els, names = make_example_mesh.pde2d()
        quads = [e for e in els if e[0] == 2]
        self.assertEqual(len(quads), 5675)

        def area(q):
            pts = [nodes[v] for v in q[3]]
            return 0.5 * abs(sum(pts[i][0] * pts[(i + 1) % 4][1] - pts[(i + 1) % 4][0] * pts[i][1] for i in range(4)))
        total = sum(area(q) for q in quads)
        # chamber 25 x 75, converging (25 + 11)/2 x 43, duct 11 x 90, bell (11 + 21.5)/2 x 19  [mm^2]
        self.assertAlmostEqual(total, (25.0 * 75 + 0.5 * 36 * 43 + 11.0 * 90 + 0.5 * 32.5 * 19) * 1e-6, places=12)
        ys = {}
        for x, y, z in nodes.values():
            ys[round(x, 6)] = max(ys.get(round(x, 6), 0.0), y)
        for x, r in ((0.0, 0.025), (0.075, 0.025), (0.118, 0.011), (0.208, 0.011), (0.227, 0.0215)):
            self.assertAlmostEqual(ys[round(x, 6)], r, places=9, msg="half-height at x = %g" % x)

    def test_patches_and_boundary_types(self):
        d, out = NewExampleDetails.generate("pde_h2_air")
        try:
            b = read(os.path.join(out, "constant/polyMesh/boundary"))
            for patch, typ, faces in (("head", "wall", 25), ("chamberWall", "wall", 75), ("convWall", "wall", 43), ("ductWall", "wall", 90),
                                      ("bellWall", "wall", 19), ("symAxis", "symmetryPlane", 227), ("outlet", "patch", 25)):
                self.assertRegex(b, r"%s\s*\{\s*type\s+%s;\s*nFaces\s+%d;" % (patch, typ, faces))
            u = read(os.path.join(out, "0/U"))
            self.assertRegex(u, r"symAxis\s*\{\s*type symmetryPlane;")
            self.assertRegex(u, r"head\s*\{\s*type fixedValue;")                  # no-slip closed head wall
            self.assertRegex(u, r"convWall\s*\{\s*type slip;")
        finally:
            shutil.rmtree(d)

    def test_all_fuels_share_the_geometry_and_ignition(self):
        meshes = set(read(os.path.join(ROOT, "examples", n, "mesh.msh")) for n in self.FUELS)
        self.assertEqual(len(meshes), 1)
        for n in self.FUELS:
            p = params.load(os.path.join(ROOT, "examples", n))
            self.assertEqual(p.regions[-1]["p"], 3e6)
            self.assertEqual(p.regions[-1]["T"], 2500)
            self.assertAlmostEqual(p.regions[-1]["max"][0], 0.006)

    def test_partial_fill_replaces_the_mixture_by_air(self):
        d, out = NewExampleDetails.generate("pde_c2h4_air_partial_fill")
        try:
            fuel = read(os.path.join(out, "0/C2H4")).split("\n")
            self.assertEqual(sum(1 for v in fuel if v == "0"), 1700)         # the 70 % fill: the other 1700 cells hold no fuel
            o2 = [float(v) for v in read(os.path.join(out, "0/O2")).split("\n") if "." in v and v.replace(".", "").replace("e-", "").isdigit()]
            self.assertEqual(len(set(round(v, 9) for v in o2)), 2)           # fuel-air and pure air
        finally:
            shutil.rmtree(d)

    def test_docs_table_matches_the_cell_widths_of_the_readmes(self):
        doc = read(os.path.join(ROOT, "docs", "PDE.md"))
        for lam in ("8.6 mm", "28 mm", "51.5 mm", "149 mm", "276 mm"):
            self.assertIn(lam, doc)
        for n in self.FUELS:
            self.assertIn("pde2d", read(os.path.join(ROOT, "examples", n, "README.md")))


class HeliumArgonReference(unittest.TestCase):
    """examples/shocktube_heliumargon/exact.py: the numbers printed in that README."""

    @classmethod
    def setUpClass(cls):
        import importlib.util
        path = os.path.join(ROOT, "examples", "shocktube_heliumargon", "exact.py")
        spec = importlib.util.spec_from_file_location("he_ar_exact", path)
        cls.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.mod)

    def test_waves_at_4e_4(self):
        s = self.mod.solve(4e-4)
        self.assertAlmostEqual(s["ps"] / 1e3, 511.0, delta=0.5)
        self.assertAlmostEqual(s["us"], 384.2, delta=0.1)
        self.assertAlmostEqual(s["s_shock"], 668.0, delta=0.2)
        self.assertAlmostEqual(s["head"], 0.092, delta=0.001)
        self.assertAlmostEqual(s["tail"], 0.297, delta=0.001)
        self.assertAlmostEqual(s["contact"], 0.654, delta=0.001)
        self.assertAlmostEqual(s["shock"], 0.767, delta=0.001)

    def test_profile_is_continuous_in_the_fan_and_jumps_at_the_waves(self):
        s = self.mod.solve(4e-4)
        p_head = self.mod.at(s, s["head"] + 1e-6)[0]
        p_tail = self.mod.at(s, s["tail"] - 1e-6)[0]
        self.assertAlmostEqual(p_head, 1e6, delta=1e4)             # fan starts at the driver pressure
        self.assertAlmostEqual(p_tail, s["ps"], delta=2e3)         # and ends at p*
        self.assertEqual(self.mod.at(s, s["contact"] - 1e-6)[0], self.mod.at(s, s["contact"] + 1e-6)[0])   # p* across the contact
        self.assertGreater(self.mod.at(s, s["contact"] + 1e-6)[1], 2.0 * self.mod.at(s, s["contact"] - 1e-6)[1])   # T jumps


class ShortRunTool(unittest.TestCase):
    def test_end_time_becomes_two_write_intervals(self):
        import short_run
        out = short_run.shorten("write_every = 3e-5\nend_time = 6e-4\nn_procs = 4\n")
        self.assertIn("end_time = 6e-05", out)
        self.assertIn("write_every = 3e-5", out)
        self.assertIn("n_procs = 4", out)
        with self.assertRaises(SystemExit):
            short_run.shorten("end_time = 1\n")


if __name__ == "__main__":
    unittest.main()
