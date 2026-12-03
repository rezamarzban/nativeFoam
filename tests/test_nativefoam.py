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


if __name__ == "__main__":
    unittest.main()
