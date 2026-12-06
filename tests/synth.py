"""Synthetic 'results' for testing the post-processing tools without running OpenFOAM:
a front travelling in +x at constant speed, with pressure/temperature/density/velocity/species fields."""
import math
import os
import shutil
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from nativefoam import cli, foamio   # noqa: E402


def write_field(path, name, values, cls="volScalarField"):
    vec = cls == "volVectorField"
    with open(path, "w") as f:
        f.write("FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n\n"
                % (cls, name))
        f.write("dimensions [0 0 0 0 0 0 0];\n\ninternalField nonuniform List<%s>\n%d\n(\n"
                % ("vector" if vec else "scalar", len(values)))
        for v in values:
            f.write(("(%.9g %.9g %.9g)\n" % v) if vec else ("%.9g\n" % v))
        f.write(")\n;\n\nboundaryField\n{\n}\n")


def make(example_dir, out_dir, speed=1900.0, x0=0.01, times=(0.0, 5e-6, 1e-5, 1.5e-5, 2e-5, 2.5e-5, 3e-5),
         width=0.004, species=("H2", "O2", "N2", "H2O")):
    """Generate the case from `example_dir` into out_dir, then add result directories."""
    if os.path.exists(out_dir):
        shutil.rmtree(out_dir)
    cli.run([example_dir, "-o", out_dir, "--force"])
    case = foamio.Case(out_dir)
    cen = case.centres
    n = case.n_cells
    for t in times:
        d = os.path.join(out_dir, ("%g" % t) if t > 0 else "0")
        os.makedirs(d, exist_ok=True)
        xf = x0 + speed * t
        p, T, rho, U, qd, Y = [], [], [], [], [], dict((s, []) for s in species)
        for c in cen:
            behind = (xf - width) < c[0] <= xf
            inside = c[0] <= xf - width
            p.append(3.0e6 if behind else (1.2e6 if inside else 101325.0))
            T.append(2800.0 if behind else (2500.0 if inside else 300.0))
            rho.append(1.5 if behind else (1.0 if inside else 0.85))
            U.append((880.0 if behind else 0.0, 0.0, 0.0))
            qd.append(5e9 if behind else 0.0)
            burnt = 1.0 if (behind or inside) else 0.0
            Y["H2"].append(0.0285 * (1 - burnt))
            Y["O2"].append(0.226 * (1 - burnt))
            Y["H2O"].append(0.2546 * burnt)
            Y["N2"].append(0.745)
        write_field(os.path.join(d, "p"), "p", p)
        write_field(os.path.join(d, "T"), "T", T)
        write_field(os.path.join(d, "rho"), "rho", rho)
        write_field(os.path.join(d, "U"), "U", U, "volVectorField")
        write_field(os.path.join(d, "Qdot"), "Qdot", qd)
        write_field(os.path.join(d, "magGradrho"), "magGradrho", [abs(p[i] - p[max(0, i - 1)]) for i in range(n)])
        for s in species:
            write_field(os.path.join(d, s), s, Y[s])
    return out_dir
