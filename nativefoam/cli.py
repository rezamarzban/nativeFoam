"""Command line interface:  nativefoam CASE [-o OUTDIR] [--force] [--info]"""
import argparse
import os
import sys
import time

from . import NativeFoamError, __version__
from . import params, gmsh, polymesh, polymesh_io, casegen

PATCH_TYPE = {"wall": "wall", "slip": "wall", "symmetry": "symmetryPlane",
              "empty": "empty", "inlet": "patch", "outlet": "patch",
              "pressureOutlet": "patch"}


def build_parser():
    ap = argparse.ArgumentParser(
        prog="nativefoam",
        description="Create OpenFOAM-8 input files (detonationFoam profile) from "
                    "one parameter file (case.py) and one Gmsh mesh.",
        epilog="Other tools:  nativefoam calc ...   (mixture, equilibrium, cj, znd, ignition, budget, cellsize, blast, bleve, mixing, flammability, vce)\n"
               "              nativefoam post ...   (info, history, front, probe, profile, integrals, csv)\n"
               "              nativefoam gif ...    (animated GIF of a field)",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", help="case directory (containing case.py) or the "
                                 "path of a parameter file")
    ap.add_argument("-o", "--output", help="output directory (default: <case dir>/foam)")
    ap.add_argument("-f", "--force", action="store_true",
                    help="overwrite an existing output directory")
    ap.add_argument("-n", "--info", action="store_true",
                    help="read and check everything, print a summary, write nothing")
    ap.add_argument("--version", action="version", version="nativeFoam " + __version__)
    return ap


def run(argv=None):
    args = build_parser().parse_args(argv)
    p = params.load(args.case)
    out = args.output or os.path.join(p.case_dir, "foam")

    t0 = time.time()
    print("nativeFoam %s" % __version__)
    for note in p.mech.notes:
        print(note)
    print("state     : p = %g Pa  T = %g K  inert = %s" % (p.pressure, p.temperature, p.inert))
    print("mesh      : %s  (scale %g)" % (p.mesh_path, p.scale))
    gm = gmsh.read(p.mesh_path)
    overrides = dict((n, PATCH_TYPE[b["type"]]) for n, b in p.boundaries.items())
    pm = polymesh.build(gm, p.scale, p.thickness, overrides)
    polymesh.check(pm)
    for n in p.boundaries:
        if n not in [q[0] for q in pm.patches]:
            raise NativeFoamError("boundaries: the mesh has no patch '%s' (patches: %s)"
                                  % (n, ", ".join(q[0] for q in pm.patches)))
    xs = [q[0] for q in pm.points]
    ys = [q[1] for q in pm.points]
    zs = [q[2] for q in pm.points]
    print("            %d cells, %d points, %d faces (%d internal)%s"
          % (pm.n_cells, len(pm.points), len(pm.faces), len(pm.neighbour),
             ", 2-D (extruded, 'empty' front/back)" if pm.is_2d else ""))
    print("            bounding box [m]: x %.4g..%.4g  y %.4g..%.4g  z %.4g..%.4g"
          % (min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)))
    for name, typ, start, n in pm.patches:
        print("            patch %-16s %-14s %d faces" % (name, typ, n))
    for note in pm.notes:
        print("            " + note)
    problems = polymesh_io.verify(pm)
    if problems:
        raise NativeFoamError("internal polyMesh check failed: " + "; ".join(problems))

    if args.info:
        print("(--info: nothing written)")
        return 0
    for line in casegen.generate(p, pm, out, args.force):
        print(line)
    print("written to %s  (%.1f s)" % (out, time.time() - t0))
    print("next: cd %s && detonationFoam_V2.0" % out)
    return 0


SUBCOMMANDS = ("calc", "post", "gif")


def main(argv=None):
    try:                                   # 'nativefoam post ... | head' must not print a traceback
        import signal
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    except (ImportError, AttributeError, ValueError):
        pass
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in SUBCOMMANDS and not os.path.isfile(os.path.join(argv[0], "case.py")):
        name, rest = argv[0], argv[1:]
        mod = __import__("nativefoam." + {"calc": "calc", "post": "post", "gif": "animate"}[name],
                         fromlist=["main"])
        return mod.main(rest)
    try:
        return run(argv)
    except NativeFoamError as e:
        print("nativefoam: error: %s" % e, file=sys.stderr)
        return 2
