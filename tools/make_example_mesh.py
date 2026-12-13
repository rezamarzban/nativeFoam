"""Writes the Gmsh meshes of the shipped examples (MSH 2.2 ASCII, pure standard library).

    python3 tools/make_example_mesh.py            # rewrites every examples/*/mesh.msh

These are *demonstration* meshes made without Gmsh itself.  For your own cases build
the geometry in Gmsh and export 'MSH version 2 ASCII' (or 4.1 ASCII) with physical
groups: one per boundary patch (its name becomes the patch name) and one for the volume.
"""
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "tests"))
import meshgen          # noqa: E402

EX = os.path.join(here, "..", "examples")


# ------------------------------------------------------------------ generic
def structured2d(nx, ny, x0, y0, dx, dy, keep, classify):
    """Quad mesh on an nx*ny lattice; cells where keep(xc, yc) is False are left out.
    classify(xm, ym, side) -> patch name for a boundary edge ('x-', 'x+', 'y-', 'y+')."""
    def nid(i, j):
        return 1 + i + (nx + 1) * j
    cells = [(i, j) for j in range(ny) for i in range(nx)
             if keep(x0 + (i + .5) * dx, y0 + (j + .5) * dy)]
    cset = set(cells)
    used, els, names, tags = set(), [], {}, {}

    def tag(name):
        if name not in tags:
            tags[name] = len(tags) + 1
            names[(1, tags[name])] = name
        return tags[name]
    for i, j in cells:
        q = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
        used.update(q)
        els.append((2, 3, 9, q))
        sides = (("y-", (i, j - 1), (q[0], q[1]), (i + .5, j)),
                 ("x+", (i + 1, j), (q[1], q[2]), (i + 1, j + .5)),
                 ("y+", (i, j + 1), (q[2], q[3]), (i + .5, j + 1)),
                 ("x-", (i - 1, j), (q[3], q[0]), (i, j + .5)))
        for side, nb, edge, (u, v) in sides:
            if nb not in cset:
                els.append((1, 1, tag(classify(x0 + u * dx, y0 + v * dy, side)), list(edge)))
    names[(2, 9)] = "domain"
    nodes = {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            if nid(i, j) in used:
                nodes[nid(i, j)] = (x0 + i * dx, y0 + j * dy, 0.0)
    return nodes, els, names


def structured3d(nx, ny, nz, dx, dy, dz, classify):
    """Hex mesh of a box from the origin; classify(side) -> patch name for 'x-','x+','y-',..."""
    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)
    nodes = dict((nid(i, j, k), (i * dx, j * dy, k * dz))
                 for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1))
    els, names, tags = [], {}, {}

    def tag(name):
        if name not in tags:
            tags[name] = len(tags) + 1
            names[(2, tags[name])] = name
        return tags[name]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                els.append((3, 5, 9, [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k),
                                      nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1),
                                      nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]))
    for k in range(nz):
        for j in range(ny):
            els.append((2, 3, tag(classify("x-")), [nid(0, j, k), nid(0, j + 1, k), nid(0, j + 1, k + 1), nid(0, j, k + 1)]))
            els.append((2, 3, tag(classify("x+")), [nid(nx, j, k), nid(nx, j + 1, k), nid(nx, j + 1, k + 1), nid(nx, j, k + 1)]))
    for k in range(nz):
        for i in range(nx):
            els.append((2, 3, tag(classify("y-")), [nid(i, 0, k), nid(i + 1, 0, k), nid(i + 1, 0, k + 1), nid(i, 0, k + 1)]))
            els.append((2, 3, tag(classify("y+")), [nid(i, ny, k), nid(i + 1, ny, k), nid(i + 1, ny, k + 1), nid(i, ny, k + 1)]))
    for j in range(ny):
        for i in range(nx):
            els.append((2, 3, tag(classify("z-")), [nid(i, j, 0), nid(i + 1, j, 0), nid(i + 1, j + 1, 0), nid(i, j + 1, 0)]))
            els.append((2, 3, tag(classify("z+")), [nid(i, j, nz), nid(i + 1, j, nz), nid(i + 1, j + 1, nz), nid(i, j + 1, nz)]))
    names[(3, 9)] = "domain"
    return nodes, els, names


# ----------------------------------------------------------------- examples
def tube(nx, lx=0.1, ly=0.01, lz=0.02):
    """1-D tube as one row of hex cells (x: nx cells; y 0..ly, z -lz/2..lz/2: one cell each).
    Physical surfaces: inlet (x=0), outlet (x=lx), walls (y faces), frontAndBack (z faces)."""
    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + 2 * k)
    nodes = {}
    for k in range(2):
        for j in range(2):
            for i in range(nx + 1):
                nodes[nid(i, j, k)] = (lx * i / nx, ly * j, -lz / 2 + lz * k)
    els = []
    for i in range(nx):
        els.append((3, 5, 9, [nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
                              nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)]))
        els.append((2, 3, 3, [nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 0, 1), nid(i, 0, 1)]))  # y=0
        els.append((2, 3, 3, [nid(i, 1, 0), nid(i + 1, 1, 0), nid(i + 1, 1, 1), nid(i, 1, 1)]))  # y=ly
        els.append((2, 3, 4, [nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0)]))  # z-
        els.append((2, 3, 4, [nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)]))  # z+
    els.append((2, 3, 1, [nid(0, 0, 0), nid(0, 1, 0), nid(0, 1, 1), nid(0, 0, 1)]))
    els.append((2, 3, 2, [nid(nx, 0, 0), nid(nx, 1, 0), nid(nx, 1, 1), nid(nx, 0, 1)]))
    return nodes, els


def channel2d(nx=400, ny=40, lx=0.1, ly=0.01):
    """Planar 2-D channel: patches inlet (x=0), outlet (x=lx), walls (y=0 and y=ly)."""
    def classify(x, y, side):
        return {"x-": "inlet", "x+": "outlet"}.get(side, "walls")
    return structured2d(nx, ny, 0.0, 0.0, lx / nx, ly / ny, lambda x, y: True, classify)


def diffraction2d(h=0.5):
    """Sudden expansion, coordinates in MILLIMETRES, cell size h mm.
    Channel x 0..20, y 0..10; chamber x 20..60, y -20..30.  Patches: inlet, outlet, walls."""
    n_x, n_y = int(round(60 / h)), int(round(50 / h))

    def keep(x, y):
        return x > 20.0 or 0.0 < y < 10.0

    def classify(x, y, side):
        if side == "x-" and x < 1e-9:
            return "inlet"
        if side == "x+" and x > 60.0 - 1e-9:
            return "outlet"
        return "walls"
    return structured2d(n_x, n_y, 0.0, -20.0, h, h, keep, classify)


def blast3d(n=20, size=0.05):
    """Octant (0..size)^3 for a spherical blast: symmetry planes xmin/ymin/zmin, open sides outlet."""
    d = size / n
    return structured3d(n, n, n, d, d, d, lambda s: {"x-": "xmin", "y-": "ymin", "z-": "zmin"}.get(s, "outlet"))


def step2d(nx=120, ny=40, lx=0.3, ly=0.1, step_x=0.06, step_h=0.02):
    """Forward-facing step (metres): channel lx x ly, step of height step_h from x = step_x to the outlet.
    Patches: inlet (x=0), outlet (x=lx), walls (top, bottom, step faces)."""
    def keep(x, y):
        return not (x > step_x and y < step_h)

    def classify(x, y, side):
        if side == "x-" and x < 1e-9:
            return "inlet"
        if side == "x+" and x > lx - 1e-9:
            return "outlet"
        return "walls"
    return structured2d(nx, ny, 0.0, 0.0, lx / nx, ly / ny, keep, classify)


def blast2d(n=50, size=0.05):
    """Quadrant (0..size)^2 for a circular blast: symmetry lines xmin/ymin, open sides outlet."""
    d = size / n

    def classify(x, y, side):
        return {"x-": "xmin", "y-": "ymin"}.get(side, "outlet")
    return structured2d(n, n, 0.0, 0.0, d, d, lambda x, y: True, classify)


def cylinder_tube3d(nx=40, ny=10, nz=10, d=0.002):
    """3-D hex tube nx*d long with a ny*d x nz*d cross-section (axis along x at y = z = ny*d/2).
    Patches: inlet (x=0), outlet (x=nx*d), walls (the four side faces)."""
    def classify(side):
        return {"x-": "inlet", "x+": "outlet"}.get(side, "walls")
    return structured3d(nx, ny, nz, d, d, d, classify)


def tet_blast3d(n=12, size=0.05):
    """Unstructured-type tetrahedral mesh of the octant (0..size)^3: every hex of an n^3 lattice is split into
    six tets (Kuhn split, conforming).  Boundary triangles are tagged by position: symmetry planes
    xmin/ymin/zmin, the other three faces 'outlet'."""
    d = size / n

    def nid(i, j, k):
        return 1 + i + (n + 1) * (j + (n + 1) * k)
    nodes = dict((nid(i, j, k), (i * d, j * d, k * d))
                 for k in range(n + 1) for j in range(n + 1) for i in range(n + 1))
    split = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]
    tets = []
    for k in range(n):
        for j in range(n):
            for i in range(n):
                h = [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                     nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
                for t in split:
                    tets.append([h[a] for a in t])
    count, face = {}, {}
    for t in tets:
        for f in ((t[0], t[1], t[2]), (t[0], t[1], t[3]), (t[0], t[2], t[3]), (t[1], t[2], t[3])):
            key = tuple(sorted(f))
            count[key] = count.get(key, 0) + 1
            face[key] = f
    names, tags, els = {}, {}, []

    def tag(name):
        if name not in tags:
            tags[name] = len(tags) + 1
            names[(2, tags[name])] = name
        return tags[name]
    for t in tets:
        els.append((3, 4, 9, t))
    for key in sorted(count):
        if count[key] != 1:
            continue
        xyz = [nodes[v] for v in key]
        patch = "outlet"
        for axis, name in ((0, "xmin"), (1, "ymin"), (2, "zmin")):
            if all(abs(c[axis]) < 1e-12 for c in xyz):
                patch = name
        els.append((2, 2, tag(patch), list(face[key])))
    names[(3, 9)] = "domain"
    return nodes, els, names


# ------------------------------------------------- non-uniform / triangle / mixed meshes
def lattice2d(xs, ys, keep, classify, tri=False):
    """Quad (or, with tri=True, triangle) mesh on the lattice xs x ys (lists of node coordinates, so the
    spacing may vary); cells whose centre fails keep(xc, yc) are left out.
    classify(xm, ym, side) -> patch name of a boundary edge ('x-', 'x+', 'y-', 'y+').
    The triangles are the two halves of each quad cut along its (0,0)-(1,1) diagonal."""
    nx, ny = len(xs) - 1, len(ys) - 1

    def nid(i, j):
        return 1 + i + (nx + 1) * j
    cells = [(i, j) for j in range(ny) for i in range(nx)
             if keep(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1]))]
    cset = set(cells)
    used, els, names, tags = set(), [], {}, {}

    def tag(name):
        if name not in tags:
            tags[name] = len(tags) + 1
            names[(1, tags[name])] = name
        return tags[name]
    for i, j in cells:
        q = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
        used.update(q)
        if tri:
            els.append((2, 2, 9, [q[0], q[1], q[2]]))
            els.append((2, 2, 9, [q[0], q[2], q[3]]))
        else:
            els.append((2, 3, 9, q))
        sides = (("y-", (i, j - 1), (q[0], q[1]), 0.5 * (xs[i] + xs[i + 1]), ys[j]),
                 ("x+", (i + 1, j), (q[1], q[2]), xs[i + 1], 0.5 * (ys[j] + ys[j + 1])),
                 ("y+", (i, j + 1), (q[2], q[3]), 0.5 * (xs[i] + xs[i + 1]), ys[j + 1]),
                 ("x-", (i - 1, j), (q[3], q[0]), xs[i], 0.5 * (ys[j] + ys[j + 1])))
        for side, nb, edge, xm, ym in sides:
            if nb not in cset:
                els.append((1, 1, tag(classify(xm, ym, side)), list(edge)))
    names[(2, 9)] = "domain"
    nodes = {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            if nid(i, j) in used:
                nodes[nid(i, j)] = (xs[i], ys[j], 0.0)
    return nodes, els, names


def _uniform(n, length, start=0.0):
    return [start + length * i / n for i in range(n + 1)]


def riemann2d(n=80, size=1.0):
    """Unit square for the four-quadrant Riemann problem: all four sides open (west, east, south, north)."""
    def classify(x, y, side):
        return {"x-": "west", "x+": "east", "y-": "south", "y+": "north"}[side]
    xs = _uniform(n, size)
    return lattice2d(xs, xs, lambda x, y: True, classify)


def flatplate2d(nx=60, ny=40, lx=0.12, plate_x=0.02, dy1=4e-5, ratio=1.085):
    """Supersonic flat plate: x uniform (lx / nx), y geometrically graded from dy1 with the given ratio.
    Patches: inlet (x=0), outlet (x=lx), top, symLead (bottom, x < plate_x), plate (bottom, x >= plate_x)."""
    ys = [0.0]
    for j in range(ny):
        ys.append(ys[-1] + dy1 * ratio ** j)

    def classify(x, y, side):
        if side == "x-":
            return "inlet"
        if side == "x+":
            return "outlet"
        if side == "y+":
            return "top"
        return "symLead" if x < plate_x else "plate"
    return lattice2d(_uniform(nx, lx), ys, lambda x, y: True, classify)


def shock_block2d(nx=80, ny=40, h=0.0025, block=(0.06, 0.04, 0.08, 0.06)):
    """TRIANGLE mesh (each square of size h is cut into two triangles) of a 200 x 100 mm channel with a square
    block (x0, y0, x1, y1 in metres) removed.  Patches: inlet, outlet, walls (top, bottom), block."""
    x0, y0, x1, y1 = block

    def keep(x, y):
        return not (x0 < x < x1 and y0 < y < y1)

    def classify(x, y, side):
        if side == "x-":
            return "inlet"
        if side == "x+":
            return "outlet"
        if x0 - 1e-9 <= x <= x1 + 1e-9 and y0 - 1e-9 <= y <= y1 + 1e-9:
            return "block"
        return "walls"
    return lattice2d(_uniform(nx, nx * h), _uniform(ny, ny * h), keep, classify, tri=True)


def jet2d(nx=120, ny=60, d=0.0005, half_width=0.0025):
    """Half of a planar jet (symmetry axis y = 0): domain 60 x 30 mm.  Left side: nozzle exit `inlet` for
    y < half_width, `nozzlewall` above it.  Bottom: axis.  Top and right: ambient."""
    def classify(x, y, side):
        if side == "x-":
            return "inlet" if y < half_width else "nozzlewall"
        if side == "y-":
            return "axis"
        return "ambient"
    return lattice2d(_uniform(nx, nx * d), _uniform(ny, ny * d), lambda x, y: True, classify)


def shock_bubble2d(nx=200, ny=40, h=0.001):
    """Half of a 200 x 80 mm channel (symmetry axis y = 0): 1 mm squares.  Patches: inlet, outlet, symAxis, walls."""
    def classify(x, y, side):
        return {"x-": "inlet", "x+": "outlet", "y-": "symAxis", "y+": "walls"}[side]
    return lattice2d(_uniform(nx, nx * h), _uniform(ny, ny * h), lambda x, y: True, classify)


def viscous_shocktube2d(nx=100, ny=30, lx=0.2, dy1=5e-5, ratio=1.12):
    """Half of a shock tube (symmetry axis y = 0), 2 mm cells along x; y cells GRADED towards the wall at the top:
    dy1 at the wall, growing by `ratio` towards the axis.  Patches: inlet, outlet, symAxis, tubewall."""
    sp = [dy1 * ratio ** (ny - 1 - j) for j in range(ny)]
    ys = [0.0]
    for d in sp:
        ys.append(ys[-1] + d)

    def classify(x, y, side):
        return {"x-": "inlet", "x+": "outlet", "y-": "symAxis", "y+": "tubewall"}[side]
    return lattice2d(_uniform(nx, lx), ys, lambda x, y: True, classify)


def ramp2d(nx, ny, lx, height, x0, angle):
    """Channel of height `height` whose floor turns upwards by `angle` degrees at x = x0 (a compression ramp).
    The quad lattice is sheared in y: y' = r(x) + y (height - r(x)) / height with r(x) = max(0, x - x0) tan(angle).
    Patches: inlet, outlet, floor (x < x0), ramp (x >= x0), top."""
    import math
    t = math.tan(math.radians(angle))

    def classify(x, y, side):
        if side == "x-":
            return "inlet"
        if side == "x+":
            return "outlet"
        if side == "y+":
            return "top"
        return "floor" if x < x0 else "ramp"
    nodes, els, names = lattice2d(_uniform(nx, lx), _uniform(ny, height), lambda x, y: True, classify)
    for k, (x, y, z) in list(nodes.items()):
        r = max(0.0, x - x0) * t
        nodes[k] = (x, r + y * (height - r) / height, z)
    return nodes, els, names


def pde2d(h=0.001, L1=0.075, Lc=0.043, Ld=0.090, Lb=0.019, R1=0.025, R2=0.011, R3=0.0215, ny=25):
    """Planar half-section of a pulsed detonation engine (symmetry line at y = 0, mirror it for the full section): detonation
    chamber (half-height R1, length L1), converging nozzle (length Lc, to R2), exhaust duct (half-height R2, length Ld) and a flared
    bell (length Lb, to R3).  Lattice of h-long, ny-high quads, sheared so that its top follows the wall profile.
    Patches: head (closed thrust wall, x = 0), chamberWall, convWall, ductWall, bellWall, symAxis (y = 0, symmetry by its name),
    outlet (exit plane).  The default dimensions are those of the PDE sketch scaled to a 50 mm chamber: 227 mm long."""
    xc = (L1, L1 + Lc, L1 + Lc + Ld)
    lx = xc[2] + Lb
    nx = int(round(lx / h))

    def radius(x):
        if x <= xc[0]:
            return R1
        if x <= xc[1]:
            return R1 + (R2 - R1) * (x - xc[0]) / Lc
        if x <= xc[2]:
            return R2
        return R2 + (R3 - R2) * (x - xc[2]) / Lb

    def classify(x, y, side):
        if side == "x-":
            return "head"
        if side == "x+":
            return "outlet"
        if side == "y-":
            return "symAxis"
        return "chamberWall" if x < xc[0] else "convWall" if x < xc[1] else "ductWall" if x < xc[2] else "bellWall"
    nodes, els, names = lattice2d(_uniform(nx, lx), _uniform(ny, R1), lambda x, y: True, classify)
    for k, (x, y, z) in list(nodes.items()):
        nodes[k] = (x, y * radius(x) / R1, z)
    return nodes, els, names


def mixed_blast3d(n=16, size=0.04, core=0.012):
    """Octant (0..size)^3 of a spherical blast, hexahedral except in the core: every hexahedron whose centre
    is closer than `core` to the origin is replaced by SIX PYRAMIDS (square faces as bases, apex at the
    hexahedron centre).  The bases are the old faces, so the mesh stays conforming."""
    nodes, els, names = blast3d(n, size)
    top = max(nodes)
    out, new_nodes = [], dict(nodes)
    faces = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
    for d, et, ph, ids in els:
        if d == 3 and et == 5:
            pts = [nodes[i] for i in ids]
            c = tuple(sum(p[k] for p in pts) / 8.0 for k in range(3))
            if sum(v * v for v in c) < core * core:
                top += 1
                new_nodes[top] = c
                for f in faces:
                    out.append((3, 7, ph, [ids[f[0]], ids[f[1]], ids[f[2]], ids[f[3]], top]))
                continue
        out.append((d, et, ph, ids))
    return new_nodes, out, names


H2_ARGON_CELLS, H2_ARGON_LENGTH = 1000, 0.1     # see examples/h2_argon1d/README.md
TUBE_NAMES = {(2, 1): "inlet", (2, 2): "outlet", (2, 3): "walls", (2, 4): "frontAndBack", (3, 9): "domain"}


def baffles2d(nx=200, ny=20, h=0.0005, baffle_x=(0.030, 0.050, 0.070), thickness=0.002, height=0.005):
    """Half of a 100 x 20 mm channel with baffles (obstacles) on its floor, 0.5 mm cells (mirror it at the top line).
    The baffles are `thickness` wide and `height` high (50 % blockage of the full channel).
    Patches: inlet (x=0), outlet (x=nx*h), symTop (y = ny*h, symmetry by its name), walls (floor and baffle faces)."""
    lx, ly = nx * h, ny * h

    def keep(x, y):
        return not any(x0 < x < x0 + thickness and y < height for x0 in baffle_x)

    def classify(x, y, side):
        if side == "x-" and x < 1e-9:
            return "inlet"
        if side == "x+" and x > lx - 1e-9:
            return "outlet"
        if side == "y+" and y > ly - 1e-9:
            return "symTop"
        return "walls"
    return lattice2d(_uniform(nx, lx), _uniform(ny, ly), keep, classify)


def cube_shock3d(nx=48, ny=10, nz=10, h=0.0025, cube=(0.06, 0.08, 0.01)):
    """Quarter of a 120 x 50 x 50 mm channel (2.5 mm hexahedra) with a cube of side 2*cube[2] centred on the axis:
    the cube spans x = cube[0]..cube[1], y and z up to cube[2] (its other half is the mirror image).
    Patches: inlet (x=0), outlet (x=nx*h), symY / symZ (the planes y=0, z=0: symmetry by their names),
    walls (y = ny*h and z = nz*h), cube (all faces of the removed block)."""
    cx0, cx1, cr = cube

    def inside(x, y, z):
        return cx0 < x < cx1 and y < cr and z < cr

    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)
    cells = [(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)
             if not inside((i + .5) * h, (j + .5) * h, (k + .5) * h)]
    cset = set(cells)
    used, els, names, tags = set(), [], {}, {}

    def tag(name):
        if name not in tags:
            tags[name] = len(tags) + 1
            names[(2, tags[name])] = name
        return tags[name]

    def patch(side, c):
        x, y, z = c
        if side == "x-" and x < 1e-9:
            return "inlet"
        if side == "x+" and x > nx * h - 1e-9:
            return "outlet"
        if side == "y-" and y < 1e-9:
            return "symY"
        if side == "z-" and z < 1e-9:
            return "symZ"
        if side in ("y+", "z+") and (y > ny * h - 1e-9 or z > nz * h - 1e-9):
            return "walls"
        return "cube"
    for i, j, k in cells:
        n = [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
             nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
        used.update(n)
        els.append((3, 5, 9, n))
        faces = (("x-", (i - 1, j, k), (n[0], n[4], n[7], n[3]), (i, j + .5, k + .5)),
                 ("x+", (i + 1, j, k), (n[1], n[2], n[6], n[5]), (i + 1, j + .5, k + .5)),
                 ("y-", (i, j - 1, k), (n[0], n[1], n[5], n[4]), (i + .5, j, k + .5)),
                 ("y+", (i, j + 1, k), (n[3], n[7], n[6], n[2]), (i + .5, j + 1, k + .5)),
                 ("z-", (i, j, k - 1), (n[0], n[3], n[2], n[1]), (i + .5, j + .5, k)),
                 ("z+", (i, j, k + 1), (n[4], n[5], n[6], n[7]), (i + .5, j + .5, k + 1)))
        for side, nb, quad, (u, v, w) in faces:
            if nb not in cset:
                els.append((2, 3, tag(patch(side, (u * h, v * h, w * h))), list(quad)))
    names[(3, 9)] = "domain"
    nodes = {}
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                if nid(i, j, k) in used:
                    nodes[nid(i, j, k)] = (i * h, j * h, k * h)
    return nodes, els, names


def colliding_blasts3d(nx=40, ny=10, nz=10, d=0.0015):
    """Box 60 x 15 x 15 mm (1.5 mm hexahedra), quadrant of a 60 x 30 x 30 mm box: symmetry planes ymin and zmin,
    closed walls xmin, xmax, ymax, zmax (one patch `walls`)."""
    def classify(side):
        return {"y-": "ymin", "z-": "zmin"}.get(side, "walls")
    return structured3d(nx, ny, nz, d, d, d, classify)


def _tube_mesh(nx, **kw):
    nodes, els = tube(nx, **kw)
    return nodes, els, dict(TUBE_NAMES)


def _gas_tube(nx, lx):
    """Tube for the hydrocarbon examples: nx cells over lx metres, cross-section 40 cell lengths (at most 10 mm) square,
    so the cells never get more needle-like than in tube1d."""
    side = min(0.01, 40.0 * lx / nx)
    return _tube_mesh(nx, lx=lx, ly=side, lz=side)


# example name -> function that builds its mesh as (nodes, elements, physical names)
EXAMPLE_MESHES = [
    ("tube1d", lambda: _tube_mesh(400)),
    ("shocktube_air", lambda: _tube_mesh(500, lx=1.0, ly=0.02, lz=0.02)),
    ("channel2d", channel2d),
    ("diffraction2d", diffraction2d),
    ("blast3d", blast3d),
    ("shocktube_heliumargon", lambda: _tube_mesh(500, lx=1.0, ly=0.02, lz=0.02)),
    ("ignition_tube1d", lambda: _tube_mesh(20, lx=0.01, ly=0.005, lz=0.005)),
    ("nh3_tube1d", lambda: _tube_mesh(400)),
    ("stratified1d", lambda: _tube_mesh(400)),
    ("cylinder_driver3d", cylinder_tube3d),
    ("blast2d", blast2d),
    ("step2d", step2d),
    ("tet_blast3d", tet_blast3d),
    ("h2_argon1d", lambda: _tube_mesh(H2_ARGON_CELLS, lx=H2_ARGON_LENGTH)),
    ("riemann2d", riemann2d),
    ("flatplate2d", flatplate2d),
    ("shock_block2d", shock_block2d),
    ("mixed_blast3d", mixed_blast3d),
    ("jet2d", jet2d),
    ("onestep_mechanism1d", lambda: _tube_mesh(400)),
    ("reflected_shock1d", lambda: _tube_mesh(1500, lx=0.3)),
    ("shock_bubble2d", shock_bubble2d),
    ("viscous_shocktube2d", viscous_shocktube2d),
    ("ramp2d", lambda: ramp2d(100, 40, 0.2, 0.08, 0.05, 15)),
    ("wedge_shock2d", lambda: ramp2d(144, 64, 0.18, 0.12, 0.05, 30)),
    ("tadmor_sod1d", lambda: _tube_mesh(500, lx=1.0, ly=0.02, lz=0.02)),
    ("standard_chem_tube1d", lambda: _tube_mesh(400)),
    ("msh41_tube1d", lambda: _tube_mesh(200, lx=0.05)),
    ("nh3_air_phi1d", lambda: _tube_mesh(400)),
    ("baffles2d", baffles2d),
    ("cube_shock3d", cube_shock3d),
    ("colliding_blasts3d", colliding_blasts3d),
    ("timestep_control1d", lambda: _tube_mesh(400)),
    ("ch4_air_tube1d", lambda: _gas_tube(400, 0.4)),
    ("c2h2_air_tube1d", lambda: _gas_tube(500, 0.05)),
    ("c2h2_o2_ar_tube1d", lambda: _gas_tube(800, 0.024)),
    ("c2h4_o2_tube1d", lambda: _gas_tube(500, 0.1)),
    ("ch4_o2_ar_tube1d", lambda: _gas_tube(800, 0.08)),
    ("c3h8_air_tube1d", lambda: _gas_tube(600, 0.15)),
    ("syngas_air_tube1d", lambda: _gas_tube(600, 0.02)),
    ("h2_ch4_air_tube1d", lambda: _gas_tube(400, 0.1)),
    ("c2h6_air_tube1d", lambda: _gas_tube(600, 0.15)),
    ("ch4_ignition_tube1d", lambda: _gas_tube(20, 0.01)),
    ("bursting_vessel3d", lambda: blast3d(24, 0.144)),
    ("h2_column1d", lambda: _gas_tube(400, 0.5)),
    ("narrow_channel2d", lambda: channel2d(400, 56, 0.1, 0.014)),
    ("pde_h2_air", pde2d),
    ("pde_ch4_air", pde2d),
    ("pde_c2h4_air", pde2d),
    ("pde_c2h2_air", pde2d),
    ("pde_c3h8_air", pde2d),
    ("pde_c2h4_air_partial_fill", pde2d),
]

# examples whose mesh file is MSH 4.1 ASCII (all others: MSH 2.2 ASCII)
MSH41_EXAMPLES = ("msh41_tube1d",)


def write_mesh_file(path, mesh, name=None):
    """Write mesh = (nodes, elements, physical names) as the example `name` needs it (MSH 2.2, or 4.1 for MSH41_EXAMPLES)."""
    nodes, els, names = mesh
    (meshgen.write_v41 if name in MSH41_EXAMPLES else meshgen.write_v2)(path, nodes, els, names)


def write(path, mesh, names=None, name=None):
    nodes, els = mesh[0], mesh[1]
    names = names or mesh[2]
    write_mesh_file(path, (nodes, els, names), name)
    print("wrote %s  (%d nodes, %d elements)" % (os.path.relpath(path), len(nodes), len(els)))


if __name__ == "__main__":
    for name, build in EXAMPLE_MESHES:
        write(os.path.join(EX, name, "mesh.msh"), build(), name=name)
