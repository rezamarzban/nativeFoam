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


TUBE_NAMES = {(2, 1): "inlet", (2, 2): "outlet", (2, 3): "walls", (2, 4): "frontAndBack", (3, 9): "domain"}


def _tube_mesh(nx, **kw):
    nodes, els = tube(nx, **kw)
    return nodes, els, dict(TUBE_NAMES)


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
]


def write(path, mesh, names=None):
    nodes, els = mesh[0], mesh[1]
    names = names or mesh[2]
    meshgen.write_v2(path, nodes, els, names)
    print("wrote %s  (%d nodes, %d elements)" % (os.path.relpath(path), len(nodes), len(els)))


if __name__ == "__main__":
    for name, build in EXAMPLE_MESHES:
        write(os.path.join(EX, name, "mesh.msh"), build())
