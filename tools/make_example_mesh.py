"""Writes examples/tube1d/mesh.msh: a 0.1 m long 1-D tube as ONE row of hex cells
(x: 400 cells; y 0..0.01 m, z -0.01..0.01 m: one cell each).
Physical surfaces: inlet (x=0), outlet (x=L), walls (y faces), frontAndBack
(z faces); physical volume 'domain'."""
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "tests"))
import meshgen


def tube(nx, lx=0.1, ly=0.01, lz=0.02):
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
        els.append((2, 3, 3, [nid(i, 1, 0), nid(i + 1, 1, 0), nid(i + 1, 1, 1), nid(i, 1, 1)]))  # y=L
        els.append((2, 3, 4, [nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0)]))  # z-
        els.append((2, 3, 4, [nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1)]))  # z+
    els.append((2, 3, 1, [nid(0, 0, 0), nid(0, 1, 0), nid(0, 1, 1), nid(0, 0, 1)]))
    els.append((2, 3, 2, [nid(nx, 0, 0), nid(nx, 1, 0), nid(nx, 1, 1), nid(nx, 0, 1)]))
    return nodes, els


if __name__ == "__main__":
    nodes, els = tube(400)
    meshgen.write_v2(os.path.join(here, "..", "examples", "tube1d", "mesh.msh"), nodes, els,
                     {(2, 1): "inlet", (2, 2): "outlet", (2, 3): "walls",
                      (2, 4): "frontAndBack", (3, 9): "domain"})
