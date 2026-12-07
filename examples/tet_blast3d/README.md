# tet_blast3d: spherical blast on a tetrahedral mesh

The same physics as `blast3d` (hex mesh), on an **all-tetrahedral mesh**: it shows that the Gmsh-to-polyMesh conversion
handles tets and that nothing in `case.py` depends on the cell shape.

| | |
|---|---|
| geometry | octant (0..50 mm)^3; a 12 x 12 x 12 lattice, every hex split into six tetrahedra (Kuhn split, conforming) = **10 368 tets**, 2197 points, edge 4.17 mm |
| patches | `xmin`, `ymin`, `zmin` -> `symmetry` (288 triangles each); `outlet` (the other three faces, 864 triangles) -> zeroGradient |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| kernel | `sphere` centre (0,0,0), r = 12 mm: 5 MPa, 2500 K; **72 cells** (about 3 cells in radius) |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 2e-5`, `write_every = 1e-6` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/tet_blast3d
cd examples/tet_blast3d/foam && checkMesh && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The mesh is written by `tools/make_example_mesh.py` (function `tet_blast3d`), not by Gmsh. Its boundary triangles are
the faces that belong to exactly one tet, tagged by position, so the mesh closes completely (no `defaultFaces`). The
tets of a Kuhn split are not equilateral, so `checkMesh` will report higher non-orthogonality and aspect ratio than for the
hex mesh of `blast3d`; a Gmsh tet mesh (`Mesh > 3D`, physical groups for the volume and the four boundary patches,
export as MSH 2 ASCII) is better shaped. The cell count is a little above `blast3d` (8000 hexes), the cell volume
smaller (1.2e-8 m3 versus 1.6e-8 m3 for the hex mesh).

## Tools: before and after the run
Mixture and kernel numbers are those of `blast3d` (D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa, kernel rho = 5.03 kg/m3,
c = 1133.6 m/s). The 4.17 mm edge gives **0.05 cells per induction length** (`calc znd`): a setup template, far too coarse
for a reacting blast. `calc budget`: dt ~ 2.1e-7 s, about 95 steps, 9.8e5 cell-updates (the budget uses the smallest edge).

```bash
python3 bin/nativefoam calc mixture examples/tet_blast3d
python3 bin/nativefoam calc znd     examples/tet_blast3d
python3 bin/nativefoam calc budget  examples/tet_blast3d
```
After the run (mirror in ParaView with *Reflect* to see the full sphere):
```bash
python3 bin/nativefoam post history   examples/tet_blast3d/foam
python3 bin/nativefoam post profile   examples/tet_blast3d/foam --from 0,0,0 --to 0.05,0,0 --fields p,T
python3 bin/nativefoam gif examples/tet_blast3d/foam p -o p.gif --slice z=0.001
```
The GIF tool cuts axis-aligned planes through the cell centres; with tets the picture is more ragged than with hexes. Not yet run in
OpenFOAM (see `KNOWN_ISSUES.md`).
