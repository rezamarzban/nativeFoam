# mixed_blast3d: hexahedra and pyramids in one mesh

The spherical blast of `blast3d` on a **mixed mesh**: hexahedra almost everywhere, **pyramids** in the core around the
corner where the hot sphere sits. A cell type that no structured example uses, and a check that a conforming mixed mesh
is converted to `polyMesh` correctly.

| | |
|---|---|
| geometry | octant of a 40 mm cube, 16^3 lattice of 2.5 mm; hexahedra whose centre is closer than 12 mm to the origin are split |
| cells | 4096 hexahedra - 60 split + 60 x 6 = 360 pyramids = **4036 hexahedra + 360 pyramids = 4396 cells** |
| how split | each hexahedron becomes six pyramids: one of its six square faces as base, the apex at the hexahedron centre (a new node). The bases are the old faces, so neighbouring hexahedra still match (no hanging nodes) |
| patches | `xmin`, `ymin`, `zmin` (`symmetry`, 256 faces each); `outlet` (768 faces); the boundary faces are all quadrilaterals |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| kernel | `sphere`, radius 8 mm, 5 MPa, 2500 K: **105 cells** (all pyramids; the sphere lies inside the 12 mm core) |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 1.5e-5`, `write_every = 1e-6`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/mixed_blast3d
cd examples/mixed_blast3d/foam && checkMesh && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**Pyramids are not good cells.** Every pyramid has a non-orthogonal, strongly skewed neighbour pattern; checkMesh will report
higher non-orthogonality and skewness than for `blast3d`, and a solution on this mesh is expected to be less symmetric than the
hexahedral one. Use the case to test the mesh path and a mixed-cell solver run, not to judge the blast; run `blast3d` and this case
side by side and compare the pressure profile along x (`post profile`). `checkMesh` lists the cell types ("Overall number of cells of each type": hexahedra 4036, pyramids 360).

## Tools
The state numbers are those of `blast3d` (D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa, c = 408.8 m/s ambient and 1133.6 m/s in the kernel;
induction length 0.208 mm). The smallest edge is the apex-to-corner distance, 2.165 mm: **0.10 cells per induction length**
(`calc znd`), so this is a setup template. `calc budget`: dt ~ 1.1e-7 s, about 140 steps, 6.0e5 cell-updates.
```bash
python3 bin/nativefoam calc znd examples/mixed_blast3d
python3 bin/nativefoam post profile   examples/mixed_blast3d/foam --from 0,0,0 --to 0.04,0,0 --fields p,T
python3 bin/nativefoam gif examples/mixed_blast3d/foam p -o p.gif --slice z=0.001 --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
