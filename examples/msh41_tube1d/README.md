# msh41_tube1d: a mesh in Gmsh format MSH 4.1 ASCII

The only example whose `mesh.msh` is **MSH 4.1** (the first lines read `$MeshFormat` / `4.1 0 8`); all the others are 2.2.
nativeFoam reads both ASCII formats. Gmsh 4.x writes 4.1 by default, so this is the format you get from a current Gmsh
unless you ask for version 2.

| | |
|---|---|
| geometry | tube 50 mm long, 200 hex cells of 0.25 mm in one row |
| patches | `inlet`, `outlet`, `walls`, `frontAndBack` (names from the physical groups) |
| gas | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset; driver x < 5 mm at 9.119 MPa / 2000 K (20 cells) |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 1.5e-5`, `write_every = 5e-7` (30 output times) |

```bash
python3 bin/nativefoam examples/msh41_tube1d
cd examples/msh41_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
**What was checked.** A unit test builds the same tube once as 2.2 and once as 4.1 and compares the converted polyMesh:
points, faces, owner, neighbour and patches are identical. The file here is written by `tools/make_example_mesh.py`
(function `write_v41` of `tests/meshgen.py`): one entity per physical group. A file from Gmsh itself has one entity per
curve / surface / volume of your geometry, which the reader also handles, but that variant is **not** among the checked
files.

**Exporting from Gmsh.** Define physical groups for every boundary patch (the group name becomes the patch name) and for
the volume (2-D: the surface), then *Mesh > Save as...* with *MSH version 4 ASCII* (not binary). Elements that belong to no
physical group are not written, so a missing group means missing faces.

## Tools
```bash
python3 bin/nativefoam calc budget  examples/msh41_tube1d     # dt ~ 1.3e-8 s, about 1.2e3 steps, 2.4e5 cell-updates
python3 bin/nativefoam post front   examples/msh41_tube1d/foam --cj
python3 bin/nativefoam gif examples/msh41_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
