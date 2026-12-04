# Examples

Each folder contains `case.py` (the parameters), `mesh.msh` (Gmsh ASCII 2.2) and a `README.md`. Generate and run:
```bash
python3 bin/nativefoam examples/<name>          # -> examples/<name>/foam
cd examples/<name>/foam && detonationFoam_V2.0 | tee log.solver
```

| example | what it shows | cells | solver | stops at |
|---|---|---|---|---|
| [tube1d](tube1d/) | 1-D tube, hot driver in H2-air; **outputs documented here** ([OUTPUT.md](tube1d/OUTPUT.md)) | 400 | NS_Sutherland | 3e-5 s |
| [shocktube_air](shocktube_air/) | non-reacting Sod shock tube with exact reference values, `chemistry = "off"` | 500 | Euler | 6e-4 s |
| [channel2d](channel2d/) | 2-D planar workflow (automatic `empty` extrusion), symmetry walls, `shock_stop_x`, parallel | 16 000 | NS_Sutherland | 4e-5 s / x = 95 mm |
| [diffraction2d](diffraction2d/) | mesh in millimetres (`scale`), sudden expansion, slip walls | 8 800 | Euler | 5e-5 s / x = 59.5 mm |
| [blast3d](blast3d/) | 3-D hex mesh, `sphere` region, symmetry planes (octant) | 8 000 | Euler | 2e-5 s |

All use the 9-species H2/O2/N2 subset (30 reactions) of the built-in `NH3-33` mechanism except `shocktube_air`
(5-species air subset). These are **demonstration** cases at deliberately small sizes; they show how to set a case
up, not converged physics. None of them has been run in OpenFOAM yet (see `KNOWN_ISSUES.md`); `tube1d` is the one
the CI job runs.

Meshes were written without Gmsh by `tools/make_example_mesh.py` (re-run it to regenerate them). For your own
geometry, in Gmsh: make **physical groups** for every boundary patch (the group name becomes the patch name) and for the
volume (2-D: the surface), and export *Mesh > Save as... > MSH version 2 ASCII* (4.1 ASCII also works).

## Writing a new case from an example
1. Copy a folder, replace `mesh.msh`, edit `case.py`.
2. `python3 bin/nativefoam <folder> --info` checks mesh and parameters and prints the patches (their names are what
   `boundaries` refers to) without writing anything.
3. Generate, then `checkMesh` in the OpenFOAM environment before running the solver.
