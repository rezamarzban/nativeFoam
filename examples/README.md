# Examples

Each folder contains `case.py` (the parameters), `mesh.msh` (Gmsh ASCII 2.2) and a `README.md`. Generate and run:
```bash
python3 bin/nativefoam examples/<name>          # -> examples/<name>/foam
cd examples/<name>/foam && detonationFoam_V2.0 | tee log.solver
```

| example | what it shows | cells | solver | stops at |
|---|---|---|---|---|
| [tube1d](tube1d/) | 1-D tube, hot driver in H2-air; **outputs documented here** ([OUTPUT.md](tube1d/OUTPUT.md)) | 400 | NS_Sutherland | 3e-5 s |
| [shocktube_air](shocktube_air/) | non-reacting Sod shock tube; `tools/shocktube_check.py` compares the result with the exact solution; `chemistry = "off"` | 500 | Euler | 6e-4 s |
| [channel2d](channel2d/) | 2-D planar workflow (automatic `empty` extrusion), symmetry walls, `shock_stop_x`, parallel | 16 000 | NS_Sutherland | 4e-5 s / x = 95 mm |
| [diffraction2d](diffraction2d/) | mesh in millimetres (`scale`), sudden expansion, slip walls | 8 800 | Euler | 5e-5 s / x = 59.5 mm |
| [blast3d](blast3d/) | 3-D hex mesh, `sphere` region, symmetry planes (octant) | 8 000 | Euler | 2e-5 s |
| [shocktube_heliumargon](shocktube_heliumargon/) | non-reacting He/Ar shock tube: two gases across a contact, region `composition`; exact reference in `exact.py` | 500 | Euler | 4e-4 s |
| [ignition_tube1d](ignition_tube1d/) | no regions: uniform H2-air at 1200 K ignites in a closed box; compare with `calc ignition` | 20 | Euler | 2e-4 s |
| [nh3_tube1d](nh3_tube1d/) | the **full 33-species / 251-reaction** `NH3-33` mechanism, cracked NH3 + O2, hot driver | 400 | NS_Sutherland | 3e-5 s |
| [stratified1d](stratified1d/) | stoichiometric / lean / rich layers through region `composition`, with their D_CJ values | 400 | NS_Sutherland | 4e-5 s |
| [cylinder_driver3d](cylinder_driver3d/) | the `cylinder` region as a hot core in a 3-D tube (no extrusion), parallel | 4 000 | Euler | 6e-5 s / x = 75 mm |
| [blast2d](blast2d/) | circular blast in 2-D, quadrant with symmetry lines, disc = `cylinder` along z | 2 500 | Euler | 2.5e-5 s |
| [step2d](step2d/) | Mach 2 over a forward-facing step: `inlet` with velocity and `pressureOutlet`, non-reacting air | 4 032 | Euler | 6e-4 s |
| [tet_blast3d](tet_blast3d/) | the blast of `blast3d` on a **tetrahedral** mesh | 10 368 | Euler | 2e-5 s |

Most use the 9-species H2/O2/N2 subset (30 reactions) of the built-in `NH3-33` mechanism. The exceptions: `shocktube_air` and
`step2d` (5-species air subset), `shocktube_heliumargon` (He, Ar and the five air species, 7 in all) and `nh3_tube1d` (all 33).
These are **demonstration** cases at deliberately small sizes; they show how to set a case up, not converged physics.
None of them has been run end to end in OpenFOAM by the author (see `KNOWN_ISSUES.md`). The CI job runs `tube1d` and
`shocktube_air` as required checks and the eight newest examples (from `shocktube_heliumargon` on) as short,
non-blocking (experimental) smoke runs.

### Where to find a feature
| feature | examples |
|---|---|
| `box` region | `tube1d`, `shocktube_air`, `channel2d`, `diffraction2d`, `shocktube_heliumargon`, `nh3_tube1d`, `stratified1d` |
| `sphere` region | `blast3d`, `tet_blast3d` |
| `cylinder` region | `cylinder_driver3d` (axis along x), `blast2d` (axis along z: a disc) |
| region `composition` (other gases or mixtures in the same domain) | `stratified1d`, `shocktube_heliumargon` |
| boundary `inlet` with `U`, boundary `pressureOutlet` | `step2d` |
| boundary `symmetry` | `channel2d`, `blast3d`, `blast2d`, `tet_blast3d` |
| 2-D mesh, automatic `empty` extrusion | `channel2d`, `diffraction2d`, `blast2d`, `step2d` |
| full 33-species mechanism (no `species` line) | `nh3_tube1d` |
| `chemistry = "off"` | `shocktube_air`, `shocktube_heliumargon`, `step2d` |
| tetrahedral mesh / mesh in millimetres (`scale`) | `tet_blast3d` / `diffraction2d` |
| exact or analytical reference values | `shocktube_air`, `shocktube_heliumargon` (`exact.py`), `step2d` (shock relations) |
| `calc ignition` / `calc cj` / `calc znd` comparisons | `ignition_tube1d` / `stratified1d`, `nh3_tube1d` / every reacting case |

Meshes were written without Gmsh by `tools/make_example_mesh.py` (re-run it to regenerate them; the registry
`EXAMPLE_MESHES` in that file lists the mesh of every example). For your own
geometry, in Gmsh: make **physical groups** for every boundary patch (the group name becomes the patch name) and for the
volume (2-D: the surface), and export *Mesh > Save as... > MSH version 2 ASCII* (4.1 ASCII also works).

## Writing a new case from an example
1. Copy a folder, replace `mesh.msh`, edit `case.py`.
2. `python3 bin/nativefoam <folder> --info` checks mesh and parameters and prints the patches (their names are what
   `boundaries` refers to) without writing anything.
3. Generate, then `checkMesh` in the OpenFOAM environment before running the solver.

## Tools used with the examples
Every example README ends with a "Tools" section holding the commands and the numbers computed for that case.

| command | what it does |
|---|---|
| `nativefoam calc mixture\|equilibrium\|cj\|znd\|ignition\|budget CASE` | initial-state properties, flame temperature, Chapman-Jouguet speed/state, ZND reaction-zone lengths with a mesh-resolution verdict, autoignition delay, time step and size of the run |
| `nativefoam post info\|history\|front\|probe\|profile\|integrals\|csv CASE/foam` | extrema, front position and speed (with `--cj` the ratio to D_CJ), time series at a point, line profiles, mass/species/momentum/energy totals, CSV export |
| `nativefoam gif CASE/foam FIELD -o out.gif` | animated GIF: line plot for 1-D tubes, colour map for 2-D cases, `--slice z=...` for 3-D; log scale, colormaps, fixed scale |

Details: [../docs/TOOLS.md](../docs/TOOLS.md).

