# cylinder_driver3d: cylindrical hot driver in a 3-D square tube

The only example that uses the **`cylinder` region** (axis from `p1` to `p2`, `radius`, everything in metres), here
a hot core along the axis of a 3-D channel. Everything else is as in `tube1d`, but in three dimensions.

| | |
|---|---|
| geometry | tube 80 x 20 x 20 mm, 40 x 10 x 10 = 4000 hex cells of 2 mm (no 2-D extrusion, no `empty` patch) |
| patches | `inlet` (x = 0) -> `wall`; `outlet` (x = 80 mm) -> zeroGradient; `walls` (four side faces) -> `slip` |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| driver | `cylinder`, axis (0, 10, 10) mm to (12, 10, 10) mm, radius 6 mm: 9.119 MPa, 2000 K; **192 of 4000 cells** |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| stop | `shock_stop_x = 0.075` (leading shock at x = 75 mm) or `end_time = 6e-5`; `write_every = 3e-6`; `n_procs = 4` |

```bash
python3 bin/nativefoam examples/cylinder_driver3d
cd examples/cylinder_driver3d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The driver is only 3 cells in radius: the core is a coarse staircase of the circle (cells whose centres lie inside
the radius are selected). When it writes the case, nativeFoam prints how many cells each region captured
(`region 0  : cylinder, 192 cells`) and flags a region that captures none (`<-- EMPTY`). To move or tilt the cylinder
change `p1` and `p2` (any direction works).

## Tools: before and after the run
Mixture numbers are those of stoichiometric H2-air (see `blast3d`): D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa, T_CJ = 2966.5 K,
induction length 0.208 mm. The 2 mm cells are **0.10 cells per induction length** (`calc znd`): far too coarse for a
reacting front, so this is a setup template. `calc budget`: dt ~ 1.0e-7 s, about 590 steps, 2.4e6 cell-updates.
Region state (`calc mixture`): rho = 11.47 kg/m3, c = 1018 m/s, gamma = 1.304.

```bash
python3 bin/nativefoam calc mixture examples/cylinder_driver3d
python3 bin/nativefoam calc znd     examples/cylinder_driver3d
python3 bin/nativefoam calc budget  examples/cylinder_driver3d
```
After the run (reconstruct a parallel run first: `reconstructPar`):
```bash
python3 bin/nativefoam post front   examples/cylinder_driver3d/foam --cj
python3 bin/nativefoam post profile examples/cylinder_driver3d/foam --from 0.0005,0.011,0.011 --to 0.0795,0.011,0.011 --fields p,T
python3 bin/nativefoam gif examples/cylinder_driver3d/foam p -o p.gif --slice y=0.011      # plane close to the axis
python3 bin/nativefoam gif examples/cylinder_driver3d/foam T -o T.gif --slice z=0.011 --cmap inferno
```
(Cell centres lie at odd millimetres, e.g. 9 and 11 mm; the axis y = z = 10 mm is a cell face, so slices and lines are
taken one half cell off the axis.) Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
