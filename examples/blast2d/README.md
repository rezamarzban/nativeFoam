# blast2d: circular blast in 2-D (quadrant with symmetry lines)

A planar 2-D counterpart of `blast3d`: a hot, high-pressure **disc** in stoichiometric H2-air, computed on one quadrant.
In 2-D a disc is a `cylinder` region whose axis points along z.

| | |
|---|---|
| geometry | quadrant (0..50 mm)^2 of a 100 x 100 mm square, 50 x 50 = 2500 quad cells of 1 mm |
| 2-D handling | extruded automatically to one cell (thickness 4 mm = 4 x smallest cell, set with `thickness`) with an `empty` `frontAndBack` patch |
| patches | `xmin`, `ymin` -> `symmetry`; `outlet` (the two outer sides, one patch) -> zeroGradient |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| kernel | `cylinder`, axis (0,0,-1) to (0,0,1) m, radius 8 mm: 5 MPa, 2500 K; **52 cells** (pi r^2 / 4 = 50 expected) |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 2.5e-5`, `write_every = 1e-6` (25 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/blast2d
cd examples/blast2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The axis of the cylinder (z from -1 m to +1 m) only has to be longer than the extruded thickness, whatever it is; this
is why a `cylinder` is used instead of a `sphere` (a sphere around the origin would also work, but its radius would then
have to be compared with the thickness). The stopping rule `shock_stop_x` is not used: it tracks x only, which is
meaningless for a radial wave. `end_time` was chosen so that the front, at roughly 2 km/s, is near the open sides at
the end (about 25 us to cross 50 mm); lengthen it if you want to see the outflow.

## Tools: before and after the run
Mixture numbers as in `blast3d` (D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa, induction length 0.208 mm). The disc state
(`calc mixture`): rho = 5.03 kg/m3, c = 1133.6 m/s, gamma = 1.293. The 1 mm cells are **0.21 cells per induction
length** (`calc znd`): coarse, so this is a setup template. `calc budget`: dt ~ 5.1e-8 s, about 490 steps, 1.2e6 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/blast2d
python3 bin/nativefoam calc znd     examples/blast2d
python3 bin/nativefoam calc budget  examples/blast2d
```
After the run (the solution is a quarter: mirror it in ParaView with the *Reflect* filter):
```bash
python3 bin/nativefoam post history   examples/blast2d/foam
python3 bin/nativefoam post profile   examples/blast2d/foam --from 0,0,0 --to 0.05,0,0 --fields p,T
python3 bin/nativefoam post integrals examples/blast2d/foam --species
python3 bin/nativefoam gif examples/blast2d/foam p -o p.gif --no-zero
python3 bin/nativefoam gif examples/blast2d/foam T -o T.gif --cmap inferno
```
`post front` takes the largest x with raised pressure, a rough radius only on the x axis. Not yet run in OpenFOAM
(see `KNOWN_ISSUES.md`).
