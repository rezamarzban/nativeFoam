# wedge_shock2d: a shock climbing a ramp (shock reflection)

A moving Mach 2.2 shock meets a 30-degree ramp and reflects; for this combination the literature on shock reflection leads one to expect a
**Mach reflection** (a triple point and a Mach stem), though the transition angle should be checked in a reference before quoting it. Same sheared-quad mesh generator as `ramp2d`, with a moving shock instead of a steady flow.

| | |
|---|---|
| geometry | channel 180 x 120 mm, 144 x 64 = **9216 cells**; ramp from x = 50 mm, 30 deg (cell height 1.9 mm on the floor, 0.7 mm at x = 180 mm) |
| patches | `inlet` (64), `outlet` (64), `top` (144, `slip`), `floor` (40, `slip`), `ramp` (104, `slip`) |
| gas | air, 101325 Pa, 300 K at rest for x > 30 mm; species `N2, O2, O, N, NO`, `chemistry = "off"` |
| shock | Mach 2.2: p2/p1 = 5.4793 (555 200 Pa), T2/T1 = 1.8559 (556.8 K), u2 = 506.05 m/s, shock speed 765.2 m/s (the `box` x < 30 mm, 1536 cells, and the `inlet`) |
| solver | `Euler`, `HLLC`, `vanAlbada` |
| time | `end_time = 2.1e-4`, `write_every = 1.05e-5`, `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/wedge_shock2d
cd examples/wedge_shock2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**Timeline.** The shock hits the ramp corner (x = 50 mm) after (0.05 - 0.03) / 765.2 = 2.6e-5 s and reaches x = 180 mm after about 2.0e-4 s. The ramp rises to 75 mm at
x = 180 mm, leaving 45 mm of gap below the top wall, which the reflection structure must not touch before `end_time`: look at the density GIF.
The quantity to compare with the literature is the **trajectory angle of the triple point**; extract it from the density field, not from the solver log.

**Cost.** `calc budget` (region velocity included): dt ~ 7.2e-8 s, about 2900 steps, 2.7e7 cell-updates.
```bash
python3 bin/nativefoam gif examples/wedge_shock2d/foam rho -o rho.gif --cmap inferno
python3 bin/nativefoam gif examples/wedge_shock2d/foam p -o p.gif --no-zero
python3 bin/nativefoam post history examples/wedge_shock2d/foam
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
