# shock_bubble2d: Mach 1.22 shock hitting a helium bubble

A planar shock in air meets a light-gas bubble: the bubble is compressed, accelerated and rolled up into a vortex pair. It is the
example for a **`sphere` region with its own `composition` in a 2-D mesh** (a disc), for a **symmetry axis taken from the patch name**
(`symAxis`, not listed in `boundaries`) and for a **post-shock `inlet` with a different gas inside the domain**.

| | |
|---|---|
| geometry | half domain 200 x 40 mm, 200 x 40 squares of 1 mm = **8000 cells**, extruded automatically (thickness 4 mm) |
| patches | `inlet` (40 faces), `outlet` (40, `outlet`), `walls` (top, 200, `slip`), `symAxis` (bottom, 200, symmetry by name) |
| gas | air at 101325 Pa, 300 K; species `HE, N2, O2, O, N, NO`, `chemistry = "off"`, `Euler`, `HLLC` |
| bubble | `sphere`, centre x = 80 mm on the axis, radius 20 mm, pure helium at 101325 Pa / 300 K: **632 cells** |
| shock | Mach 1.22: p2/p1 = 1.5697 (159 050 Pa), T2/T1 = 1.1404 (342.1 K), u2 = 116.07 m/s, shock speed 424.4 m/s; the `box` x < 30 mm (1200 cells) and the `inlet` carry that state |
| time | `end_time = 4e-4`, `write_every = 2e-5`, `initial_dt = 1e-8`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/shock_bubble2d
cd examples/shock_bubble2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**Timeline.** The shock reaches the bubble (x = 60 mm) after (0.06 - 0.03) / 424.4 = 7.1e-5 s and has crossed it (x = 100 mm) after about 1.7e-4 s
in air terms (faster inside the helium, c = 1019.1 m/s); by `end_time` it has left the region of interest near x = 200 mm. The relations assume
gamma = 1.3995 for air at both sides of the shock; the run is not a replica of the laboratory experiment (different size, half domain,
no diffusion between helium and air in the Euler model), only of its flow pattern.

**Cost.** `calc budget`: dt ~ 9.8e-8 s (the helium sound speed sets it), about 4100 steps, 3.3e7 cell-updates.
```bash
python3 bin/nativefoam gif examples/shock_bubble2d/foam HE  -o he.gif --range 0,1
python3 bin/nativefoam gif examples/shock_bubble2d/foam rho -o rho.gif --cmap inferno
python3 bin/nativefoam post history examples/shock_bubble2d/foam
```
`HE` is the helium mass fraction (0 to 1). Mirror the half domain in ParaView (*Reflect*, plane y = 0).
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
