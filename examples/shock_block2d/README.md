# shock_block2d: shock hitting a square block, on a triangle mesh

A Mach 2 shock runs down a channel and meets a 20 x 20 mm block: diffraction, a reflected bow shock, vortices at the
block corners. It is the example for a **2-D mesh made of triangles**: nativeFoam extrudes it to one layer of **triangular
prisms** with an `empty` front/back patch. It also shows `thickness` and the **`HLLCP`** flux.

| | |
|---|---|
| geometry | channel 200 x 100 mm, block x 60..80 mm, y 40..60 mm removed; 80 x 40 squares of 2.5 mm minus 64 = 3136 squares, each cut in two: **6272 triangles** |
| 3-D cells | 6272 triangular prisms, thickness 2.5 mm (`thickness = 0.0025`, the smallest edge), `empty` `frontAndBack` |
| patches | `inlet` (48 faces), `outlet` (48), `walls` (top and bottom, 160, `slip`), `block` (16, `slip`) |
| gas | air, 5-species subset, `chemistry = "off"`, `Euler`, `HLLCP`, `vanAlbada` |
| initial state | rest at 101325 Pa / 300 K for x > 30 mm; **post-shock state** for x < 30 mm (960 cells) |
| `inlet` | holds the same post-shock state, so the shock is driven for the whole run |
| time | `end_time = 2.4e-4`, `write_every = 1.2e-5`, `initial_dt = 1e-8`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/shock_block2d
cd examples/shock_block2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**The post-shock state.** Rankine-Hugoniot for Mach 2.0 with the air of the case (gamma = 1.3995, c = 347.84 m/s):
p2/p1 = 4.4995 (455 900 Pa), T2/T1 = 1.6866 (506.0 K), rho2/rho1 = 2.668, gas velocity 434.9 m/s, shock speed 695.7 m/s.
`calc mixture` gives rho2 = 3.126 kg/m3 for the region, in line with the density ratio. The relations assume a constant gamma; at 506 K the
real gamma is 1.384, so the true shock Mach number of this initial state is very slightly different from 2.00.

**Timing.** From x = 30 mm the shock reaches the block face (x = 60 mm) after about 4.3e-5 s and the outlet (x = 200 mm)
after 2.4e-4 s. `calc budget`: dt ~ 2.8e-7 s (the region velocity is included), about 850 steps, 5.3e6 cell-updates.
The prisms have a poorer shape than the quads of `step2d` (the diagonal cuts every square the same way), which is
visible in the solution as a slight preferred direction; check `checkMesh` for the non-orthogonality it reports.

## Tools
```bash
python3 bin/nativefoam post history examples/shock_block2d/foam
python3 bin/nativefoam post front   examples/shock_block2d/foam --threshold 150000
python3 bin/nativefoam gif examples/shock_block2d/foam p -o p.gif --no-zero
python3 bin/nativefoam gif examples/shock_block2d/foam rho -o rho.gif --cmap inferno
```
The GIF tool rasterises the triangles' cell centres; the block appears as a grey hole. `post front` follows the largest x
with p above the threshold, so it tracks the incident shock until it passes the block. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
