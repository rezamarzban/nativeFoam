# viscous_shocktube2d: shock-induced boundary layer

A Mach 2.2 shock moves along a **no-slip, isothermal wall**: behind it a boundary layer grows, and the flow near the wall is
slowed and cooled. The second viscous example (after `flatplate2d`); it shows a mesh **graded towards the wall at the top**, with a symmetry axis at the bottom.

| | |
|---|---|
| geometry | half tube 200 mm x 12.07 mm, **100 x 30 = 3000 cells**: x spacing 2 mm; y spacing 0.05 mm at the wall, ratio 1.12 (1.34 mm at the axis) |
| patches | `inlet` (30 faces), `outlet` (30), `tubewall` (top, 100, `wall`, isothermal 300 K), `symAxis` (bottom, 100, symmetry by name) |
| gas | air, 10 kPa, 300 K at rest for x > 10 mm; species `N2, O2, O, N, NO`, `chemistry = "off"` |
| shock | Mach 2.2: p2 = 54 793 Pa, T2 = 556.8 K, u2 = 506.05 m/s, shock speed 765.2 m/s (the `box` x < 10 mm, 150 cells, and the `inlet`) |
| solver | `NS_Sutherland`, `HLLC` |
| time | `end_time = 2e-4` (the shock goes from x = 10 mm to 163 mm), `write_every = 1e-5`, `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/viscous_shocktube2d
cd examples/viscous_shocktube2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The post-shock gas (556.8 K) meets a wall at 300 K, so the layer is **cooled** and thin near the shock and thicker behind it. The wall cell
(0.05 mm) sets the time step: `calc budget` gives dt ~ 5.1e-9 s, about **3.9e4 steps**, 1.2e8 cell-updates.
The relations used for the post-shock state assume gamma = 1.3995; no boundary-layer thickness is predicted here, so no number is claimed
for the result: compare `post profile` of Ux and T across the layer at a few stations with the textbook picture (velocity deficit growing with distance
behind the shock).
```bash
python3 bin/nativefoam post profile examples/viscous_shocktube2d/foam --from 0.1,0,0 --to 0.1,0.01207,0 --fields Ux,T
python3 bin/nativefoam gif examples/viscous_shocktube2d/foam T -o T.gif
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); `flatplate2d` is the other viscous example, so a problem with `NS_Sutherland` and `wall` would show in both.
