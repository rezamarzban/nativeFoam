# channel2d: planar 2-D channel, H2-air with a hot driver

Shows the **2-D workflow**: a plain planar Gmsh mesh (quads on a surface) is extruded by nativeFoam to one cell
thickness with an `empty` front/back patch, which is OpenFOAM's convention for 2-D cases.

| | |
|---|---|
| geometry | 100 x 10 mm, 400 x 40 quads (0.25 mm), physical curves `inlet` `outlet` `walls` |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset (30 reactions) |
| driver | `box` x < 4 mm: 9119250 Pa, 2000 K (640 cells) |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| boundaries | `inlet = wall`, `outlet` zeroGradient, `walls = symmetry` (top/bottom are symmetry planes: a channel of height 20 mm mirrored) |
| stop | `shock_stop_x = 0.095`, `end_time = 4e-5`, `write_every = 2e-6` (up to 20 output times) |
| parallel | `n_procs = 4`: `decomposePar`, `mpirun -np 4 detonationFoam_V2.0 -parallel` |

```bash
python3 bin/nativefoam examples/channel2d
```
Things to look at: `maxp` (soot-foil-like track of the front), `magGradrho` (numerical schlieren), `T`.
16 000 cells with 9-species chemistry is a job for several cores; use the parallel commands in
[../tube1d/OUTPUT.md](../tube1d/OUTPUT.md). The mesh is meant to be coarse and cheap: it is too coarse to resolve a cellular detonation
structure, so do not read cell sizes from it; it is a template to refine.
