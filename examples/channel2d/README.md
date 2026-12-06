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

## Tools: before and after the run
All numbers below were produced by `nativefoam calc` for this case's mixture (stoichiometric H2-air, 101325 Pa,
300 K, the 9-species sub-mechanism); they use the same thermo and reaction data the solver reads.

| quantity | value |
|---|---|
| density / sound speed / gamma of the cold mixture | 0.849 kg/m3 / 408.8 m/s / 1.401 |
| adiabatic constant-pressure flame temperature (equilibrium) | 2388.8 K |
| Chapman-Jouguet speed D_CJ | 1977.6 m/s (Mach 4.84) |
| CJ pressure / temperature | 1.580 MPa (15.6 atm) / 2966.5 K |
| von Neumann spike | 2.81 MPa (27.7 atm), 1540.9 K |
| ZND induction length / half-reaction length / xi = 0.9 | 0.208 mm / 0.234 mm / 0.852 mm |
| autoignition delay at 1 atm, 1000 K / 1200 K | 0.265 ms / 51 us |

**Resolution check of this mesh** (`nativefoam calc znd`): smallest cell 0.25 mm = **0.83 cells per induction length**: very coarse (20 cells would need h <= 10 um).
Time-step and size estimate (`nativefoam calc budget`): dt ~ 1.3e-8 s, about 3.2e3 steps, 5.1e7 cell-updates (the most expensive of the examples).

```bash
python3 bin/nativefoam calc mixture    examples/channel2d     # state, gamma, sound speed, region states
python3 bin/nativefoam calc equilibrium examples/channel2d    # flame temperature and products
python3 bin/nativefoam calc cj         examples/channel2d     # D_CJ, CJ and von Neumann states (~3 s)
python3 bin/nativefoam calc znd        examples/channel2d --csv znd.csv   # reaction-zone lengths + mesh advice
python3 bin/nativefoam calc ignition   examples/channel2d --T 900,1000,1200
python3 bin/nativefoam calc budget     examples/channel2d     # dt, number of steps
```
After the run (`foam/` must hold the time directories; keep the log with `| tee log.solver`):
```bash
python3 bin/nativefoam post front   examples/channel2d/foam --cj
python3 bin/nativefoam post history examples/channel2d/foam
python3 bin/nativefoam gif examples/channel2d/foam T       -o T.gif --cmap inferno
python3 bin/nativefoam gif examples/channel2d/foam maxp    -o maxp.gif          # track of the front
python3 bin/nativefoam gif examples/channel2d/foam magGradrho -o schlieren.gif --log --cmap gray
python3 bin/nativefoam post csv     examples/channel2d/foam --time latest --fields p,T -o cells.csv
```
