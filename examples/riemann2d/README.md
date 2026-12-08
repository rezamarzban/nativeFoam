# riemann2d: four-quadrant 2-D Riemann problem

Four constant states meet at the centre of a square; their interaction produces shocks, slip lines and a mushroom-like
jet. It is the example for **several `box` regions that set `U` as well as `p` and `T`**, for **four separately named
open patches** and for `HLLC` with `vanAlbada` reconstruction.

> An earlier version of this example used the `AUSMPlusUp` flux. `detonationFoam_V2.0` stopped right after the log line
> "Selecting fluxScheme: AUSMPlusUp" (no error message, no time loop; see `KNOWN_ISSUES.md`, item 19), so it now uses `HLLC`.

| | |
|---|---|
| geometry | unit square, 80 x 80 quad cells of 12.5 mm = **6400 cells**, extruded automatically (thickness 50 mm), `empty` front/back |
| patches | `west`, `east`, `south`, `north`; all four `outlet` (zeroGradient) through `boundaries` |
| gas | air, `composition = dict(O2=0.21, N2=0.79)`, 5-species subset, `chemistry = "off"`, `Euler` |
| states | Lax and Liu (1998) configuration 3, rescaled to SI (see the comment block in `case.py`) |
| time | `end_time = 5e-4`, `write_every = 2.5e-5` (20 outputs), `n_procs = 4` |

| quadrant | p [Pa] | T [K] | rho [kg/m3] | U [m/s] | cells |
|---|---|---|---|---|---|
| NE (background) | 150000 | 1200 | 0.4337 | (0, 0) | 1600 |
| NW | 30000 | 676.3 | 0.1539 | (709.3, 0) | 1600 |
| SW | 2900 | 252.2 | 0.0399 | (709.3, 709.3) | 1600 |
| SE | 30000 | 676.3 | 0.1539 | (0, 709.3) | 1600 |

```bash
python3 bin/nativefoam examples/riemann2d
cd examples/riemann2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The quadrant boundaries x = 0.5 and y = 0.5 are lattice lines (cell 40 of 80), so no cell is ambiguous. Only the
background is given by `pressure` / `temperature`; the other three states are `regions`, applied in order.

**What the scaling means.** p_ref = 1e5 Pa and T_ref = 1200 K give rho_ref = p_ref/(R T_ref) = 0.289 kg/m3 and
u_ref = sqrt(R T_ref) = 588.1 m/s; T = T_ref p*/rho*, U = u_ref (u*, v*). The published problem assumes gamma = 1.4; the real
air of the solver has gamma = 1.32 at 1200 K (`calc mixture`), so the wave strengths and positions differ somewhat. Use
the result to check the **pattern** (two shocks, two slip lines, the jet along the diagonal), not for digit-level comparison.
The SW state is the coldest (252 K); the thermo data start at 200 K, so keep an eye on `post history` (`T_min`).

## Tools
`calc mixture` (the initial and three region states: c = 676, 516, 319, 516 m/s) and `calc budget`:
dt ~ 9.5e-7 s, about 530 steps, 3.4e6 cell-updates (the region velocities are included in the signal speed: 1322 m/s).
```bash
python3 bin/nativefoam post history examples/riemann2d/foam
python3 bin/nativefoam gif examples/riemann2d/foam p -o p.gif --no-zero
python3 bin/nativefoam gif examples/riemann2d/foam T -o T.gif --cmap inferno
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
