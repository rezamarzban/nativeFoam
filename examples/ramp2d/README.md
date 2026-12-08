# ramp2d: Mach 2 flow over a compression ramp

A steady **oblique shock** with a known answer. It is the example for a **sheared (non-rectangular) quad mesh**: the lattice follows the floor, which
turns up by 15 degrees at x = 50 mm, and for **`slip` walls** (`floor`, `ramp`) in a supersonic flow.

| | |
|---|---|
| geometry | channel 200 x 80 mm, 100 x 40 = **4000 cells** (2 mm; the cell height shrinks from 2 mm to 1.0 mm along the ramp) |
| patches | `inlet` (40), `outlet` (40), `top` (100, `outlet`), `floor` (25, `slip`), `ramp` (75, `slip`) |
| gas | air, 101325 Pa, 300 K, moving at 695.7 m/s (Mach 2.00) everywhere at t = 0; `inlet` holds the same state |
| solver | `Euler`, `HLLC`, `chemistry = "off"`, species `N2, O2, O, N, NO` |
| time | `end_time = 6e-4` (two flow-through times of 2.9e-4 s), `write_every = 3e-5`, `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/ramp2d
cd examples/ramp2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**What to check** (oblique-shock relations for Mach 2.00, theta = 15 deg, gamma = 1.3995):

| quantity | value |
|---|---|
| shock angle to the flow | 45.3 deg (the shock leaves through the top at x = 129 mm) |
| p2 / p1 | 2.194 (222 300 Pa) |
| T2 / T1 | 1.269 (380.7 K) |
| flow direction after the shock | 15 deg (parallel to the ramp) |
| Mach number after the shock | about 1.45 |

Read the pressure along a line above the ramp with `post profile` once the flow is steady (after about 2 flow-through times); the plateau should be near 222 kPa.
Numerical smearing over 2 to 3 cells and the startup transient at the corner will blur it; this is a check of the **order of magnitude and the angle**, not of the third digit.

**Cost.** `calc budget` gives dt ~ 2.9e-7 s and 2100 steps because it ignores the free-stream velocity (`KNOWN_ISSUES.md`, item 13). With |U| + c = 1044 m/s expect
dt ~ 9.5e-8 s and about 6300 steps (2.5e7 cell-updates).
```bash
python3 bin/nativefoam gif examples/ramp2d/foam p -o p.gif --no-zero
python3 bin/nativefoam gif examples/ramp2d/foam Mach -o mach.gif
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
