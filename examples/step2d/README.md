# step2d: Mach 2 flow in air over a forward-facing step (inflow and pressure outlet)

A Woodward-Colella type test, non-reacting and inviscid. It is the example for the **`inlet` boundary with a prescribed
velocity** and for **`pressureOutlet`**; the other examples start from rest and use closed or zeroGradient ends.

| | |
|---|---|
| geometry | channel 300 x 100 mm, step 20 mm high from x = 60 mm to the outlet; 2.5 mm cells, 120 x 40 minus the step = **4032 cells** (2-D, extruded automatically, thickness 10 mm) |
| patches | `inlet` (x = 0); `outlet` (x = 300 mm, 80 mm high); `walls` (top, bottom, step: one patch, `slip`) |
| gas | air, `composition = dict(O2=0.21, N2=0.79)`, 5-species air subset, 101325 Pa, 300 K, **everywhere moving at 695 m/s** (`velocity`) |
| `inlet` | `type="inlet"`, `U=(695,0,0)`, `p=101325`, `T=300`: all fixed, as a supersonic inflow requires |
| `outlet` | `type="pressureOutlet"`, `p=101325`: fixes p, zeroGradient for T and U |
| solver | `Euler`, `HLLC`, `chemistry = "off"` |
| time | `end_time = 6e-4` (1.4 flow-through times of 4.3e-4 s), `write_every = 3e-5` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/step2d
cd examples/step2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**The outlet.** Fixing p at an exit through which the flow leaves supersonically is over-specified; where the flow
stays supersonic it normally does no harm, but the usual choice is zeroGradient. Change `type="pressureOutlet"` to
`outlet="outlet"` (one word) and compare the two runs near the right boundary. Neither combination has been run yet
(`KNOWN_ISSUES.md`, item 2).

**Reference.** Free stream: c = 347.84 m/s, gamma = 1.3995, so U = 695 m/s is Mach 1.998. A normal shock at this Mach number
(Rankine-Hugoniot, same gamma) gives p2/p1 = 4.49, rho2/rho1 = 2.66, T2/T1 = 1.69, M2 = 0.578; the stagnation (pitot)
pressure behind it is 5.63 x p1 = 570 kPa. In a steady flow the pressure on the step face below the bow shock should be
of this order. The flow need not be steady after 1.4 flow-through times, so use this as an order of magnitude, not an
acceptance threshold.

## Tools: before and after the run
```bash
python3 bin/nativefoam calc mixture examples/step2d      # rho = 1.172 kg/m3, c = 347.84 m/s, gamma = 1.3995
python3 bin/nativefoam calc budget  examples/step2d
```
`calc budget` takes only the sound speed (347.8 m/s) as the signal speed and **does not know the inflow velocity**, so
it reports dt ~ 7.2e-7 s and ~830 steps. With |U| + c = 1043 m/s the estimate is dt ~ 2.4e-7 s (Co 0.1, h = 2.5 mm), i.e.
about 2.5e3 steps (1e7 cell-updates). `calc cj` does not apply (air releases no chemical energy).

After the run:
```bash
python3 bin/nativefoam post info    examples/step2d/foam
python3 bin/nativefoam post probe   examples/step2d/foam --at 0.05875,0.00875,0 --fields p,T,Mach     # next to the step face, bottom
python3 bin/nativefoam post profile examples/step2d/foam --from 0.001,0.05,0 --to 0.299,0.05,0 --fields p,Mach -n 150
python3 bin/nativefoam gif examples/step2d/foam p    -o p.gif    --no-zero
python3 bin/nativefoam gif examples/step2d/foam Mach -o mach.gif
```
`post front` and the log line `Leading shock location` are not meaningful here (the ambient pressure is the free-stream
pressure and the detector needs p > 101425 Pa; `shock_stop_x` is not used). The step cells are not part of the mesh
(grey in the GIF). Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
