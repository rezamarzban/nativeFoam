# jet2d: sonic helium jet into air

An under-expanded jet (barrel shocks, Mach disc) from a slot, planar, half domain with a symmetry axis. It is the example
for an **`inlet` boundary with its own gas** (`composition=dict(HE=1)` on the inlet, air in the domain), for a **`wall`
and an `inlet` on the same side of the domain** (two patches), and for the `HLLC` flux.

> An earlier version of this example used the `AUSMPlus` flux. `detonationFoam_V2.0` stopped right after the log line
> "Selecting fluxScheme: AUSMPlus" (no error message, no time loop; see `KNOWN_ISSUES.md`, item 19), so it now uses `HLLC`.

| | |
|---|---|
| geometry | 60 x 30 mm, 120 x 60 quad cells of 0.5 mm = **7200 cells**, extruded automatically (thickness 2 mm) |
| patches | `inlet` (x = 0, y < 2.5 mm: 5 faces); `nozzlewall` (x = 0, y > 2.5 mm: 55 faces, `wall`); `axis` (y = 0, `symmetry`); `ambient` (top and right, 180 faces, `pressureOutlet`, 101325 Pa) |
| domain gas | air at rest, 101325 Pa, 300 K, species `HE, N2, O2, O, N, NO` (helium only enters through `inlet`) |
| `inlet` | `U = (1019, 0, 0)`, `p = 3e5`, `T = 300`, `composition = dict(HE=1)` |
| solver | `Euler`, `HLLC`, `chemistry = "off"` |
| time | `end_time = 1e-4` (the jet crosses the domain in about 6e-5 s), `write_every = 5e-6`, `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/jet2d
cd examples/jet2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**The inlet state.** Helium at 300 K and 3 bar has c = 1019.1 m/s and gamma = 5/3 (`calc mixture --species HE,N2,O2,O,N,NO
--composition HE:1 --T 300 --p 300000`), so U = 1019 m/s is Mach 1.00: a choked exit. The static pressure ratio
3e5 / 101325 = 2.96 makes the jet under-expanded; the stagnation pressure behind it is p* / 0.487 = 6.2 bar. The inlet
fixes `U`, `p`, `T` and the composition, as a sonic inflow requires. Helium and air do not diffuse in the Euler model, so
the interface between them is only smeared numerically; this is a flow-structure test, not a mixing study.

**Cost.** `calc budget` uses the ambient sound speed only (348 m/s) and reports dt ~ 1.4e-7 s and about 700 steps. With the inlet
(|U| + c = 2038 m/s) the estimate is dt ~ 2.5e-8 s, about **4000 steps** (3e7 cell-updates); see `KNOWN_ISSUES.md`, item 13.
Species outside the five air species and helium are not present, so the 6-species file set is small and fast.

## Tools
```bash
python3 bin/nativefoam post history examples/jet2d/foam
python3 bin/nativefoam post probe   examples/jet2d/foam --at 0.03,0,0 --fields p,Mach
python3 bin/nativefoam gif examples/jet2d/foam Mach -o mach.gif --cmap jet
python3 bin/nativefoam gif examples/jet2d/foam HE -o he.gif --range 0,1
```
(`HE` is the helium mass-fraction field; the GIF scale is fixed to 0..1). Mirror the half jet in
ParaView (*Reflect*, plane y = 0). Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); fixed-value `inlet` + `pressureOutlet` on a jet with a
different gas is exactly the kind of combination whose first run is the real test.
