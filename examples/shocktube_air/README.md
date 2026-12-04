# shocktube_air: Sod-type shock tube (no chemistry, validation case)

A non-reacting check of the solver and of your installation against an exact solution.

| | |
|---|---|
| geometry | tube 1 m long, 500 hex cells in one row (`y`, `z` = 20 mm) |
| gas | air as `composition = dict(O2=0.21, N2=0.79)`, 5-species air subset of the mechanism (the reaction files are written but `chemistry = "off"`) |
| initial state | x < 0.5 m: 1e5 Pa, 348.4 K (rho = 0.996 kg/m3); x > 0.5 m: 1e4 Pa, 278.7 K (rho = 0.1245 kg/m3) |
| solver | `Euler` (inviscid), `HLLC`, all walls `slip` |
| time | `end_time = 6e-4`, `write_every = 1e-4` (6 output times) |

```bash
python3 bin/nativefoam examples/shocktube_air
cd examples/shocktube_air/foam && detonationFoam_V2.0 | tee log.solver
```
**Reference** (exact Riemann solution, ideal gas, gamma = 1.4, R = 288.19 J/kg/K; the solver's gamma varies slightly
with T, so expect agreement within a few percent, smeared over a few cells at the discontinuities). At t = 6e-4 s:

| quantity | value |
|---|---|
| pressure between contact and shock / behind the rarefaction | 30.3 kPa |
| velocity there | 294 m/s |
| shock speed | 555 m/s |
| rarefaction head / tail | x = 0.275 m / 0.487 m |
| contact discontinuity | x = 0.676 m |
| shock | x = 0.833 m |
| T left of / right of the contact | 248 K / 398 K |
| density left of / right of the contact | 0.425 / 0.265 kg/m3 |

Plot `p` against `x = (i + 0.5) * 1 m / 500` from `foam/6e-04/p` and compare. See [../tube1d/OUTPUT.md](../tube1d/OUTPUT.md)
for the files written.

Note: `chemistry = "off"` removes the DLB libraries from `controlDict`; this combination has not yet been
run (see KNOWN_ISSUES). If the solver complains, switch to `chemistry = "DLB"` (nothing reacts at these temperatures).
