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
with T, so expect agreement within a few percent, smeared over a few cells at the discontinuities). At t = 6e-4 s
the positions below are **read from the fields** (`foam/6e-04/p`, `rho`), not from the solver log:

| quantity | exact value |
|---|---|
| pressure between contact and shock | 30.3 kPa |
| velocity there | 294 m/s |
| shock speed | 555 m/s |
| rarefaction head / tail | x = 0.275 m / 0.487 m |
| contact discontinuity | x = 0.676 m |
| shock | x = 0.833 m |
| T left of / right of the contact | 248 K / 398 K |
| density left of / right of the contact | 0.425 / 0.265 kg/m3 |

**Automatic comparison:**
```bash
python3 tools/shocktube_check.py examples/shocktube_air/foam            # latest time, prints a table
python3 tools/shocktube_check.py examples/shocktube_air/foam 6e-04 --csv profile.csv   # x, p, T, rho, U + exact
```
It reads the fields, finds head, contact and shock, and prints exact vs measured values (positions in cells,
plateaus in %). Positions agree within a few cells, plateaus within a few %.

**Reading the solver log.** Two lines are useful here:
```
min/max(p) = 10000, 100000          # the initial states: nothing leaves this range
min/max(T) = 247.6, 398.24          # exact solution: 247.7 K (left of contact) and 397.6 K (right of it)
```
`Leading shock location = 0 m` is **expected and meaningless** for this case. detonationFoam computes that number
as the largest x of a cell with `p > 101425 Pa` (a hard-coded 1 atm + 100 Pa), and the highest pressure in this
tube is 1e5 Pa, so no cell qualifies. It is not the position of the shock (0.833 m at 6e-4 s); get that from
the field files or `tools/shocktube_check.py`. The same diagnostic is why `shock_stop_x` is not used here.

Plot `p` against `x = (i + 0.5) * 1 m / 500` from `foam/6e-04/p` and compare. See [../tube1d/OUTPUT.md](../tube1d/OUTPUT.md)
for the files written.

Note: `chemistry = "off"` removes the DLB libraries from `controlDict`; this combination has not yet been
run (see KNOWN_ISSUES). If the solver complains, switch to `chemistry = "DLB"` (nothing reacts at these temperatures).

## Tools: before and after the run
```bash
python3 bin/nativefoam calc mixture examples/shocktube_air     # both initial states
python3 bin/nativefoam calc budget  examples/shocktube_air
python3 bin/nativefoam calc cj      examples/shocktube_air     # -> "no detonation (CJ state) exists": air releases no energy
```
`calc mixture`: right state (1e4 Pa, 278.7 K) rho = 0.1245 kg/m3, c = 335.5 m/s, gamma = 1.401; left state
(1e5 Pa, 348.4 K) rho = 0.996 kg/m3, c = 374.4 m/s, gamma = 1.396. `calc budget`: dt ~ 5.3e-7 s (cell 2 mm,
Co 0.1), about 1.1e3 steps, 5.6e5 cell-updates.

After the run:
```bash
python3 tools/shocktube_check.py examples/shocktube_air/foam --csv profile.csv   # exact-solution comparison
python3 bin/nativefoam post profile examples/shocktube_air/foam --from 0,0.01,0 --to 1,0.01,0 --fields p,T,rho,Ux -n 100 --csv line.csv
python3 bin/nativefoam post history examples/shocktube_air/foam
python3 bin/nativefoam gif examples/shocktube_air/foam p   -o p.gif   --trace-first --no-zero
python3 bin/nativefoam gif examples/shocktube_air/foam rho -o rho.gif --trace-first
python3 bin/nativefoam gif examples/shocktube_air/foam Mach -o mach.gif
```
`post front` is not meaningful here (the solver's shock detector needs p > 101425 Pa, see above); read
positions from the fields or with `shocktube_check.py`.

