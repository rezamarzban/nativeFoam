# shocktube_heliumargon: helium-driven argon shock tube (no chemistry, two gases)

A non-reacting check with **two different gases**: the contact discontinuity separates helium from argon, so the
solver's species transport is exercised as well. Both gases are monatomic (gamma = 5/3), hence the classical
single-gamma Riemann solution is exact for the ideal-gas model (only the gas constant differs left and right).

| | |
|---|---|
| geometry | tube 1 m long, 500 hex cells in one row (`y`, `z` = 20 mm); same mesh as `shocktube_air` |
| initial state | x < 0.5 m: helium, 1e6 Pa, 300 K (region with `composition = dict(HE=1)`); x > 0.5 m: argon, 1e5 Pa, 300 K |
| species | `AR`, `HE` plus the five air species as inactive bystanders (see note) |
| solver | `Euler` (inviscid), `HLLC`, all walls `slip`, `chemistry = "off"` |
| time | `end_time = 4e-4`, `write_every = 5e-5` (8 output times) |

```bash
python3 bin/nativefoam examples/shocktube_heliumargon
cd examples/shocktube_heliumargon/foam && detonationFoam_V2.0 | tee log.solver
```

**Why the air species?** nativeFoam refuses a sub-mechanism without a single reaction, and the noble gases have none.
The five air species (`N2 O2 O N NO`) therefore stay in the files with zero mass fraction; `chemistry = "off"` keeps the
chemistry out of the run. The case works the same without them with a custom mechanism (`mechanism = dict(...)`).

**Reference** (`exact.py`, exact Riemann solution, `python3 examples/shocktube_heliumargon/exact.py 4e-4`):

| quantity at t = 4e-4 s | exact value |
|---|---|
| pressure between rarefaction and shock | 511 kPa |
| gas velocity there (= contact speed) | 384 m/s |
| shock speed | 668 m/s (Mach 2.07 in argon) |
| rarefaction head / tail | x = 0.092 m / 0.297 m |
| contact discontinuity | x = 0.654 m |
| shock | x = 0.767 m |
| density left / right of the contact | 1.073 kg/m3 (He) / 3.769 kg/m3 (Ar) |
| temperature left / right of the contact | 229 K (He) / 651 K (Ar) |

The head reaches the left wall at about 4.9e-4 s, so `end_time` stops before the first reflection.
`tools/shocktube_check.py` assumes one gas (one gas constant) and is **not** usable here; use `exact.py` instead:
```bash
python3 examples/shocktube_heliumargon/exact.py 4e-4 --csv exact.csv          # x, p, T, rho, Ux in the 500 cell centres
python3 bin/nativefoam post profile examples/shocktube_heliumargon/foam --time 4e-04 \
    --from 0,0.01,0 --to 1,0.01,0 --fields p,T,rho,Ux -n 100 --csv numerical.csv
```
Expect agreement within a few percent, smeared over a few cells at the contact and the shock (the contact is
smeared more than the shock). Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).

**The solver's shock detector works here.** Unlike `shocktube_air`, the pressure behind the shock (511 kPa) exceeds
detonationFoam's fixed 101425 Pa threshold while the argon ahead of it (1e5 Pa) does not, so `Leading shock location` in
the log and `nativefoam post front` should follow the shock (668 m/s).

## Tools: before and after the run
```bash
python3 bin/nativefoam calc mixture examples/shocktube_heliumargon     # both initial states
python3 bin/nativefoam calc budget  examples/shocktube_heliumargon
python3 bin/nativefoam calc cj      examples/shocktube_heliumargon     # -> "no detonation (CJ state) exists"
```
`calc mixture`: argon (1e5 Pa, 300 K) rho = 1.6016 kg/m3, c = 322.6 m/s, gamma = 1.6667; helium driver (1e6 Pa,
300 K) rho = 1.605 kg/m3, c = 1019.1 m/s, gamma = 1.6667. `calc budget`: dt ~ 2.0e-7 s (cell 2 mm, Co 0.1, helium
sound speed), about 2.0e3 steps, 1.0e6 cell-updates.

After the run:
```bash
python3 bin/nativefoam post front   examples/shocktube_heliumargon/foam
python3 bin/nativefoam post history examples/shocktube_heliumargon/foam
python3 bin/nativefoam post integrals examples/shocktube_heliumargon/foam --species   # HE and AR masses are conserved
python3 bin/nativefoam gif examples/shocktube_heliumargon/foam T -o T.gif --trace-first
python3 bin/nativefoam gif examples/shocktube_heliumargon/foam rho -o rho.gif --trace-first
```
