# tadmor_sod1d: the Sod air shock tube with the `Tadmor` flux

`shocktube_air` with **one change**: `flux_scheme = "Tadmor"` instead of `"HLLC"`. Same mesh, states and times, so the two
runs can be compared directly. `Tadmor` is the only flux scheme of nativeFoam that no example had used before (the AUSM
schemes stopped the solver silently in CI, `KNOWN_ISSUES.md` item 19), so the first run of this case is a test of the scheme too.

| | |
|---|---|
| geometry | tube 1 m long, 500 hex cells (same mesh as `shocktube_air`) |
| gas | air, `composition = dict(O2=0.21, N2=0.79)`, 5-species subset, `chemistry = "off"` |
| initial state | x < 0.5 m: 1e5 Pa, 348.4 K; x > 0.5 m: 1e4 Pa, 278.7 K |
| solver | `Euler`, **`Tadmor`**, reconstruction `Minmod` (default), all walls `slip` |
| time | `end_time = 6e-4`, `write_every = 1e-4` (6 output times) |

```bash
python3 bin/nativefoam examples/tadmor_sod1d
cd examples/tadmor_sod1d/foam && detonationFoam_V2.0 | tee log.solver
```
The generated case differs from that of `shocktube_air` in one line of `system/fvSchemes` (`fluxScheme Tadmor;`). If the
solver log stops right after `Selecting fluxScheme: Tadmor` without an error, it is the symptom described in item 19; use `HLLC`.

**Reference.** The exact Riemann solution is the one of `shocktube_air` (ideal gas, gamma = 1.4; at t = 6e-4 s): p between
contact and shock 30.3 kPa, u = 294 m/s, shock speed 555 m/s, rarefaction head / tail at x = 0.275 / 0.487 m, contact at
x = 0.676 m, shock at x = 0.833 m. Compare the two schemes:
```bash
python3 tools/shocktube_check.py examples/tadmor_sod1d/foam 6e-04 --csv tadmor.csv
python3 tools/shocktube_check.py examples/shocktube_air/foam 6e-04 --csv hllc.csv
```
Central schemes such as Tadmor are usually more diffusive at the contact than HLLC (a wider smear of the density step);
look at the width of the contact in the two CSV files rather than at the plateau values. As in `shocktube_air`, the log line
`Leading shock location = 0 m` is expected and meaningless (the pressure never exceeds 101425 Pa).

## Tools
```bash
python3 bin/nativefoam calc mixture examples/tadmor_sod1d      # right: rho = 0.1245 kg/m3, c = 335.5 m/s; left: rho = 0.996, c = 374.4
python3 bin/nativefoam calc budget  examples/tadmor_sod1d      # dt ~ 5.3e-7 s, about 1.1e3 steps, 5.6e5 cell-updates
python3 bin/nativefoam post profile examples/tadmor_sod1d/foam --from 0,0.01,0 --to 1,0.01,0 --fields p,T,rho,Ux -n 100 --csv line.csv
python3 bin/nativefoam gif examples/tadmor_sod1d/foam rho -o rho.gif --trace-first
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
