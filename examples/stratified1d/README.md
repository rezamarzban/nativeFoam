# stratified1d: layered H2-air mixture (stoichiometric | lean | rich)

Shows that `regions` can change the **composition**, not only p, T and U. A hot driver ignites a tube whose gas
changes along x; the detonation speed should follow the local mixture.

| | |
|---|---|
| geometry | tube 0.1 m long, 400 hex cells (same mesh as `tube1d`, 0.25 mm cells) |
| background | stoichiometric H2-air (`phi = 1`), 101325 Pa, 300 K, 9-species subset |
| region 0 | `box` x < 5 mm: driver, 9.119 MPa, 2000 K (20 cells) |
| region 1 | `box` 40 mm < x < 70 mm: **lean**, phi = 0.5 (H2 : O2 : N2 = 1 : 1 : 3.76), 120 cells |
| region 2 | `box` 70 mm < x: **rich**, phi = 1.5 (H2 : O2 : N2 = 3 : 1 : 3.76), 120 cells |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 4e-5`, `write_every = 1e-6` (40 output times) |

```bash
python3 bin/nativefoam examples/stratified1d
cd examples/stratified1d/foam && detonationFoam_V2.0 | tee log.solver
```
Regions are applied in order, later ones overwrite earlier ones where they overlap. Here they do not overlap, so
the driver keeps the stoichiometric composition. The H2 mass fractions written to `0/H2` are 0.02852 (stoichiometric,
including the driver), 0.01447 (lean layer) and 0.04218 (rich layer); the other species change accordingly and each
cell sums to 1. The `_lean` and `_rich` lines of `case.py` show the use of private helper variables (names starting with `_`).

## Tools: before and after the run
`nativefoam calc` takes the mixture of the case; for the layers override it with `--composition`:

| layer | D_CJ | p_CJ | T_CJ | cold density | cold sound speed |
|---|---|---|---|---|---|
| lean, phi = 0.5 | 1619 m/s (Mach 4.26) | 1.191 MPa (11.8 atm) | 2225 K | 0.983 kg/m3 | 380.0 m/s |
| stoichiometric | 1977.6 m/s (Mach 4.84) | 1.580 MPa (15.6 atm) | 2966.5 K | 0.849 kg/m3 | 408.8 m/s |
| rich, phi = 1.5 | 2090 m/s (Mach 4.80) | 1.541 MPa (15.2 atm) | 2907.8 K | 0.751 kg/m3 | 435.0 m/s |

ZND (stoichiometric, `calc znd`): induction length 0.208 mm, half-reaction 0.235 mm, xi = 0.9 at 0.852 mm; the smallest
cell (0.25 mm) is **0.83 cells per induction length**: a setup template, not a resolved detonation. `calc budget`: dt ~
1.3e-8 s, about 3.2e3 steps, 1.3e6 cell-updates.

```bash
python3 bin/nativefoam calc cj examples/stratified1d                                      # stoichiometric
python3 bin/nativefoam calc cj examples/stratified1d --composition H2:1,O2:1,N2:3.76      # lean layer
python3 bin/nativefoam calc cj examples/stratified1d --composition H2:3,O2:1,N2:3.76      # rich layer
python3 bin/nativefoam calc znd examples/stratified1d
```
After the run, compare the measured front speed with the D_CJ of the layer it is in (only meaningful if a
detonation has formed, which this coarse, short run may not show):
```bash
python3 bin/nativefoam post front   examples/stratified1d/foam --cj      # --cj uses the far-end (rich) mixture
python3 bin/nativefoam post profile examples/stratified1d/foam --from 0,0.005,0 --to 0.1,0.005,0 --fields p,T,H2 -n 200
python3 bin/nativefoam gif examples/stratified1d/foam H2 -o H2.gif --trace-first
python3 bin/nativefoam gif examples/stratified1d/foam p  -o p.gif  --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
