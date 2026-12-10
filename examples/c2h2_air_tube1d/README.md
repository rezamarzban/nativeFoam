# c2h2_air_tube1d: acetylene-air detonation tube

Acetylene is the most detonable fuel of this set: the induction length of the stoichiometric mixture at 1 atm is **1.06 mm**, 13 times shorter than methane's, and the CJ temperature reaches 3149 K. The tube is 50 mm long with 0.1 mm cells.

| | |
|---|---|
| geometry | tube 50 mm long, 500 hex cells of 0.1 mm (cross-section 4 mm square, one cell across) |
| mixture | stoichiometric C2H2-air by `phi = 1`, `fuel = dict(C2H2=1)`: C2H2 0.0775, O2 0.1938, N2 0.7287, 101325 Pa, 300 K |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 2 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 2e-5`, `write_every = 1e-6` (20 output times) |

```bash
python3 bin/nativefoam examples/c2h2_air_tube1d
cd examples/c2h2_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

`Euler` is used here (no viscous terms): acetylene-air detonations are far from viscous effects at this scale, and it avoids the transport fit of the mechanism. `GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.7287, O2 0.1938, C2H2 0.07752; 1.1631 kg/m3, 346.49 m/s |
| Chapman-Jouguet speed D_CJ | 1879.21 m/s (Mach 5.42) |
| CJ pressure / temperature | 1.95 MPa (19.20 atm) / 3148.7 K |
| von Neumann spike | 3.55 MPa (35.00 atm), 1693.2 K |
| main CJ products (mole fractions) | N2 0.7229, CO2 0.08841, CO 0.06539, H2O 0.06078, O2 0.02903, OH 0.0163, O 0.007112, H2 0.005841, H 0.004229 |
| ZND induction length (max d xi/dx) | 1.06 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 0.963 mm / 1.06 mm / 2.19 mm |
| driver state (`calc mixture`) | 15.7 kg/m3, c = 856.69 m/s, gamma = 1.2637 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.1 mm are **10.58 cells per induction length** (verdict: "moderate");
for 20 cells per induction length h <= 52.9 um would be needed. `calc budget`: dt ~ 5.32e-09 s, about 3.76e+03 steps, 1.88e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/c2h2_air_tube1d
python3 bin/nativefoam calc cj      examples/c2h2_air_tube1d
python3 bin/nativefoam calc znd     examples/c2h2_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/c2h2_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/c2h2_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/c2h2_air_tube1d/foam
python3 bin/nativefoam post profile examples/c2h2_air_tube1d/foam --from 5e-05,0.002,0 --to 0.04995,0.002,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/c2h2_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
