# c3h8_air_tube1d: propane-air detonation tube

Propane is the heaviest fuel of GRI-Mech 3.0 (C3H7 and C3H8 are its only C3 species). The sub-mechanism is the C/H/O set plus these two: 34 species, 200 reactions. The induction length of the stoichiometric mixture at 1 atm is 2.3 mm.

| | |
|---|---|
| geometry | tube 150 mm long, 600 hex cells of 0.25 mm (cross-section 10 mm square, one cell across) |
| mixture | stoichiometric C3H8-air by `phi = 1`, `fuel = dict(C3H8=1)`: C3H8 0.0403, O2 0.2016, N2 0.7581, 101325 Pa, 300 K |
| mechanism | the C/H/O set plus C3H7 and C3H8: 34 species (the 32 of the other examples + C3H7 C3H8), 200 of the 325 reactions |
| driver | `box` x < 5 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 6.6e-5`, `write_every = 2.2e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/c3h8_air_tube1d
cd examples/c3h8_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

`GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`. Propane chemistry in GRI-Mech 3.0 was not designed for fuel-rich or high-pressure propane; treat the C3 part as the least validated of the set.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.7581, O2 0.2016, C3H8 0.04032; 1.197 kg/m3, 340.22 m/s |
| Chapman-Jouguet speed D_CJ | 1808.11 m/s (Mach 5.31) |
| CJ pressure / temperature | 1.85 MPa (18.25 atm) / 2844.9 K |
| von Neumann spike | 3.41 MPa (33.69 atm), 1552.8 K |
| main CJ products (mole fractions) | N2 0.7119, H2O 0.1383, CO2 0.08425, CO 0.02934, O2 0.01488, OH 0.01089, H2 0.006811, H 0.001835, O 0.001833 |
| ZND induction length (max d xi/dx) | 2.3 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 1.71 mm / 2.3 mm / 3.69 mm |
| driver state (`calc mixture`) | 16.16 kg/m3, c = 834.43 m/s, gamma = 1.2338 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.25 mm are **9.19 cells per induction length** (verdict: "coarse");
for 20 cells per induction length h <= 0.115 mm would be needed. `calc budget`: dt ~ 1.38e-08 s, about 4.77e+03 steps, 2.86e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/c3h8_air_tube1d
python3 bin/nativefoam calc cj      examples/c3h8_air_tube1d
python3 bin/nativefoam calc znd     examples/c3h8_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/c3h8_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/c3h8_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/c3h8_air_tube1d/foam
python3 bin/nativefoam post profile examples/c3h8_air_tube1d/foam --from 0.000125,0.005,0 --to 0.149875,0.005,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/c3h8_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
