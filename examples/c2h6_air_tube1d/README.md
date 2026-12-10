# c2h6_air_tube1d: ethane-air detonation tube

Stoichiometric ethane in air: induction length 2.8 mm, D_CJ = 1811 m/s, between methane (14 mm) and propane (2.3 mm) in sensitivity. 0.15 m tube, 600 cells of 0.25 mm.

| | |
|---|---|
| geometry | tube 150 mm long, 600 hex cells of 0.25 mm (cross-section 10 mm square, one cell across) |
| mixture | stoichiometric C2H6-air by `phi = 1`, `fuel = dict(C2H6=1)`: C2H6 0.0566, O2 0.1982, N2 0.7452, 101325 Pa, 300 K |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 5 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 6.6e-5`, `write_every = 2.2e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/c2h6_air_tube1d
cd examples/c2h6_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

`GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.7452, O2 0.1982, C2H6 0.05663; 1.1748 kg/m3, 344.4 m/s |
| Chapman-Jouguet speed D_CJ | 1810.77 m/s (Mach 5.26) |
| CJ pressure / temperature | 1.82 MPa (17.97 atm) / 2837.1 K |
| von Neumann spike | 3.35 MPa (33.07 atm), 1552.6 K |
| main CJ products (mole fractions) | N2 0.7084, H2O 0.1478, CO2 0.07995, CO 0.02771, O2 0.01431, OH 0.01099, H2 0.007263, H 0.001858, O 0.001758 |
| ZND induction length (max d xi/dx) | 2.77 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 2.16 mm / 2.77 mm / 4.13 mm |
| driver state (`calc mixture`) | 15.86 kg/m3, c = 843.61 m/s, gamma = 1.2377 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.25 mm are **11.10 cells per induction length** (verdict: "moderate");
for 20 cells per induction length h <= 0.139 mm would be needed. `calc budget`: dt ~ 1.38e-08 s, about 4.78e+03 steps, 2.87e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/c2h6_air_tube1d
python3 bin/nativefoam calc cj      examples/c2h6_air_tube1d
python3 bin/nativefoam calc znd     examples/c2h6_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/c2h6_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/c2h6_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/c2h6_air_tube1d/foam
python3 bin/nativefoam post profile examples/c2h6_air_tube1d/foam --from 0.000125,0.005,0 --to 0.149875,0.005,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/c2h6_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
