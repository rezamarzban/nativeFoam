# h2_ch4_air_tube1d: hydrogen-methane blend in air

A fuel of 50 % H2 + 50 % CH4 (mole fractions), `phi = 1`, in air: nativeFoam balances the oxygen of the whole fuel mixture (1.25 O2 per mole of fuel). Its properties lie between hydrogen and methane: D_CJ = 1844 m/s, induction length 2.7 mm (H2-air 0.21 mm, CH4-air 14 mm), so the usual 0.1 m tube with 0.25 mm cells gives 10.7 cells per induction length.

| | |
|---|---|
| geometry | tube 100 mm long, 400 hex cells of 0.25 mm (cross-section 10 mm square, one cell across) |
| mixture | `phi = 1`, `fuel = dict(H2=0.5, CH4=0.5)`: H2 0.0719, CH4 0.0719, O2 0.1799, N2 0.6763, 101325 Pa, 300 K |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 5 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 4.3e-5`, `write_every = 1.5e-6` (29 output times) |

```bash
python3 bin/nativefoam examples/h2_ch4_air_tube1d
cd examples/h2_ch4_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

`GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.6763, O2 0.1799, H2 0.07194, CH4 0.07194; 1.0561 kg/m3, 365.27 m/s |
| Chapman-Jouguet speed D_CJ | 1843.90 m/s (Mach 5.05) |
| CJ pressure / temperature | 1.7 MPa (16.78 atm) / 2834.8 K |
| von Neumann spike | 3.09 MPa (30.49 atm), 1535.4 K |
| main CJ products (mole fractions) | N2 0.6865, H2O 0.2008, CO2 0.05276, CO 0.02028, OH 0.01246, O2 0.01224, H2 0.01095, H 0.002344, O 0.001669 |
| ZND induction length (max d xi/dx) | 2.67 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 1.84 mm / 2.63 mm / 3.72 mm |
| driver state (`calc mixture`) | 14.26 kg/m3, c = 896.14 m/s, gamma = 1.2556 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.25 mm are **10.69 cells per induction length** (verdict: "moderate");
for 20 cells per induction length h <= 0.134 mm would be needed. `calc budget`: dt ~ 1.36e-08 s, about 3.17e+03 steps, 1.27e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/h2_ch4_air_tube1d
python3 bin/nativefoam calc cj      examples/h2_ch4_air_tube1d
python3 bin/nativefoam calc znd     examples/h2_ch4_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/h2_ch4_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/h2_ch4_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/h2_ch4_air_tube1d/foam
python3 bin/nativefoam post profile examples/h2_ch4_air_tube1d/foam --from 0.000125,0.005,0 --to 0.099875,0.005,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/h2_ch4_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
