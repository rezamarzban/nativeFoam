# ch4_air_tube1d: methane-air detonation tube

The standard test mixture of gas explosions: stoichiometric methane in air. Methane is far less sensitive than hydrogen or acetylene: its ZND induction length at 1 atm is **14 mm** (H2-air: 0.2 mm), so the tube is 0.4 m long with 1 mm cells.

| | |
|---|---|
| geometry | tube 400 mm long, 400 hex cells of 1 mm (cross-section 10 mm square, one cell across) |
| mixture | stoichiometric CH4-air by `phi = 1`, `fuel = dict(CH4=1)`, `oxidizer = dict(O2=1, N2=3.76)`: CH4 0.0951, O2 0.1901, N2 0.7148, 101325 Pa, 300 K |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions (`mechanism = "GRI30"`) |
| driver | `box` x < 20 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 1.8e-4` (the front needs about 1.8e-4 s for 0.32 m at D_CJ), `write_every = 6e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/ch4_air_tube1d
cd examples/ch4_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

**Initiation.** A 20 mm, 90 atm driver is a small energy source for a gas with a 14 mm induction length; whether it starts a detonation or leaves a decaying shock-flame complex is open (direct initiation of methane-air needs far more energy than the hydrogen examples). Make the driver longer (raise `max` of the box region) or hotter if you want to force it, and watch `post front --cj` for a front speed near D_CJ.
`GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.7148, O2 0.1901, CH4 0.09506; 1.1225 kg/m3, 353.9 m/s |
| Chapman-Jouguet speed D_CJ | 1810.60 m/s (Mach 5.12) |
| CJ pressure / temperature | 1.74 MPa (17.17 atm) / 2800.1 K |
| von Neumann spike | 3.18 MPa (31.40 atm), 1534.4 K |
| main CJ products (mole fractions) | N2 0.7004, H2O 0.1721, CO2 0.07027, CO 0.02287, O2 0.01251, OH 0.01059, H2 0.008037, H 0.001759, O 0.001457 |
| ZND induction length (max d xi/dx) | 14.2 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 12.4 mm / 14.2 mm / 15.6 mm |
| driver state (`calc mixture`) | 15.15 kg/m3, c = 864.97 m/s, gamma = 1.2433 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 1 mm are **14.23 cells per induction length** (verdict: "moderate");
for 20 cells per induction length h <= 0.711 mm would be needed. `calc budget`: dt ~ 5.52e-08 s, about 3.26e+03 steps, 1.3e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/ch4_air_tube1d
python3 bin/nativefoam calc cj      examples/ch4_air_tube1d
python3 bin/nativefoam calc znd     examples/ch4_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/ch4_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/ch4_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/ch4_air_tube1d/foam
python3 bin/nativefoam post profile examples/ch4_air_tube1d/foam --from 0.0005,0.005,0 --to 0.3995,0.005,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/ch4_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
