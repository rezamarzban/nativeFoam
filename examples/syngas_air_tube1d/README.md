# syngas_air_tube1d: syngas (CO + H2) in air

A fuel mixture of 50 % CO and 50 % H2 (mole fractions) in air, `phi = 1`: `fuel = dict(CO=0.5, H2=0.5)`. Only the **13 species** of the CO/H2 chemistry are kept (H2 H O O2 OH H2O HO2 H2O2 CO CO2 HCO N2 AR, 41 reactions), the smallest and cheapest GRI sub-mechanism of the set. The induction length is 0.30 mm; the tube is 20 mm long, 600 cells of 33 um.

| | |
|---|---|
| geometry | tube 20 mm long, 600 hex cells of 33.3 um (cross-section 1.33 mm square, one cell across) |
| mixture | `phi = 1`, `fuel = dict(CO=0.5, H2=0.5)`: CO 0.1479, H2 0.1479, O2 0.1479, N2 0.5562, 101325 Pa, 300 K |
| mechanism | 13 species / 41 reactions of GRI-Mech 3.0 (H2 H O O2 OH H2O HO2 H2O2 CO CO2 HCO N2 AR) |
| driver | `box` x < 0.667 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 9e-6`, `write_every = 3e-7` (30 output times) |

```bash
python3 bin/nativefoam examples/syngas_air_tube1d
cd examples/syngas_air_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
The mixture is dry. In practice CO burns through water-assisted routes (OH from H2O), but here H2 provides the radicals. `GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | N2 0.5562, H2 0.1479, O2 0.1479, CO 0.1479; 1.0057 kg/m3, 375.58 m/s |
| Chapman-Jouguet speed D_CJ | 1801.58 m/s (Mach 4.80) |
| CJ pressure / temperature | 1.56 MPa (15.41 atm) / 2896.4 K |
| von Neumann spike | 2.76 MPa (27.26 atm), 1511.0 K |
| main CJ products (mole fractions) | N2 0.6305, H2O 0.151, CO2 0.1216, CO 0.04608, O2 0.02245, OH 0.01486, H2 0.007963, O 0.002971, H 0.002565 |
| ZND induction length (max d xi/dx) | 0.303 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 0.274 mm / 0.387 mm / 1.8 mm |
| driver state (`calc mixture`) | 13.58 kg/m3, c = 934.39 m/s, gamma = 1.2998 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 33.3 um are **9.09 cells per induction length** (verdict: "coarse");
for 20 cells per induction length h <= 15.1 um would be needed. `calc budget`: dt ~ 1.85e-09 s, about 4.86e+03 steps, 2.92e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/syngas_air_tube1d
python3 bin/nativefoam calc cj      examples/syngas_air_tube1d
python3 bin/nativefoam calc znd     examples/syngas_air_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/syngas_air_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/syngas_air_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/syngas_air_tube1d/foam
python3 bin/nativefoam post profile examples/syngas_air_tube1d/foam --from 1.667e-05,0.000665,0 --to 0.0199833,0.000665,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/syngas_air_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
