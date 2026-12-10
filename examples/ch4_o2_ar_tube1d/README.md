# ch4_o2_ar_tube1d: argon-diluted methane-oxygen at 50 kPa

Methane burnt with pure oxygen and diluted with 70 % argon, a common laboratory mixture: CH4 + 2 O2 + 7 Ar at 50 kPa. The induction length is 0.79 mm (the reaction is then slow to finish: xi = 0.9 only at 2.2 mm); the tube is 80 mm long with 0.1 mm cells.

| | |
|---|---|
| geometry | tube 80 mm long, 800 hex cells of 0.1 mm (cross-section 4 mm square, one cell across) |
| mixture | `composition = dict(CH4=1, O2=2, AR=7)`: CH4 0.1, O2 0.2, AR 0.7, 50 kPa, 300 K; inert AR (automatic) |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 2 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 3.6e-5`, `write_every = 1.2e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/ch4_o2_ar_tube1d
cd examples/ch4_o2_ar_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

`GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | AR 0.7, O2 0.2, CH4 0.1; 0.72101 kg/m3, 325.72 m/s |
| Chapman-Jouguet speed D_CJ | 1725.47 m/s (Mach 5.30) |
| CJ pressure / temperature | 1.01 MPa (20.17 atm) / 3159.7 K |
| von Neumann spike | 1.78 MPa (35.62 atm), 2068.7 K |
| main CJ products (mole fractions) | AR 0.6604, H2O 0.1467, CO 0.04987, CO2 0.04447, OH 0.02972, O2 0.02619, H2 0.02132, H 0.01157, O 0.009708 |
| ZND induction length (max d xi/dx) | 0.786 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 0.562 mm / 0.779 mm / 2.22 mm |
| driver state (`calc mixture`) | 19.73 kg/m3, c = 789.53 m/s, gamma = 1.3483 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.1 mm are **7.86 cells per induction length** (verdict: "coarse");
for 20 cells per induction length h <= 39.3 um would be needed. `calc budget`: dt ~ 5.8e-09 s, about 6.21e+03 steps, 4.97e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/ch4_o2_ar_tube1d
python3 bin/nativefoam calc cj      examples/ch4_o2_ar_tube1d
python3 bin/nativefoam calc znd     examples/ch4_o2_ar_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/ch4_o2_ar_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/ch4_o2_ar_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/ch4_o2_ar_tube1d/foam
python3 bin/nativefoam post profile examples/ch4_o2_ar_tube1d/foam --from 5e-05,0.002,0 --to 0.07995,0.002,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/ch4_o2_ar_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
