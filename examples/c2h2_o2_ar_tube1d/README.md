# c2h2_o2_ar_tube1d: argon-diluted acetylene-oxygen at 20 kPa

The classical mixture for regular, 'stable' detonations in experiments and simulations: C2H2 + 2.5 O2 + 70 % argon at low pressure. The induction length at 20 kPa is 0.34 mm; the tube is only 24 mm long with 30 um cells (800 cells).

| | |
|---|---|
| geometry | tube 24 mm long, 800 hex cells of 30 um (cross-section 1.2 mm square, one cell across) |
| mixture | `composition = dict(C2H2=1, O2=2.5, AR=8.17)`: C2H2 0.0857, O2 0.2142, AR 0.7001, 20 kPa, 300 K; inert species AR (automatic) |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 0.6 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 1.1e-5`, `write_every = 5e-7` (22 output times) |

```bash
python3 bin/nativefoam examples/c2h2_o2_ar_tube1d
cd examples/c2h2_o2_ar_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
The step is very small (1.7e-9 s) because of the 30 um cells, so this is the most expensive tube of the set (about 6.5e3 steps). Argon dilution raises gamma (driver gamma = 1.39) and keeps the CJ temperature moderate in spite of the high energy release (T_CJ = 3368 K). `GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | AR 0.7001, O2 0.2142, C2H2 0.08569; 0.29711 kg/m3, 318.78 m/s |
| Chapman-Jouguet speed D_CJ | 1766.77 m/s (Mach 5.54) |
| CJ pressure / temperature | 0.436 MPa (21.79 atm) / 3367.9 K |
| von Neumann spike | 0.763 MPa (38.16 atm), 2274.6 K |
| main CJ products (mole fractions) | AR 0.6538, CO 0.1143, CO2 0.04573, O2 0.04371, H2O 0.04012, O 0.03492, OH 0.03184, H 0.0231, H2 0.01242 |
| ZND induction length (max d xi/dx) | 0.344 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 0.275 mm / 0.352 mm / 0.445 mm |
| driver state (`calc mixture`) | 20.32 kg/m3, c = 789.95 m/s, gamma = 1.3905 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 30 um are **11.46 cells per induction length** (verdict: "moderate");
for 20 cells per induction length h <= 17.2 um would be needed. `calc budget`: dt ~ 1.7e-09 s, about 6.48e+03 steps, 5.18e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/c2h2_o2_ar_tube1d
python3 bin/nativefoam calc cj      examples/c2h2_o2_ar_tube1d
python3 bin/nativefoam calc znd     examples/c2h2_o2_ar_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/c2h2_o2_ar_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/c2h2_o2_ar_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/c2h2_o2_ar_tube1d/foam
python3 bin/nativefoam post profile examples/c2h2_o2_ar_tube1d/foam --from 1.5e-05,0.0006,0 --to 0.023985,0.0006,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/c2h2_o2_ar_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
