# c2h4_o2_tube1d: ethylene-oxygen at 10 kPa (no diluent)

The fastest mixture of the set: C2H4 + 3 O2 has D_CJ = 2264 m/s (Mach 6.9) and a CJ temperature of 3480 K, which is why the thermodynamic data of the built-in GRI30 reach 6000 K. A low pressure (10 kPa) keeps the reaction zone, 2 mm, long enough to resolve with 0.2 mm cells.

| | |
|---|---|
| geometry | tube 100 mm long, 500 hex cells of 0.2 mm (cross-section 8 mm square, one cell across) |
| mixture | `composition = dict(C2H4=1, O2=3)`: C2H4 0.25, O2 0.75, 10 kPa, 300 K |
| mechanism | the C/H/O set of GRI-Mech 3.0 without nitrogen chemistry: 32 species (H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR), 186 of the 325 reactions |
| driver | `box` x < 4 mm (the first 20 cells): 9.119 MPa (90 atm), 2000 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 3.5e-5`, `write_every = 1e-6` (35 output times) |

```bash
python3 bin/nativefoam examples/c2h4_o2_tube1d
cd examples/c2h4_o2_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

**Inert species.** The mixture contains none of N2, AR, HE, so `inert = "N2"` is set explicitly; N2 is in the species list with mass fraction 0 everywhere. Whether the solver is happy with an inert species of zero mass fraction is untested (`KNOWN_ISSUES.md` item 24). `GRI30` is the built-in GRI-Mech 3.0 (53 species, 325 reactions, thermo valid to 5000-6000 K, see `docs/GRI30.md`); the `species` list picks a sub-mechanism, so there is no NOx chemistry and N2 is an inert diluent. CH2(S) is called `CH2S`.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism (idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture (mole fractions), density, sound speed | O2 0.75, C2H4 0.25; 0.12433 kg/m3, 328.23 m/s |
| Chapman-Jouguet speed D_CJ | 2264.09 m/s (Mach 6.90) |
| CJ pressure / temperature | 0.305 MPa (30.47 atm) / 3480.1 K |
| von Neumann spike | 0.577 MPa (57.73 atm), 1903.4 K |
| main CJ products (mole fractions) | CO 0.2562, H2O 0.1945, OH 0.1153, O2 0.1064, CO2 0.09786, O 0.08759, H 0.08033, H2 0.06172 |
| ZND induction length (max d xi/dx) | 1.98 mm |
| ZND xi = 0.1 / 0.5 / 0.9 reached at | 1.73 mm / 1.95 mm / 2 mm |
| driver state (`calc mixture`) | 17.01 kg/m3, c = 791.08 m/s, gamma = 1.1671 |

**Resolution check** (`calc znd`, tens of seconds): the cells of 0.2 mm are **9.89 cells per induction length** (verdict: "coarse");
for 20 cells per induction length h <= 98.9 um would be needed. `calc budget`: dt ~ 8.83e-09 s, about 3.96e+03 steps, 1.98e+06 cell-updates.

```bash
python3 bin/nativefoam calc mixture examples/c2h4_o2_tube1d
python3 bin/nativefoam calc cj      examples/c2h4_o2_tube1d
python3 bin/nativefoam calc znd     examples/c2h4_o2_tube1d          # about 1 min with this sub-mechanism
python3 bin/nativefoam calc budget  examples/c2h4_o2_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/c2h4_o2_tube1d/foam --cj          # front speed / D_CJ
python3 bin/nativefoam post history examples/c2h4_o2_tube1d/foam
python3 bin/nativefoam post profile examples/c2h4_o2_tube1d/foam --from 0.0001,0.004,0 --to 0.0999,0.004,0 --fields p,T -n 200
python3 bin/nativefoam gif examples/c2h4_o2_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); the GRI-Mech 3.0 data were checked against Cantera, not against the solver (`docs/GRI30.md`).
