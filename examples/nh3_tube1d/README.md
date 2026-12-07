# nh3_tube1d: partially cracked ammonia + O2 with the full 33-species mechanism

The same 1-D tube as `tube1d`, but with the **complete built-in `NH3-33` mechanism** (33 species, 251 reactions, no
`species` line) and an ammonia mixture instead of H2-air.

| | |
|---|---|
| geometry | tube 0.1 m long, 400 hex cells (same mesh as `tube1d`) |
| mixture | NH3 cracked to 30 % (NH3 -> 1/2 N2 + 3/2 H2) plus the stoichiometric O2: `composition = dict(NH3=0.70, H2=0.45, N2=0.15, O2=0.75)`, 101325 Pa, 300 K |
| driver | `box` x < 5 mm: 9.119 MPa, 2000 K (20 cells) |
| mechanism | all 33 species / 251 reactions of `NH3-33`, inert species `N2` (chosen automatically) |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 3e-5`, `write_every = 1e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/nh3_tube1d
cd examples/nh3_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
The mixture is built for this example (the cracking fraction in the name of the detonationFoam tutorial is the reason
for the 30 %); it is **not** copied from the tutorial, whose composition nativeFoam does not read. Expect a run that is
much more expensive per step than the 9-species cases: every cell integrates 33 species and 251 reactions.

## Tools: before and after the run
All numbers by `nativefoam calc` (same thermo and reaction data as the solver):

| quantity | value |
|---|---|
| density / sound speed / gamma of the cold mixture | 0.813 kg/m3 / 411.9 m/s / 1.362 |
| Chapman-Jouguet speed D_CJ | 2470 m/s (Mach 6.00) |
| CJ pressure / temperature | 2.375 MPa (23.4 atm) / 3470 K |
| von Neumann spike | 4.385 MPa (43.3 atm), 1770.9 K |
| ZND induction length / half-reaction length / xi = 0.9 | 0.208 mm / 0.176 mm / 0.240 mm |
| main CJ products (mole fractions) | H2O 0.497, N2 0.215, H2 0.109, OH 0.084, H 0.037 |

**Resolution check** (`nativefoam calc znd`, about 34 s): smallest cell 0.25 mm = **0.83 cells per induction length**,
"very coarse"; 20 cells per induction length would need h <= 10.4 um. Treat this as a template for the full
mechanism. `calc budget`: dt ~ 1.0e-8 s, about 3.0e3 steps, 1.2e6 cell-updates.

```bash
python3 bin/nativefoam calc mixture    examples/nh3_tube1d
python3 bin/nativefoam calc cj         examples/nh3_tube1d     # ~5 s
python3 bin/nativefoam calc znd        examples/nh3_tube1d     # ~35 s with 33 species
python3 bin/nativefoam calc budget     examples/nh3_tube1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/nh3_tube1d/foam --cj      # front speed / D_CJ
python3 bin/nativefoam post history examples/nh3_tube1d/foam
python3 bin/nativefoam post integrals examples/nh3_tube1d/foam --species     # all 33 species masses
python3 bin/nativefoam gif examples/nh3_tube1d/foam p -o p.gif --trace-first --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
