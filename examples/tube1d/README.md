# tube1d: 1-D tube, hot high-pressure driver in H2-air

The smallest example and the one the CI job runs in the OpenFOAM-8 container.

| | |
|---|---|
| geometry | tube 0.1 m long, one row of 400 hex cells (`y` 10 mm, `z` 20 mm, one cell each), patches `inlet` `outlet` `walls` `frontAndBack` |
| mixture | stoichiometric H2-air (`phi = 1`), 101325 Pa, 300 K; 9-species H2/O2/N2 subset of the built-in mechanism (30 reactions) |
| driver | `box` region x < 5 mm: 9119250 Pa (90 atm), 2000 K, as in the detonationFoam tutorial |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| boundaries | `inlet = wall` (no-slip), `outlet` = zeroGradient, `walls = slip` (a 1-D tube has no wall friction); `frontAndBack` becomes `empty` automatically |
| time | `end_time = 3e-5`, `write_every = 1e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/tube1d      # -> examples/tube1d/foam
```
What to expect: the driver launches a shock into the cold mixture; if it is strong enough the mixture ignites
behind it and a reaction front couples to the shock. At 250 um cells this is a coarse demonstration, not a
resolved detonation structure. Look at `p`, `T`, `maxp` and `Qdot`.

Output files, run commands, post-processing and log tips for **all** examples: [OUTPUT.md](OUTPUT.md).

## Tools: before and after the run
All numbers below were produced by `nativefoam calc` for this case's mixture (stoichiometric H2-air, 101325 Pa,
300 K, the 9-species sub-mechanism); they use the same thermo and reaction data the solver reads.

| quantity | value |
|---|---|
| density / sound speed / gamma of the cold mixture | 0.849 kg/m3 / 408.8 m/s / 1.401 |
| adiabatic constant-pressure flame temperature (equilibrium) | 2388.8 K |
| Chapman-Jouguet speed D_CJ | 1977.6 m/s (Mach 4.84) |
| CJ pressure / temperature | 1.580 MPa (15.6 atm) / 2966.5 K |
| von Neumann spike | 2.81 MPa (27.7 atm), 1540.9 K |
| ZND induction length / half-reaction length / xi = 0.9 | 0.208 mm / 0.234 mm / 0.852 mm |
| autoignition delay at 1 atm, 1000 K / 1200 K | 0.265 ms / 51 us |

**Resolution check of this mesh** (`nativefoam calc znd`): smallest cell 0.25 mm = **0.83 cells per induction length**: very coarse, the reaction zone is not resolved (20 cells would need h <= 10 um).
Time-step and size estimate (`nativefoam calc budget`): dt ~ 1.3e-8 s, about 2.4e3 steps, 9.5e5 cell-updates.

```bash
python3 bin/nativefoam calc mixture    examples/tube1d     # state, gamma, sound speed, region states
python3 bin/nativefoam calc equilibrium examples/tube1d    # flame temperature and products
python3 bin/nativefoam calc cj         examples/tube1d     # D_CJ, CJ and von Neumann states (~3 s)
python3 bin/nativefoam calc znd        examples/tube1d --csv znd.csv   # reaction-zone lengths + mesh advice
python3 bin/nativefoam calc ignition   examples/tube1d --T 900,1000,1200
python3 bin/nativefoam calc budget     examples/tube1d     # dt, number of steps
```
After the run (`foam/` must hold the time directories; keep the log with `| tee log.solver`):
```bash
python3 bin/nativefoam post info    examples/tube1d/foam
python3 bin/nativefoam post front   examples/tube1d/foam --cj     # front speed and ratio to D_CJ
python3 bin/nativefoam post history examples/tube1d/foam --csv history.csv
python3 bin/nativefoam post probe   examples/tube1d/foam --at 0.05,0.005,0 --fields p,T,OH
python3 bin/nativefoam gif examples/tube1d/foam p -o p.gif --trace-first
python3 bin/nativefoam gif examples/tube1d/foam T -o T.gif --cmap inferno
python3 bin/nativefoam gif examples/tube1d/foam Qdot -o Qdot.gif --log
```

Output files, run commands and log tips: [OUTPUT.md](OUTPUT.md).
