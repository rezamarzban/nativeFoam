# diffraction2d: detonation diffraction at a sudden expansion

Shows **mesh units** (`scale`), a **mesh with a hole** (masked lattice) and the **Euler** solver with slip walls.

| | |
|---|---|
| geometry | channel x 0..20 mm, y 0..10 mm opening into a chamber x 20..60 mm, y -20..30 mm; 0.5 mm quads, 8800 cells |
| units | the mesh file is in **millimetres**: `scale = 0.001`. Everything in `case.py` that is a length (regions, `shock_stop_x`) is in **metres** |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| driver | `box` x < 3 mm: 9119250 Pa, 2000 K (120 cells) |
| solver | `Euler`, `HLLC`, DLB chemistry; all walls `slip` |
| stop | `shock_stop_x = 0.0595` (just before the outlet), `end_time = 5e-5`, `write_every = 2e-6` |
| parallel | `n_procs = 8` |

```bash
python3 bin/nativefoam examples/diffraction2d
```
Whether the wave survives the expansion depends on channel width relative to the detonation cell size and on
resolution; the 10 mm width and 0.5 mm cells here are chosen to keep the example small, not to reproduce a
published critical-diameter result. Change `scale`/mesh and the initial pressure to explore. `maxp` shows
where the front re-ignites or fails.
Output files: [../tube1d/OUTPUT.md](../tube1d/OUTPUT.md).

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

**Resolution check of this mesh** (`nativefoam calc znd`): smallest cell 0.5 mm = **0.42 cells per induction length**: very coarse (20 cells would need h <= 10 um).
Time-step and size estimate (`nativefoam calc budget`): dt ~ 2.5e-8 s, about 2.0e3 steps, 1.7e7 cell-updates.

```bash
python3 bin/nativefoam calc mixture    examples/diffraction2d     # state, gamma, sound speed, region states
python3 bin/nativefoam calc equilibrium examples/diffraction2d    # flame temperature and products
python3 bin/nativefoam calc cj         examples/diffraction2d     # D_CJ, CJ and von Neumann states (~3 s)
python3 bin/nativefoam calc znd        examples/diffraction2d --csv znd.csv   # reaction-zone lengths + mesh advice
python3 bin/nativefoam calc ignition   examples/diffraction2d --T 900,1000,1200
python3 bin/nativefoam calc budget     examples/diffraction2d     # dt, number of steps
```
After the run (`foam/` must hold the time directories; keep the log with `| tee log.solver`):
```bash
python3 bin/nativefoam post front   examples/diffraction2d/foam --cj
python3 bin/nativefoam gif examples/diffraction2d/foam p          -o p.gif --log
python3 bin/nativefoam gif examples/diffraction2d/foam maxp       -o maxp.gif        # where the front survives
python3 bin/nativefoam gif examples/diffraction2d/foam magGradrho -o schlieren.gif --log --cmap gray
python3 bin/nativefoam post probe   examples/diffraction2d/foam --at 0.04,0.01,0 --fields p,T,OH
```
