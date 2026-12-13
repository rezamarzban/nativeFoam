# blast3d: spherical blast, 3-D octant with symmetry planes

Shows a **3-D hex mesh**, a **sphere region** and **symmetry** boundaries.

| | |
|---|---|
| geometry | cube (0..50 mm)^3 = one octant of a sphere-symmetric problem, 20^3 = 8000 hex cells |
| patches | `xmin` `ymin` `zmin` -> `symmetry`; the other three faces are one patch `outlet` (zeroGradient) |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| kernel | `sphere` centre (0,0,0), r = 12 mm: 5 MPa, 2500 K |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 2e-5`, `write_every = 1e-6` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/blast3d
```
Results are for one eighth of the domain; mirror in ParaView (*Reflect* filter) to see the full sphere. The kernel
is only about 5 cells in radius, so treat this as a template: refine the mesh (`n` in `tools/make_example_mesh.py` or a separately made
Gmsh mesh) before drawing conclusions. The stopping rule `shock_stop_x` is not used: it tracks the x position only,
which is meaningless for a radially expanding wave. Output files: [../tube1d/OUTPUT.md](../tube1d/OUTPUT.md).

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

**Resolution check of this mesh** (`nativefoam calc znd`): smallest cell 2.5 mm = **0.08 cells per induction length**: far too coarse for a reacting blast (this example is a setup template).
Time-step and size estimate (`nativefoam calc budget`): dt ~ 1.3e-7 s, about 160 steps, 1.3e6 cell-updates.

```bash
python3 bin/nativefoam calc mixture    examples/blast3d     # state, gamma, sound speed, region states
python3 bin/nativefoam calc equilibrium examples/blast3d    # flame temperature and products
python3 bin/nativefoam calc cj         examples/blast3d     # D_CJ, CJ and von Neumann states (~3 s)
python3 bin/nativefoam calc znd        examples/blast3d --csv znd.csv   # reaction-zone lengths + mesh advice
python3 bin/nativefoam calc ignition   examples/blast3d --T 900,1000,1200
python3 bin/nativefoam calc budget     examples/blast3d     # dt, number of steps
```
After the run (`foam/` must hold the time directories; keep the log with `| tee log.solver`):
```bash
python3 bin/nativefoam post history   examples/blast3d/foam
python3 bin/nativefoam post integrals examples/blast3d/foam --species   # mass of every species
python3 bin/nativefoam gif examples/blast3d/foam p -o p.gif --slice z=0.001      # slice near the symmetry plane
python3 bin/nativefoam gif examples/blast3d/foam T -o T.gif --slice z=0.001 --cmap inferno
python3 bin/nativefoam post profile   examples/blast3d/foam --from 0,0,0 --to 0.05,0,0 --fields p,T
```

Note: a blast has no preferred direction, so `post front` (largest x with p above threshold) is only a rough radius here; `--cj` does not apply to the spherical front.
