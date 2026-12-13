# h2_argon1d: argon-diluted H2/O2 detonation tube

The classic laboratory mixture `2 H2 + O2 + 7 Ar` (70 % argon by mole) at low pressure. Strong argon dilution gives regular,
stable detonations, and the low pressure makes the reaction zone long enough to be seen on a 0.1 mm mesh. It is the example
for **a noble-gas diluent** (`inert = "AR"`), for the **`HLL` flux with `vanLeer` reconstruction** and for a 1-D **`shock_stop_x`**.

| | |
|---|---|
| geometry | tube 0.1 m long, **1000 hex cells of 0.1 mm** (one row; `inlet`, `outlet`, `walls`, `frontAndBack`) |
| mixture | `composition = dict(H2=2, O2=1, AR=7)`, 20 kPa, 300 K; 9-species subset with **AR instead of N2** (32 of the 251 reactions survive) |
| driver | `box` x < 5 mm (**50 cells**): 400 kPa (20 x the fill pressure), 1500 K |
| solver | `Euler`, flux `HLL`, reconstruction `vanLeer`, DLB chemistry |
| time | `end_time = 6e-5`, `write_every = 2e-6`; `shock_stop_x = 0.09` ends the run when the leading shock reaches x = 90 mm |

```bash
python3 bin/nativefoam examples/h2_argon1d
cd examples/h2_argon1d/foam && detonationFoam_V2.0 | tee log.solver
```
`0/` holds only `AR`, `H2`, `O2` (the species of the mixture) and `Ydefault`. `shock_stop_x` is accepted because the fill pressure
(20 kPa) is below the solver's detection threshold of 101425 Pa (`KNOWN_ISSUES.md`, item 6); a case filled above 1 atm
would be refused.

## Tools: before and after the run
```bash
python3 bin/nativefoam calc cj  examples/h2_argon1d
python3 bin/nativefoam calc znd examples/h2_argon1d
python3 bin/nativefoam calc budget examples/h2_argon1d
```
| quantity | value |
|---|---|
| D_CJ | 1648.0 m/s (Mach 4.70) |
| p_CJ, T_CJ | 3.218e5 Pa (16.1 x p0), 2913 K |
| von Neumann state | 5.41e5 Pa (27.1 x p0), 1965 K |
| induction length / time | 0.471 mm / 1.17 us |
| half-reaction length (xi = 0.5) | 1.77 mm |
| xi = 0.9 | 19.4 mm |
| **cells per induction length** | **4.7** (0.1 mm cells); 20 cells need h <= 23.6 um |
| `calc budget` | dt ~ 6.1e-9 s; the run would take about 9.9e3 steps (fewer: it stops at x = 90 mm, about 5e-5 s) |

4.7 cells per induction length is far better than the other examples (0.1 to 0.8) but still below the 20 cells of a
resolved structure: expect a numerically smeared front. Refine the mesh (`_tube_mesh` arguments in
`tools/make_example_mesh.py`, or a Gmsh tube made for the purpose) before trusting any cell-size-sensitive result.

After the run:
```bash
python3 bin/nativefoam post front   examples/h2_argon1d/foam --cj
python3 bin/nativefoam post history examples/h2_argon1d/foam
python3 bin/nativefoam gif examples/h2_argon1d/foam p -o p.gif
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`). The mixture has no nitrogen, so no NOx chemistry is involved and the
9-species subset is closer to a complete H2/O2 system than in the air cases; it is still a sub-mechanism of NH3-33.
