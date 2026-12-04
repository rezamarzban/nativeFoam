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
