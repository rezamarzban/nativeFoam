# baffles2d: shock and flame channel with baffles (obstacles on the wall)

A reacting 2-D channel with three **baffles**: a shock started by a hot driver runs into obstacles that block half of the
channel cross-section, diffracts around each of them and reflects from their faces. Only half of the channel is computed
(the geometry is symmetric about its centre line), which is what the symmetry patch `symTop` does.

| | |
|---|---|
| geometry | half-channel 100 x 10 mm (full channel 100 x 20 mm), 200 x 20 quad cells of 0.5 mm; baffles 2 mm wide and 5 mm high on the floor at x = 30, 50 and 70 mm (full-channel blockage 50 %); **3880 cells** |
| 2-D handling | extruded automatically (thickness 2 mm = 4 x the cell, `empty` `frontAndBack`) |
| patches | `inlet` (x = 0, closed end -> `wall`), `outlet` (x = 100 mm), `symTop` (top line, **symmetry by its name**), `walls` (floor and all baffle faces, `slip`) |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| driver | `box` x < 4 mm: 5 MPa, 2000 K (160 cells) |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 5e-5`, `write_every = 2.5e-6` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/baffles2d
cd examples/baffles2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The baffles are made by leaving cells out of the mesh (`tools/make_example_mesh.py`, function `baffles2d`: any rule `keep(x, y)` works),
so their faces become boundary faces; they are given to the `walls` patch together with the floor. To see the full channel,
mirror the result at the top line in ParaView (*Reflect* filter, y direction). The front needs about 5e-5 s to cross 100 mm at
roughly 2 km/s, so `end_time` stops when it is near the outlet.

## Tools: before and after the run
Mixture numbers as for stoichiometric H2-air at 1 atm (D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa, T_CJ = 2966.5 K; induction length
0.208 mm). The driver state (`calc mixture`): rho = 6.29 kg/m3, c = 1018 m/s. The 0.5 mm cells are **0.42 cells per induction
length** (`calc znd`): coarse, a setup template. `calc budget`: dt ~ 2.5e-8 s, about 2.0e3 steps, 7.7e6 cell-updates.
```bash
python3 bin/nativefoam calc znd    examples/baffles2d
python3 bin/nativefoam calc budget examples/baffles2d
python3 bin/nativefoam post front   examples/baffles2d/foam --cj
python3 bin/nativefoam post history examples/baffles2d/foam
python3 bin/nativefoam gif examples/baffles2d/foam p -o p.gif --no-zero --stretch
python3 bin/nativefoam gif examples/baffles2d/foam T -o T.gif --cmap inferno --stretch
```
`--stretch` enlarges the flat (10:1) picture vertically; the baffles appear as grey blocks. `post front` follows the largest x
with raised pressure, so it tracks the leading shock through the obstacles. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
