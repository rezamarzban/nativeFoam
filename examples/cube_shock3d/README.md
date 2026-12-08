# cube_shock3d: a Mach 2 shock diffracting around a cube (3-D)

The 3-D counterpart of `shock_block2d`: a planar shock in air meets a cube in a square channel. Only a quarter of the channel
is computed, using two symmetry planes. It is the example for a **3-D hex mesh with cells removed** (an obstacle) and for
**patches whose symmetry type comes from their names** (`symY`, `symZ`).

| | |
|---|---|
| geometry | quarter of a 120 x 50 x 50 mm channel: x 0..120 mm, y and z 0..25 mm; 48 x 10 x 10 hexes of 2.5 mm minus 128 cube cells = **4672 cells** |
| cube | x 60..80 mm, y and z < 10 mm (the full cube is 20 mm wide) |
| patches | `inlet` (100 faces), `outlet` (100), `symY` and `symZ` (448 each, symmetry by name), `walls` (y = 25 mm and z = 25 mm, 960, `slip`), `cube` (96, `slip`) |
| gas | air, 5-species subset, `chemistry = "off"`, `Euler`, `HLLC` |
| initial state | rest at 101325 Pa / 300 K for x > 30 mm; **post-shock state** for x < 30 mm (1200 cells): 455 900 Pa, 506 K, u = 434.9 m/s |
| `inlet` | holds the same post-shock state, so the shock is driven for the whole run |
| time | `end_time = 1.2e-4`, `write_every = 6e-6` (20 output times), `initial_dt = 1e-8`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/cube_shock3d
cd examples/cube_shock3d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**The post-shock state** is the one of `shock_block2d`: Rankine-Hugoniot for Mach 2.0 in this air (gamma = 1.3995, c = 347.84 m/s):
p2/p1 = 4.4995, T2/T1 = 1.6866, gas velocity 434.9 m/s, shock speed 695.7 m/s (`calc mixture`: rho2 = 3.126 kg/m3, c2 = 449.2 m/s).

**Timing.** From x = 30 mm the shock reaches the cube face (x = 60 mm) after about 4.3e-5 s and the outlet (x = 120 mm) after
1.3e-4 s, so `end_time = 1.2e-4` ends just before it leaves. `calc budget` (it includes the region velocity): dt ~ 2.8e-7 s,
about 424 steps, 2.0e6 cell-updates. The cube is only 4 cells wide in the quarter; treat this as a template and refine
(`h`, `nx`, `ny`, `nz` of `cube_shock3d` in `tools/make_example_mesh.py`) for physics. Mirror the quarter in ParaView
(*Reflect* in y and z) to see the whole cube.

## Tools
```bash
python3 bin/nativefoam calc mixture examples/cube_shock3d
python3 bin/nativefoam calc budget  examples/cube_shock3d
python3 bin/nativefoam post history examples/cube_shock3d/foam
python3 bin/nativefoam post profile examples/cube_shock3d/foam --from 0.00125,0.01125,0.01125 --to 0.11875,0.01125,0.01125 --fields p,Mach -n 48
python3 bin/nativefoam gif examples/cube_shock3d/foam p -o p.gif --slice z=0.00125 --no-zero      # plane through the cube
python3 bin/nativefoam gif examples/cube_shock3d/foam rho -o rho.gif --slice y=0.00125 --cmap inferno
```
Cell centres lie at 1.25 mm + k x 2.5 mm, so the profile line (y = z = 11.25 mm) runs just above the cube's edge, and the slices at
1.25 mm are the cell layers next to the symmetry planes; the cube shows as a grey hole. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
