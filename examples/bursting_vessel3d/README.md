# bursting_vessel3d: burst of a pressurised vessel, initial state from `calc blast`

A 1-litre vessel of air at 100 bar bursts; the gas expands as a spherical blast wave. The setup numbers come from
`nativefoam calc blast`, so this is the example of **planning a blast case with the calculator** (energy, TNT equivalent, hot-sphere
radius, octant energy) instead of choosing the kernel by hand as in `blast3d`.

| | |
|---|---|
| geometry | octant of a 144 mm cube, 24^3 = **13 824 hex cells of 6 mm**; `xmin`, `ymin`, `zmin` symmetry planes (576 faces each), `outlet` (1728 faces) |
| gas | air (O2 0.21, N2 0.79), 101325 Pa, 300 K; species `N2 O2 O N NO`, `chemistry = "off"`, `Euler`, `HLLC` |
| vessel | `sphere`, radius 62.035 mm (V = 1 litre), **10 MPa, 300 K**: **585 cells** (about 10 cells across the radius) |
| time | `end_time = 1.2e-4`, `write_every = 6e-6` (20 outputs), `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam calc blast --vessel-p 1e7 --vessel-v 1e-3 --symmetry 8 --distance 0.05,0.144
python3 bin/nativefoam examples/bursting_vessel3d
cd examples/bursting_vessel3d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**What the calculator says.** Brode energy (p1 - p0) V / (gamma - 1) with gamma = 1.4: **24.75 kJ**, a TNT equivalent of **5.38 g** (4.6 MJ/kg); the octant
holds 3.09 kJ. The tool prints the `regions` line used in `case.py` (radius 0.062035 m, p = 1e7 Pa, T = 300 K): the vessel gas itself is the kernel, at the vessel temperature.
Its free-air TNT curve (Kinney-Graham fit) gives p_s = 1529 kPa at the domain edge R = 144 mm (Z = 0.82); that is a **far-field fit applied at Z < 1**, and a
pressure-vessel burst is known to be weaker than TNT in the near field, so treat it as an upper reference for `post profile` of `p` along x, not as a validation value.
Distances for lower overpressures are printed by the tool (35 kPa at 0.80 m, 5 kPa at 3.1 m): they are outside this small domain.

**Cost.** `calc budget` reports dt = 1e-6 s (its `max_dt` cap) and 120 steps because it sees only the ambient sound speed; once the blast runs, the fastest signal is
about 1 to 1.5 km/s plus the sound speed, so expect dt of a few 1e-7 s and a few hundred steps (about 1e6 to 1e7 cell-updates). The 6 mm cells resolve the vessel radius
with 10 cells; the shock front is smeared over a few cells.
```bash
python3 bin/nativefoam post history examples/bursting_vessel3d/foam
python3 bin/nativefoam post profile examples/bursting_vessel3d/foam --from 0.003,0.003,0.003 --to 0.141,0.003,0.003 -n 24 --fields p,T
python3 bin/nativefoam gif examples/bursting_vessel3d/foam p -o p.gif --slice z=0.003 --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
