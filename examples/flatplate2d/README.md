# flatplate2d: laminar supersonic boundary layer on a flat plate

The only **viscous** (`NS_Sutherland`) non-reacting example. It shows a **graded mesh**, a **no-slip, isothermal `wall`**
(`T=300` on the `wall` entry), and the rule that a patch named `sym...` becomes a **symmetry plane without being listed**.

| | |
|---|---|
| geometry | 120 mm x 11.8 mm, **60 x 40 = 2400 cells**; x spacing 2 mm, y spacing graded: 0.04 mm at the wall, ratio 1.085 (aspect ratio 50 at the wall) |
| patches | `inlet` (x = 0); `outlet` (x = 120 mm); `top` (`outlet`); `symLead` (bottom, x < 20 mm, **not listed**: becomes `symmetryPlane`); `plate` (bottom, x >= 20 mm, `wall`, isothermal 300 K) |
| gas | air, 5 kPa, 300 K, **moving at 695 m/s** (Mach 2.00) everywhere at t = 0; `inlet` fixes `U`, `p`, `T` |
| solver | `NS_Sutherland`, `Kurganov`, `vanLeer`, `chemistry = "off"` |
| time | `end_time = 3.4e-4` (two flow-through times of 1.7e-4 s), `write_every = 1.7e-5`, `initial_dt = 1e-9`, `n_procs = 4` |

```bash
python3 bin/nativefoam examples/flatplate2d
cd examples/flatplate2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**Why these numbers.** rho = 0.0578 kg/m3 (`calc mixture`), c = 347.84 m/s. With a viscosity of about 1.4 to 1.6e-5 Pa s
(the Sutherland constants in `thermo.foam` give 1.37e-5 for N2 and 1.57e-5 for O2 at 300 K) the Reynolds number at the end
of the 100 mm plate is about 2.8e5: laminar, below the transition range. The incompressible Blasius thickness there is
about 0.9 mm, somewhat more for a compressible, cooled boundary layer; the 40-cell y grid puts about 20 cells in the first
1.9 mm. The adiabatic-wall (recovery) temperature of the free stream is about 500 K, so the 300 K wall is cooled.
Only the order of magnitude of these estimates is claimed; they are not solver output.

**Cost.** The wall cell (h = 0.04 mm) sets the time step: with |U| + c = 1043 m/s, dt ~ 3.8e-9 s and about **9e4 steps**
(2e8 cell-updates) for the full time. `calc budget` reports dt ~ 1.15e-8 s and 3e4 steps because it **ignores the free-stream
velocity** (`KNOWN_ISSUES.md`, item 13). This is the most expensive example per cell; shorten `end_time` for a first try.

## Tools
```bash
python3 bin/nativefoam post profile examples/flatplate2d/foam --from 0.1,0,0 --to 0.1,0.0118,0 --fields Ux,T
python3 bin/nativefoam gif examples/flatplate2d/foam Mach -o mach.gif
```
The profile at x = 0.1 m is the boundary-layer profile; the GIF stretches the vertical axis automatically because the domain is 10 times longer than high (`--stretch N` sets the factor).
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`); whether `NS_Sutherland` with `inlet` and `wall` behaves well at this aspect ratio
is exactly what the first run will show.
