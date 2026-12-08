# colliding_blasts3d: two blasts of different strength in a closed box

Two spherical kernels in one domain: they expand, meet, and are reflected by closed end walls. It is the example for **several
regions of the same shape** (each `sphere` listed separately, with its own p and T) and for a **closed 3-D box** (all outer
faces `slip`, plus two symmetry planes).

| | |
|---|---|
| geometry | quadrant of a 60 x 30 x 30 mm box: 40 x 10 x 10 = 4000 hex cells of 1.5 mm, y, z in 0..15 mm |
| patches | `ymin`, `zmin` -> `symmetry` (400 faces each); `walls` (x = 0, x = 60 mm, y = 15 mm, z = 15 mm: one patch, 1000 faces, `slip`) |
| mixture | stoichiometric H2-air, 101325 Pa, 300 K, 9-species subset |
| kernel 0 | `sphere`, centre (15, 0, 0) mm, radius 5 mm: 5 MPa, 2500 K (**40 cells**, a quarter sphere) |
| kernel 1 | `sphere`, centre (45, 0, 0) mm, radius 5 mm: 2 MPa, 2000 K (**40 cells**) |
| solver | `Euler`, `Kurganov`, DLB chemistry |
| time | `end_time = 2e-5`, `write_every = 1e-6` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/colliding_blasts3d
cd examples/colliding_blasts3d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
The edges of the kernels are 20 mm apart, so the two fronts (order of 1.5-2 km/s) should meet after a few microseconds, near the
middle but displaced towards the weaker kernel; the stronger blast then drives a shock through the weaker one's products. Both
kernels are about 3 cells in radius: a template, not a converged calculation. The `shock_stop_x` rule is not used (it tracks x only).

## Tools
Mixture numbers as for stoichiometric H2-air (D_CJ = 1977.6 m/s, p_CJ = 1.58 MPa; induction length 0.208 mm; the 1.5 mm cells are
**0.14 cells per induction length**, `calc znd`). Kernel states (`calc mixture`): 5 MPa / 2500 K rho = 5.03 kg/m3, c = 1134 m/s;
2 MPa / 2000 K rho = 2.52 kg/m3, c = 1018 m/s. `calc budget`: dt ~ 7.6e-8 s, about 260 steps, 1.05e6 cell-updates.
```bash
python3 bin/nativefoam calc mixture examples/colliding_blasts3d
python3 bin/nativefoam post history examples/colliding_blasts3d/foam            # p_max (and its x) versus time
python3 bin/nativefoam post profile examples/colliding_blasts3d/foam --from 0.00075,0.00075,0.00075 --to 0.05925,0.00075,0.00075 --fields p,T -n 40
python3 bin/nativefoam gif examples/colliding_blasts3d/foam p -o p.gif --slice z=0.00075 --no-zero
```
The profile line and the slice are the cell layer next to the symmetry planes (centres at 0.75 mm + k x 1.5 mm). Mirror in
ParaView (*Reflect* in y and z) for the full box. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
