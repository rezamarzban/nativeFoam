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
is only about 5 cells in radius, so treat this as a template: refine the mesh (`n` in `tools/make_example_mesh.py` or your own
Gmsh mesh) before drawing conclusions. The stopping rule `shock_stop_x` is not used: it tracks the x position only,
which is meaningless for a radially expanding wave. Output files: [../tube1d/OUTPUT.md](../tube1d/OUTPUT.md).
