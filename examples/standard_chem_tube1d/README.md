# standard_chem_tube1d: `chemistry = "standard"` instead of the load-balanced default

`tube1d` with **one change**: `chemistry = "standard"`. The default `"DLB"` uses the dynamic-load-balancing chemistry libraries of
detonationFoam (as in the shipped tutorial); `"standard"` is OpenFOAM's plain chemistry model. No example used it before.

| | |
|---|---|
| geometry, gas, driver | as `tube1d`: tube 0.1 m, 400 cells, stoichiometric H2-air (9-species subset), driver x < 5 mm at 9.119 MPa / 2000 K |
| solver | `NS_Sutherland`, `Kurganov`, **`chemistry = "standard"`** |
| time | `end_time = 3e-5`, `write_every = 1e-6` (30 output times), serial |

```bash
python3 bin/nativefoam examples/standard_chem_tube1d
cd examples/standard_chem_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
**What changes in the generated case** (compare with `foam/` of `tube1d`; the diff is only in two files):

| file | `"DLB"` (`tube1d`) | `"standard"` |
|---|---|---|
| `constant/chemistryProperties` | has the `refmapping` and `loadbalancing` blocks and `method loadBalanced;` | those three parts are absent |
| `system/controlDict` | `libs ("libchemistryModel_DLB.so" "libODE_DLB.so");` | no `libs` entry |

Everything else (mesh, fields, thermo, reactions, schemes) is identical. The chemistry model is the same; load balancing
only matters for parallel runs, so in this serial case the two runs should agree closely (differences of the order of the ODE
tolerances). `KNOWN_ISSUES.md` item 3 says the `standard` variant is written from the author's knowledge of OpenFOAM-8, not copied
from the tutorial: **a failure of the first run is information about that item**, and `DLB` remains the tested choice.

## Tools
```bash
python3 bin/nativefoam calc budget examples/standard_chem_tube1d     # same as tube1d: dt ~ 1.3e-8 s, ~2.4e3 steps, 9.5e5 cell-updates
python3 bin/nativefoam post history examples/standard_chem_tube1d/foam
python3 bin/nativefoam post history examples/tube1d/foam              # compare T_max / p_max versus time with the DLB run
python3 bin/nativefoam post front   examples/standard_chem_tube1d/foam --cj
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
