# What the simulation writes (example `tube1d`, valid for every detonationFoam example)

> **Status:** compiled from reading the detonationFoam V1.2 (OpenFOAM-8) source (`createFields.H`,
> `solverType*.H`), not yet from a real run. After the first run compare `ls foam/1e-06` with section 2;
> the CI job `openfoam-smoke` produces `log.checkMesh` / `log.solver` as artifacts to check against.

## 1. Run it
```bash
python3 bin/nativefoam examples/tube1d           # writes examples/tube1d/foam/
cd examples/tube1d/foam
detonationFoam_V2.0 | tee log.solver             # serial; keep the log (see section 4)
```
In the container (OpenFOAM-8 + detonationFoam, linux/arm64):
```bash
docker run -it --rm -v $PWD:/work ghcr.io/rezamarzban/detonationfoam:latest
cd /work/examples/tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
Parallel run (n_procs in `case.py` sets `decomposeParDict`):
```bash
decomposePar
mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
reconstructPar          # merges processor*/ back into the normal time directories
```

## 2. Output files
**Format:** plain-text OpenFOAM field files (`format ascii`, `writePrecision 12`, no compression), one value per
cell, in the cell order of `constant/polyMesh`. Boundary values are listed per patch at the end of each file.

**Time directories.** Written every `write_every` of simulated time (`writeControl adjustableRunTime`, so the
time step is adjusted to hit these times exactly). `tube1d` has `end_time = 3e-5` and `write_every = 1e-6`:
30 directories `1e-06`, `2e-06`, ... `3e-05` next to the input directory `0`. Names use OpenFOAM's *general*
format (`1e-06`, not `0.000001`). If the run stops early (`shock_stop_x`, a crash, Ctrl-C) there are fewer.

**Inside every time directory** (`foam/1e-06/`):

| file | content |
|---|---|
| `p`, `T` | pressure [Pa] and temperature [K] (`volScalarField`) |
| `U` | velocity [m/s] (`volVectorField`) |
| `rho` | density [kg/m3] |
| `magGradrho` | magnitude of the density gradient [kg/m4]: shows shock and flame fronts |
| `maxp` | largest pressure each cell has seen so far [Pa]: the track of the detonation front |
| `Qdot` | heat-release rate [J/(m3 s)] |
| `N2 H H2 O OH H2O HO2 H2O2 O2` | mass fraction of **every** species of the mechanism (9 here), also those that were absent in `0/` |
| `uniform/time` | time bookkeeping used for restarts |

Not written: `rhoU`, `rhoE`, `phi`, the energy `e` and `Ydefault`. `constant/polyMesh` is not repeated (the mesh is
static).

Restart: set `startFrom latestTime;` in `system/controlDict` (and a larger `endTime`) and run the solver again.

## 3. Looking at the results
* **ParaView** (on the host): `touch case.foam` in `foam/`, open it with the *OpenFOAM reader*, tick the fields.
  For a parallel run reconstruct first (or choose *Decomposed case*). Copy `foam/` out of the container first.
* **VTK export** (if the utility exists in your OpenFOAM build): `foamToVTK`.
* **Python**: the fields are plain text; third-party readers such as `fluidfoam` or `PyFoam` can load them.
  `internalField` is either `uniform <value>` or `nonuniform List<scalar> N ( ... )`.
* For a 1-D tube the cell index runs along x, so `p` versus `x = (i + 0.5) * L / N` is a profile of the tube.

## 4. The solver log (worth keeping)
The solver prints to the terminal only, so always use `| tee log.solver` (the CI job does). Each step prints
`Time = ...`, the Courant numbers, `min/max(p)`, `min/max(T)` and `Leading shock location = ... m`.
**Caution:** that last number is the largest x of a cell with `p > 101425 Pa` (a fixed threshold, not relative to the
initial pressure). It is only a shock position when the undisturbed gas is at or below 1 atm and the shock raises
it above 101425 Pa; otherwise it is 0 (e.g. `shocktube_air`, whose highest pressure is 1e5 Pa) or jumps to the end of
the domain (undisturbed pressure above 101425 Pa). nativeFoam refuses `shock_stop_x` in the latter case.
Shock/detonation position and speed from the log:
```bash
awk '/^Time = /{t=$3} /Leading shock location/{print t, $5}' log.solver > shock.dat
awk 'NR>1 && $2!=x0 {printf "%g  %g m/s\n", $1, ($2-x0)/($1-t0)} {t0=$1; x0=$2}' shock.dat | tail
```
(The second line differentiates step by step; use a longer baseline for a smooth speed. A planar H2-air detonation
at 1 atm / 300 K travels at roughly 1.95-2.0 km/s once it is established. This is a rule of thumb, not a result of
this example.)

When `shock_stop_x` is set the solver ends with exit code 0 as soon as the shock passes that x; the last
completed write interval is the final output.

## 5. Quick checks after the first run
```bash
ls 1e-06                         # expect the files of section 2
grep -c "^Time = " log.solver    # number of time steps
tail -3 log.solver               # normal end: ends with "End"
grep -i "nan\|floating point" log.solver   # should print nothing
```
If `ls 1e-06` differs from section 2, please open an issue with the listing: this document is then wrong, not you.
