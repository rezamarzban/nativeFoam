# timestep_control1d: the time-step controls of `case.py`

`tube1d` with the four time-step parameters written out and tightened: `initial_dt`, `max_dt`, `max_co`, `max_acoustic_co`.
They are the knobs to turn when a run is unstable at the start, or when a fast event has to be resolved in time.

| `case.py` | default | here | `controlDict` entry |
|---|---|---|---|
| `initial_dt` | 1e-11 | 1e-10 | `deltaT` |
| `max_dt` | 1e-6 | 5e-8 | `maxDeltaT` |
| `max_co` | 0.1 | 0.05 | `maxCo` |
| `max_acoustic_co` | 0.1 | 0.05 | `maxAcousticCo` |

Everything else is `tube1d`: tube 0.1 m, 400 cells, stoichiometric H2-air (9-species subset), driver x < 5 mm at 9.119 MPa / 2000 K,
`NS_Sutherland`, `Kurganov`, DLB chemistry, `end_time = 3e-5`, `write_every = 1e-6`.
```bash
python3 bin/nativefoam examples/timestep_control1d
cd examples/timestep_control1d/foam && detonationFoam_V2.0 | tee log.solver
```
The generated case differs from that of `tube1d` in exactly these four lines of `system/controlDict`.

**Effect on the cost.** `calc budget` uses the Courant limits given in `case.py`: dt ~ 6.3e-9 s (Co = 0.05, h = 0.25 mm, fastest signal 1977.6 m/s,
below `max_dt`), so **about 4.75e3 steps and 1.9e6 cell-updates, twice the 2.4e3 steps of `tube1d`** (dt ~ 1.26e-8 s). The solver adapts its step
within these limits, so the real count differs; `max_dt = 5e-8` only matters in the early, quiet phase, when the signal speed is
low and the Courant limit would allow longer steps than the cap.

How to choose: halve `max_co` and `max_acoustic_co` when the first steps blow up or the shock oscillates; lower `max_dt`
when an event (ignition, a reflection) is shorter than the default cap or the output interval; raise `initial_dt` only if the
start-up is slow. Compare the results with `tube1d` to see whether the limits matter for the quantity of interest:
```bash
python3 bin/nativefoam post history examples/timestep_control1d/foam
python3 bin/nativefoam post front   examples/timestep_control1d/foam --cj
python3 bin/nativefoam post history examples/tube1d/foam
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
