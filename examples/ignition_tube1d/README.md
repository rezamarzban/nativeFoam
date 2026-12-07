# ignition_tube1d: autoignition of H2-air in a closed box (chemistry only)

No driver, no flow: a uniform stoichiometric H2-air mixture at 1200 K ignites everywhere at the same time. With all
walls closed (`slip`) the 20-cell tube is effectively a **constant-volume reactor**, a direct test of the chemistry
(DLB or not) of the solver against the ignition-delay calculator of nativeFoam.

| | |
|---|---|
| geometry | box 10 x 5 x 5 mm, one row of 20 hex cells |
| mixture | stoichiometric H2-air, 101325 Pa, **1200 K** everywhere, 9-species subset |
| regions | none: all fields stay `uniform` |
| solver | `Euler`, `Kurganov`, DLB chemistry, all boundaries `slip` |
| time | `end_time = 2e-4`, `write_every = 1e-5` (20 output times) |

```bash
python3 bin/nativefoam examples/ignition_tube1d
cd examples/ignition_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```
The time step follows the Courant limits (acoustic: h = 0.5 mm, c = 800 m/s gives roughly 6e-8 s; the heat release raises c and the step shrinks accordingly); add `max_dt = ...` to `case.py` if you want to force finer steps.

**Comparison with `calc ignition`.** The calculator is a *constant-pressure* adiabatic reactor (delay = time of
maximum dT/dt); the box is *constant-volume*, so the real delay is somewhat shorter and the final temperature and
pressure higher. Use the table to check the order of magnitude and the trend, not to match digits.

| T0 [K] | tau, constant pressure [s] | T_end [K] |
|---|---|---|
| 1000 | 2.65e-4 | 2683.6 |
| 1100 | 9.72e-5 | 2720.4 |
| **1200** | **5.10e-5** | 2755.4 |
| 1300 | 3.08e-5 | 2789.0 |

Constant-pressure equilibrium after ignition from 1200 K (`calc equilibrium`): 2763.7 K, mostly N2 0.626, H2O 0.270,
H2 0.042, OH 0.028.

## Tools
```bash
python3 bin/nativefoam calc mixture     examples/ignition_tube1d
python3 bin/nativefoam calc ignition    examples/ignition_tube1d --T 1000,1100,1200,1300
python3 bin/nativefoam calc equilibrium examples/ignition_tube1d
python3 bin/nativefoam calc budget      examples/ignition_tube1d     # dt ~ 2.7e-8 s (from the CJ speed), ~7.5e3 steps
```
`calc mixture`: 20.9 kg/kmol, rho = 0.2124 kg/m3, gamma = 1.334, c = 797.7 m/s at 1200 K. The `budget` step count is
conservative: it takes the 1.9 km/s CJ speed as the fastest signal, while nothing in the box moves faster than the
~800 m/s sound speed before ignition.

After the run, the ignition time is where the temperature leaves its plateau:
```bash
python3 bin/nativefoam post history examples/ignition_tube1d/foam                  # T_max vs time
python3 bin/nativefoam post probe   examples/ignition_tube1d/foam --at 0.005,0.0025,0 --fields T,p
python3 bin/nativefoam post integrals examples/ignition_tube1d/foam --species      # mass of H2 falls, H2O rises
python3 bin/nativefoam gif examples/ignition_tube1d/foam T -o T.gif --no-zero
```
The write interval (1e-5 s) is coarser than the ignition event: read the time of the T rise from the history table
to within one interval, or reduce `write_every` for a finer curve. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
