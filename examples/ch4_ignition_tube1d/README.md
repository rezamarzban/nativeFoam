# ch4_ignition_tube1d: autoignition of methane-air in a closed box

The methane counterpart of `ignition_tube1d`: no driver, no flow; a uniform stoichiometric CH4-air mixture at 1500 K ignites everywhere at once.
With all walls closed (`slip`) the 20-cell tube is a **constant-volume reactor**, a test of the GRI-Mech 3.0 chemistry in the solver against the
ignition-delay calculator of nativeFoam.

| | |
|---|---|
| geometry | box 10 x 10 x 10 mm, one row of 20 hex cells of 0.5 mm |
| mixture | stoichiometric CH4-air (`phi = 1`, `fuel = dict(CH4=1)`), 101325 Pa, **1500 K** everywhere |
| mechanism | `GRI30`, the 32-species C/H/O sub-mechanism (186 reactions), as in `ch4_air_tube1d` |
| regions | none: all fields stay `uniform` |
| solver | `Euler`, `Kurganov`, DLB chemistry, all boundaries `slip` |
| time | `end_time = 2.5e-3`, `write_every = 1e-4` (25 output times) |

```bash
python3 bin/nativefoam examples/ch4_ignition_tube1d
cd examples/ch4_ignition_tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

**Comparison with `calc ignition`.** The calculator is a *constant-pressure* adiabatic reactor (delay = time of maximum dT/dt); the box is
*constant-volume*, so its real delay is somewhat shorter and the final temperature and pressure higher. Use the table for the order of magnitude and the trend.

| T0 [K] | tau, constant pressure [s] |
|---|---|
| 1400 | 3.05e-3 |
| **1500** | **1.085e-3** |
| 1700 | 2.14e-4 |

The 1500 K value agrees with Cantera on the same sub-mechanism (1.085e-3 s, `docs/GRI30.md`). Constant-pressure equilibrium after ignition from 1500 K
(`calc equilibrium`): 2748.6 K. The ignition event is much longer than for hydrogen (1 ms against 50 us at 1200 K), hence the 2.5 ms run and the 1e-4 s output interval.

## Tools
```bash
python3 bin/nativefoam calc mixture  examples/ch4_ignition_tube1d      # rho = 0.2245 kg/m3, c = 753.9 m/s at 1500 K
python3 bin/nativefoam calc ignition examples/ch4_ignition_tube1d --T 1400,1500,1700     # slow: ~3-4 min per temperature (pure Python, 32 species)
python3 bin/nativefoam calc equilibrium examples/ch4_ignition_tube1d
python3 bin/nativefoam calc budget   examples/ch4_ignition_tube1d      # dt ~ 6.6e-8 s from the sound speed, ~3.8e4 steps for 2.5 ms: a conservative upper estimate
python3 bin/nativefoam post history  examples/ch4_ignition_tube1d/foam
python3 bin/nativefoam post probe    examples/ch4_ignition_tube1d/foam --at 0.005,0.005,0 --fields T,p
python3 bin/nativefoam gif examples/ch4_ignition_tube1d/foam T -o T.gif --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
