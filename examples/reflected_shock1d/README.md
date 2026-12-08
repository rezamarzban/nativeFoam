# reflected_shock1d: reflected-shock ignition

The standard shock-tube ignition experiment: an incident shock heats the gas, reflects from the closed end, and the gas left at
rest behind the **reflected** shock (hotter and denser) ignites after an induction time. It is the example for **a closed end**
(`outlet="slip"`), for a **post-shock `inlet` instead of a driver section**, and for using `calc ignition` to predict the event.

| | |
|---|---|
| geometry | tube 0.3 m, **1500 hex cells of 0.2 mm** (`inlet` at x = 0, `outlet` at x = 0.3 treated as a closed end, `walls`) |
| gas | `2 H2 + O2 + 7 Ar` (70 % argon), 10 kPa, 300 K, the 9-species subset with argon as inert |
| incident shock | Mach 1.7 into this gas: shock speed 596.2 m/s |
| post-shock state | p2 = 33013 Pa, T2 = 483.7 K, u2 = 305.0 m/s: the `box` x < 10 mm (**50 cells**) and the `inlet` |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 6e-4`, `write_every = 2e-5` (30 outputs) |

```bash
python3 bin/nativefoam examples/reflected_shock1d
cd examples/reflected_shock1d/foam && detonationFoam_V2.0 | tee log.solver
```
**The numbers.** Rankine-Hugoniot with the mixture's gamma = 1.556 and c = 350.7 m/s (`calc mixture`), then the ideal-gas
reflected-shock relations: after the reflection the gas is at rest at **T5 = 1133 K, p5 = 2.87e5 Pa**. They assume a constant gamma and
no chemistry during the shock passage, so treat them as 2 to 3 % estimates.
```bash
python3 bin/nativefoam calc ignition examples/reflected_shock1d --T 1133 --p 286705 --tmax 0.005
```
gives an ignition delay of **4.7e-5 s** (constant-pressure adiabatic reactor, time of maximum dT/dt). The timeline is then:
incident shock reaches the end wall at 0.29 m / 596.2 m/s = 4.9e-4 s, ignition about 5e-5 s later, i.e. around 5.4e-4 s, inside `end_time`.
In the run, look in `post history` for the pressure maximum and `T_max` jumping above 2500 K near the end wall at that time.

**Cost.** `calc budget` takes the detonation speed (1628 m/s) as the fastest signal and reports dt ~ 1.2e-8 s, 4.9e4 steps; the real
fastest signal is |U| + c of about 700 m/s, so expect dt ~ 3e-8 s and about 2e4 steps (item 13 of `KNOWN_ISSUES.md` explains why the budget
ignores inflow speeds). Whether the ignition at 1133 K and 2.9 bar stays a deflagration-like front or couples to the pressure waves is
part of what the run will show; no claim is made here.
Resolution is demonstration quality: check `calc znd` for this mixture before drawing conclusions from the structure.

```bash
python3 bin/nativefoam post history examples/reflected_shock1d/foam
python3 bin/nativefoam gif examples/reflected_shock1d/foam T -o T.gif
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
