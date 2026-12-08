# nh3_air_phi1d: NH3/H2 blend in air, specified by the equivalence ratio

The first example whose fuel is **not hydrogen** and is **a mixture**: `phi = 1.0`, `fuel = dict(NH3=0.7, H2=0.3)`,
`oxidizer = dict(O2=1, N2=3.76)`. nativeFoam balances the oxygen of the whole fuel mixture (NH3 -> N2 + H2O, H2 -> H2O) and
writes the mole fractions. It also shows a **hand-picked ammonia sub-mechanism**: 17 species, 95 of the 251 reactions.

| | |
|---|---|
| geometry | tube 0.1 m, 400 hex cells of 0.25 mm (same mesh as `tube1d`) |
| mixture | mole fractions N2 0.6024, NH3 0.1662, O2 0.1602, H2 0.0712 (rho = 1.015 kg/m3, c = 371.3 m/s), 101325 Pa, 300 K |
| species | N2 H H2 O OH H2O HO2 H2O2 O2 N NH NH2 NH3 NNH NO N2O HNO |
| driver | `box` x < 5 mm: 9.119 MPa, 2000 K (20 cells; rho = 13.7 kg/m3, c = 910 m/s) |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| time | `end_time = 3e-5`, `write_every = 1e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/nh3_air_phi1d
cd examples/nh3_air_phi1d/foam && detonationFoam_V2.0 | tee log.solver
```
The 17-species list is a sub-mechanism of the shipped one, not a validated ammonia mechanism (`KNOWN_ISSUES.md` item 4); check
it against the full set (`examples/nh3_tube1d` uses all 33 species) before relying on it. NH3-air at 1 atm and 300 K is hard to
detonate in practice; the numbers below are the idealised CJ/ZND values, and whether the driver starts a detonation in
0.1 m and 3e-5 s is open.

## Tools: before and after the run
All numbers by `nativefoam calc` for this mixture and sub-mechanism:

| quantity | value |
|---|---|
| Chapman-Jouguet speed D_CJ | 1881.1 m/s (Mach 5.07) |
| CJ pressure / temperature | 1.692 MPa (16.7 atm) / 2736 K |
| von Neumann spike | 3.103 MPa (30.6 atm), 1506.5 K |
| main CJ products | N2 0.670, H2O 0.290, H2 0.018, OH 0.010, NO 0.0047 |
| ZND induction length (position of the maximum d xi/dx) | 6.0 mm |
| ZND: xi = 0.1 / 0.5 / 0.9 reached at | 1.39 mm / 4.43 mm / 6.91 mm |
| constant-pressure autoignition delay at 1200 / 1500 / 1800 K | 0.396 ms / 0.105 ms / 46 us |
| adiabatic isobaric equilibrium temperature from 300 K | 2145.7 K |

**Resolution check** (`calc znd`, about 11 s): the 0.25 mm cells are **24 cells per induction length**, the first example
that reaches the "fine: resolved" verdict (20 or more) of the rule of thumb. `calc budget`: dt ~ 1.3e-8 s, about 2.3e3 steps, 9.0e5 cell-updates.
Unlike the H2-air cases, the reaction zone is millimetres long, so a 0.1 m tube holds about 17 induction lengths.

```bash
python3 bin/nativefoam calc mixture     examples/nh3_air_phi1d
python3 bin/nativefoam calc cj          examples/nh3_air_phi1d     # ~2 s
python3 bin/nativefoam calc znd         examples/nh3_air_phi1d     # ~11 s
python3 bin/nativefoam calc ignition    examples/nh3_air_phi1d --T 1200,1500,1800
python3 bin/nativefoam calc equilibrium examples/nh3_air_phi1d
```
After the run:
```bash
python3 bin/nativefoam post front   examples/nh3_air_phi1d/foam --cj      # front speed / D_CJ
python3 bin/nativefoam post integrals examples/nh3_air_phi1d/foam --species   # NH3 and H2 fall, H2O and N2 rise
python3 bin/nativefoam gif examples/nh3_air_phi1d/foam NH3 -o NH3.gif --trace-first
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
