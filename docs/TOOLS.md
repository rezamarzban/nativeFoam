# Calculators, post-processing and GIF tools

All three are subcommands of `nativefoam` (Python 3, standard library only):
`nativefoam calc ...`, `nativefoam post ...`, `nativefoam gif ...`; `nativefoam <case>` still generates a case.
`CASE` is a case directory with `case.py` (calc) or a generated/run case directory (post, gif; the directory
that contains `foam/` also works). Parallel runs must be reconstructed first (`reconstructPar`).

## calc: numbers needed before running
They use the data of the case's own mechanism (`case.py`: `mechanism`, `species`): NASA-7 polynomials of
`thermo.foam`, OpenFOAM reaction rates of `reactions.foam` (Arrhenius, third-body, Lindemann/Troe fall-off, reversible
reactions through the equilibrium constant), so they are consistent with the simulation's chemistry.
Overrides for any case: `--T`, `--p`, `--composition H2:2,O2:1,N2:3.76`, `--species ...`; without CASE give
`--mechanism NH3-33 --composition ...` (or `--mechanism GRI30`, which is slow without `--species`: use a sub-mechanism, `docs/GRI30.md`).

| command | result |
|---|---|
| `mixture` | molar mass, density, cp, cv, gamma, sound speed, enthalpy of the initial state and of every region |
| `equilibrium [--mode hp\|tp]` | adiabatic flame temperature (HP, default) or composition at given T, p (TP, T >= 400 K) |
| `cj` | Chapman-Jouguet speed, pressure, temperature, density, products; von Neumann (frozen-shock) state |
| `znd [--overdrive f] [--csv file]` | induction length (max d xi/dx), xi = 0.1/0.5/0.9 lengths and times; **cells per induction length of the case's mesh with a verdict**, and the h needed for 20 cells |
| `ignition --T 900,1000,1200` | constant-pressure autoignition delay (time of max dT/dt) |
| `budget` | estimated dt (Courant limit with the fastest signal speed), number of steps, cell-updates, outputs |
| `cellsize [--factor A] [--use factor\|gavrikov] [--no-gavrikov] [--diameter D --length L]` | **detonation cell size**: lambda = A x induction length (default A = 29, with A = 10 and 50 for the spread) **and the kinetic correlation of Gavrikov et al. (2000)** (reaction length at Mach 0.75, effective activation energy from an overdriven ZND wave; about +30-100 % run time, `--no-gavrikov` skips it); tube criteria d_c ~ 13 lambda, single-head spin d ~ lambda/pi, DDT size L >= 7 lambda, rectangular-channel width 3-6 lambda, **direct-initiation energy** E_c ~ 200 rho0 D_CJ^2 lambda^3 (also as kg TNT); mesh h for `--cells-per-induction` (default 20), cells per lambda, and the **cell count** of a channel/tube of the given size. `--use gavrikov` makes the criteria and counts use the correlation |
| `blast` | TNT equivalent of `--energy`, `--tnt-mass` or a burst vessel (`--vessel-p`, `--vessel-v`, Brode energy); distances for given overpressures (`--overpressure 5,10,..` kPa) or overpressure at `--distance`; with `--radius` (or a vessel) the **hot-sphere initial state** for a `blast3d`-style case (`--symmetry 8` for an octant) |
| `bleve` | superheat limit (0.895 Tc), flash fraction, superheat and blast energy, fireball size and duration, rupture temperature (Antoine), hydraulic pressure rise; `--fluid propane\|gasoline` or custom `--mass --Tb --Tc --cp --hfg --Trupt` |
| `mixing --length L [--x0 f]` | Gr, Sc, Sh, diffusion and convective mixing times of a gas release in a column; with `--x0` the diffusion profile at `--times`, the flammable span between `--lel` and `--uel` (or, with `--gas NAME`, the handbook limits of that gas), and `--emit-regions T` prints layered `regions` (composition per box) for a stratified `case.py` |
| `flammability [CASE]` | **LEL / UEL** (vol % fuel in air) of the mixture of the case or of `--composition`: handbook limits of H2, CH4, C2H6, C3H8, C2H4, C2H2, CO, NH3, CH3OH, **Le Chatelier's rule** for fuel mixtures, Jones's rule of thumb (0.55 and 3.5 C_st), the Zabetakis / Burgess-Wheeler **temperature correction** (`--T`, with the net heat of combustion taken from the thermo data) and the hydrocarbon **pressure rule** for the UEL (`--p` > 1 atm); says whether the mixture is inside the range, below the LEL or above the UEL, and warns when the oxidiser is not air |
| `vce` | vapour-cloud burn-up of a gasoline cloud: discrete **explosion-feedback** model (`--M-total`, `--M0`, `--growth-factor`), continuous model with fuel limitation, and the buoyant plume (`--B0`, `--alpha-plume`, `--z`) |
| `nozzle [CASE] --pc P (--eps E \| --pe P \| --optimum)` | **rocket nozzle performance**: mass flow, Mach, exit state, c*, CF, **thrust**, **Isp** (ambient and vacuum), over/under-expansion and a separation warning. `--expansion equilibrium` (default, shifting equilibrium: composition re-solved with `Equilibrium.tp` along the isentrope), `frozen` (composition of the chamber) or `ideal` (constant gamma and R of the closed-form NASA relations; without a CASE: `--Tt --gamma --R`). The chamber is the adiabatic equilibrium state of the reactants of the case at `--pc`. `--ambient 101325,20000` lists the **optimum area ratio** for those pressures. With `--At`, `--thrust` or `--mdot` it also **sizes** the engine: throat, exit and chamber diameters (`--contraction`, `--lstar`, `--converge-angle`), divergent length of a cone (`--half-angle`) and of an 80 % bell, and a **half-angle sweep** (`--angles`) of the divergence efficiency lambda = (1 + cos a)/2, length, thrust and Isp; `--max-length` / `--lambda-min` give the angle that meets a length or efficiency limit |
| `rocket --isp S` | Tsiolkovsky equation: mass ratio, propellant fraction and initial/final mass for `--dv` (with `--m0` or `--mf`), or `--dv` from `--m0` and `--mf`; payload fraction for a stage with `--structure-fraction`; burn time and thrust-to-weight with `--thrust` |
| `oxfuel [FORMULAS]` | stoichiometric **oxidiser/fuel mass ratio** with liquid oxygen and with air for fuel formulas (`C3H8,CH3OH`; a table of common fuels without arguments), at equivalence ratio `--phi`, oxidiser `--oxidizer O2\|air` |
| `pde [CASE] --diameter D --length L` | pulse-detonation tube: charge mass (`--fill` fraction), heat of combustion, D_CJ and detonation time, cell size (factor x induction length or `--cell-size`), **d/lambda against the 13 lambda rule** and the 3-6 lambda channel width, **L/lambda against 7 lambda**; with `--fill-velocity` and `--blowdown` the cycle time and frequency; with `--impulse` (from `post thrust`) the **Isp** (whole charge and, with `--fuel`, fuel only) and the average thrust; **`--model`**: the analytical **single-cycle impulse model** (Wintenberger et al. 2003 with the 2004 erratum): plateau pressure P3 and sound speed c3 from the equilibrium isentrope of the products (`--isentrope frozen`: constant-gamma Taylor wave), alpha and beta (`--decay-beta`), the **impulse per pulse, Isp (mixture and, with `--fuel`, fuel based), thrust** at `--frequency` or at the frequency of a cycle model (`--fill-velocity`, `--dead-time`, `--exhaust-factor`, `--purge-factor`), the **thrust against tube length** and the length for `--thrust-fraction` of the long-tube thrust, and a warning when the wave reflected at the open end is a shock; **`--optimize`**: **design search** over tube diameter and length with the impulse model (`--fill-velocity` required, `--dead-time` recommended): a grid of trial tubes (`--grid`, `--d-range`, `--l-range`, `--min-ld`), the **exact smallest tube** that reaches `--target-thrust`, and the best grid tube for `--objective volume` (default) / `thrust` / `thrust-per-volume` |

`blast`, `bleve`, `mixing`, `vce`, `rocket` and `oxfuel` need no case or mechanism; `cellsize` is `znd` plus the formulas of `nativefoam/hazard.py` and `nativefoam/cellsize.py`; `flammability` takes the mixture (and the heat of combustion) from the case or `--composition` with `nativefoam/flammability.py`.

Method notes: equilibrium by element-potential Newton iteration (T >= 400 K); CJ = minimum of the equilibrium
Hugoniot speed; ZND = steady 1-D conservation equations with the species ODEs integrated by a linearly implicit
step-doubling scheme (about 3 s for the 9-species H2 set); progress variable xi from the chemical energy
(enthalpy of formation) of the mixture. Rule of thumb used for the verdict: >= 20 cells per induction length for a
resolved structure, < 5 is demonstration quality. Reference check: stoichiometric H2-air, 1 atm, 300 K gives
D_CJ = 1977.6 m/s, p_CJ = 15.6 atm, T_CJ = 2967 K, T_flame = 2389 K (literature with NOx: ~1.97 km/s, 15.6 atm, ~2950 K);
the unit tests check these ranges and the internal consistency (detailed balance, element conservation,
Rankine-Hugoniot relations). They were not compared with CEA; for `GRI30` equilibrium temperatures and ignition delays were compared with Cantera (agreement within 2 K in equilibrium temperature and 1.2 % in ignition delay, `docs/GRI30.md`).

### Notes on cellsize, blast, bleve, mixing
These are closed-form engineering estimates (`nativefoam/hazard.py`), taken from the open literature, **for planning a simulation, not for safety design**.
* **Cell size.** lambda = A Delta_i with the ZND induction length of `znd`; A is empirical and differs between mixtures
  (the output shows A = 10, the chosen value, and 50). For stoichiometric H2-air at 1 atm the default gives about 6 mm, while measured
  cells are of the order of 10 mm: the estimate is good to a factor of two at best, so a measured value is preferable when available.
  d_c ~ 13 lambda (Mitrofanov and Soloukhin; Lee) and L >= 7 lambda (a Dorofeev-type DDT criterion) are rules of thumb.
* **Gavrikov correlation (`cellsize`).** ln(lambda/delta) = f(Ea/(R T_ps), T_vN/T_0) with the constants of Gavrikov, Efimenko and Dorofeev (Combustion and Flame
  120, 2000, 19-33). delta is the ZND length to the point where the flow Mach number relative to the wave is 0.75, Ea/R comes from the ZND induction times behind
  shocks of D_CJ and 1.6 D_CJ (nativeFoam takes them from the ZND structure, not from a constant-volume explosion), T_ps is the temperature behind a 1.3 D_CJ shock.
  Results for the 1 atm, 300 K stoichiometric mixtures of the examples (H2: 9 species of NH3-33; the others: the 32-species C/H/O sub-mechanism of `GRI30`):

  | mixture | lambda (Gavrikov) | Ea/R | lambda / Delta_i | measured, order of magnitude |
  |---|---|---|---|---|
  | H2-air | 8.6 mm | 11 400 K | 41 | about 10 mm |
  | CH4-air | 276 mm | 22 700 K | 19 | about 300 mm |
  | C3H8-air | 51.5 mm | 17 100 K | 22 | about 50 mm |
  | C2H6-air | 62.4 mm | 21 700 K | 22.5 | - |
  | C2H2-air | 28 mm | 17 200 K | 26.5 | clearly less (acetylene is the most sensitive of these fuels) |
  | C2H4-air | 149 mm | 22 700 K | 19 | tens of mm (GRI-Mech 3.0 gives a 7.8 mm induction length) |
  | C2H2 + 2.5 O2 + 70 % Ar, 20 kPa | 15.2 mm | 15 500 K | 44 | a few mm to about 10 mm |
  | CH4 + 2 O2 + 70 % Ar, 50 kPa | 22.1 mm | 21 700 K | 28 | - |

  It follows the measured cell size of H2-, CH4- and C3H8-air within the scatter of such data, and is off by a factor 2-5 for the acetylene and ethylene mixtures:
  those are outside the range GRI-Mech 3.0 was built for, and the cell size follows the mechanism. The measured values are quoted from memory of the literature
  (e.g. the Caltech detonation database): they must be checked for the mixture at hand. A run takes about 4 s with 9 species and 2-3 minutes with 32.
  The `E_c = B rho0 D_CJ^2 lambda^3` initiation energy (B ~ 200, Benedick et al. 1986 as quoted by Shepherd) and the 3-6 lambda critical channel width are orders of magnitude.
* **Flammability limits.** The handbook limits (NFPA 325 / Zabetakis 1965 values at 25 C, 1 atm) are for upward propagation in a standard tube; Le Chatelier's rule is exact
  only for fuels of similar behaviour. The temperature rule LEL_T = LEL - 0.75 (T - 25) / dHc (UEL with a plus sign; dHc in kcal/mol, T in C, limits in vol %) is the
  constant-mixture-heat-release rule of Zabetakis (it gives about -7.2e-4 to -7.8e-4 per K of the LEL for hydrocarbons) and is a linear approximation for moderate
  changes; the UEL pressure rule UEL + 20.6 (log10 p[MPa] + 1) is a hydrocarbon correlation. The net heats of combustion computed from the thermo data of the built-in mechanisms
  agree with handbook values within 0.2 % (unit test). A mixture with an oxidiser other than air is flagged: its limits are not those of the table.
* **Vapour-cloud model (`vce`).** The constants are fixed (burn time 0.9 M^0.25 s, growth 1.822 m^0.75); the defaults give 12 feedback steps ending at 8.57 s and a continuous model of 3.5 s. They are illustrative screening formulas, not a validated consequence model.
* **Blast.** Overpressure vs scaled distance Z = R / W^(1/3) is the Kinney-Graham fit for a TNT free-air burst
  (`--surface` multiplies W by 1.8); E_TNT defaults to 4.6 MJ/kg (`--tnt-energy 4.184e6` for the other common value).
  The vessel burst energy is Brode's (p1 - p0) V / (gamma - 1). The scaled distances of common damage thresholds (glass 14.5, eardrum 3.7, lung 2.8)
  give 6.3, 52.6 and 96 kPa with this fit. The hot sphere is a uniform-pressure kernel: it does not reproduce the near field of a real
  vessel burst, and a kernel above 6000 K is flagged because the thermodynamic data end there.
* **BLEVE.** Flash fraction cp dT / h_fg, fireball D = 5.8 m^(1/3) and the two published durations (Roberts 0.45 m^(1/3), and a 0.9 m^(1/4) power law) are shown side by side because they differ by up to a factor 2.
  The property values of `--fluid propane|gasoline` are illustrative values to be replaced by data of the fluid considered.
* **Mixing.** The exact series solution of diffusion in a column with a closed bottom and an open top (it reproduces the finite-difference
  explicit finite-difference solution to 3 digits, unit test `test_diffusion_series_matches_finite_differences`); Sh = 0.59 (Gr Sc)^(1/4) for a buoyant gas, Sh = 1 otherwise.
  Natural-convection correlations are order-of-magnitude.

### Notes on nozzle, rocket, oxfuel, pde and post thrust
Equations of the NASA rocket-thrust summary (choked mass flow, area-Mach relation, exit state, F = mdot V_e + (p_e - p_0) A_e) are
implemented in `nativefoam/propulsion.py` and reproduce its reference numbers (7 MPa, 3300 K, gamma 1.3, R 375, A_e/A* = 2: 209.94 kg/s per 0.05 m2 of throat, 501 198 N;
unit test `test_ideal_nozzle_reproduces_the_reference_case`). Beyond them:
* **Real-gas expansion.** The expansion is isentropic with the NASA-7 entropy of the mechanism; the exit state is found by Brent iteration on T, with `Equilibrium.tp` at every
  step in the equilibrium mode. The throat is the point of maximum rho V. For H2/O2 at O/F = 6, 70 bar, reactants at 300 K, this gives T_c = 3598 K, c* = 2363 m/s and, at
  A_e/A* = 10, Isp = 393 s (ambient) / 428 s (vacuum) in equilibrium against 375 s / 409 s frozen; the usual propellant tables use cryogenic reactants, so use `--T` for the feed temperature.
  Below 400 K the equilibrium solver is not used: the composition of the 400 K state is kept (frozen) down to 200 K, the limit of the thermodynamic data.
* **Nozzle geometry.** lambda = (1 + cos a) / 2 is the divergence efficiency of a conical nozzle (a = 15 deg: 0.983); the 80 % bell is 0.8 of the length of the 15-degree cone
  (Rao's rule); L* = chamber volume / throat area sets the cylindrical chamber length after subtracting the convergent cone. A genuine optimum angle needs a mass or length budget,
  which is why `--max-length` and `--lambda-min` give the angle that *meets* a limit; a contour designed by the method of characteristics is outside these tools.
* **Oxidiser/fuel ratios.** `calc oxfuel` gives stoichiometric values with liquid oxygen (methane 3.99, methanol 1.50, ethanol 2.08, propane 3.63, octane 3.50, dodecane 3.48) and with air (15.0 and 14.9 for octane and dodecane); ratios of about 15 quoted for gasoline and diesel are air/fuel ratios, not O/F with LOX. g0 = 9.80665 m/s2 is used (9.81 is also common: 0.03 % in Isp).
* **PDE impulse model (`calc pde --model`).** I = A (P3 - P0) [L/U_CJ + (alpha + beta) L/c3] for a completely filled tube with direct initiation; P3 and c3 are the state behind the Taylor wave,
  found by integrating dP / (rho c) along the equilibrium isentrope of the CJ products until the integral equals the flow velocity u2 = U_CJ - c2 (the erratum procedure, 32 steps, converged to 0.1 % against 97 steps);
  alpha follows from the reflected characteristic crossing the Taylor wave (about 1.1) and beta = 0.53 is empirical. Against the tables of the erratum (1 bar, 300 K) the code gives:
  H2-O2 U_CJ 2840 m/s, gamma_e 1.129, Isp 190.6 s (table 189 s); H2-air 1978 m/s, 1.167, 125.1 s (124 s); C2H4-air 1824 m/s, 1.161, 118.3 s (118 s); C3H8-air 1800 m/s, 1.166, 115.9 s (116 s)
  (unit tests `test_equilibrium_isentrope_*`). Isp and I/V are independent of the tube size, so the model has no optimum diameter or length by itself: the size follows from the detonation limits
  (d >= 13 lambda for a round tube, L >= 7 lambda for DDT) and from the cycle time; with a fixed dead time per cycle the thrust T = I_V A L / (k L + t_dead) rises with L towards I_V A / k,
  k = exhaust factor / U_CJ + 1 / u_fill, and `--thrust-fraction` picks the length at which a given share of that limit is reached. The exhaust factor 10 (detonation plus exhaust time of about 10 L/U_CJ) is the
  authors' estimate; the fill velocity, dead time and purge factor are inputs, not predictions. The reflected-wave test uses the shock adiabat of ambient air (gamma 1.4): it switches at phi about 2.2 for H2-air as in the paper,
  but already at phi about 0.55 for H2/O2 where the paper quotes 0.8, so for H2/O2 the warning is conservative.
* **PDE design search (`calc pde --optimize`).** The impulse model gives the impulse per volume I_V once; every trial tube (D, L) then has I = I_V A L, cycle time tau(L) = exhaust factor L/U_CJ + L/u_fill + t_dead and thrust
  T = I / tau. Limits default to d >= 13 lambda (to 5 x that) and L >= 7 lambda (to 100 x that); `--d-range` and `--l-range` replace them. With `--target-thrust` the smallest-volume tube is found exactly
  (T = I_V A L / tau gives the area for each length; the volume T tau / I_V grows with L, so the shortest admissible length with D <= D_max wins; the bisection on L applies when the diameter limit is active) and checked
  against the grid. Three behaviours follow from the model, not from the search: thrust grows with both D and L (the largest-thrust design is the corner of the envelope); thrust per volume falls with L through the dead time
  (the best is the shortest tube); the smallest tube for a target is short and wide, often L/D < 1, a shape the model cannot judge, so `--min-ld` is the user's constraint. Weight, valves, noise and efficiency of the fill
  system are not modelled: the search trades size, area and cycle time only.
* **Thrust of a pulse.** `post thrust` integrates the pressure force on the wall patches only (no outlet momentum flux: the gas leaving the open end is accounted for by the
  pressure on the converging and flared walls and on the head, as in the internal-thrust balance of an engine whose external surfaces see p_0). It uses the cell pressure next to a
  face, so it is first order; the time resolution of the output limits the impulse integral (`write_every`). An impulse of an unfinished pulse is a lower bound (the command says so).
  The PDE examples are planar half sections: `--scale 2` doubles the forces for the symmetric engine, and the depth factor of a 2-D mesh (H / thickness) must be applied separately.

## post: reading results
| command | result |
|---|---|
| `info` | cells, patches, times, fields, extrema of the latest time |
| `history` | p_max (and its x), T_max/T_min, |U|_max, Qdot_max versus time |
| `front [--cj]` | largest x (`--axis`) of cells with `p` above `--rise` x the far-end value (or `--threshold`); speed between outputs and a least-squares speed over the last half; `--cj` prints D_CJ of the far-end mixture and the ratio |
| `probe --at x,y,z` | time series at the nearest cell |
| `profile --from a --to b -n N` | values along a line at one time |
| `integrals [--species]` | mass, momentum, kinetic energy, species masses versus time (volumes from the mesh) |
| `csv --time T` | all cells: x, y, z and the scalar fields |
| `thrust --patches head,convWall,... [--scale k] [--exhaust x\|y\|z] [--reverse] [--p0 P] [--charge-mass kg] [--fuel H2]` | **thrust and impulse** of an engine from the pressure on its wall patches: F = -sum (p - p0) S_x over the faces (S = outward area vector; p = pressure of the cell next to the face), per patch and in total, the **impulse** by the trapezoid rule, the peak thrust and the **specific impulse** I / (m g0) with the charge mass from the mesh at the first time (times `--scale`) or `--charge-mass`, and the fuel-only Isp with `--fuel`. `--scale 2` for a half-section model |

All accept `--tmin --tmax --every` (time selection) and `--csv file`. Derived fields: `Umag`, `Ux/Uy/Uz`, `Mach`.
Caution: the front detector assumes the undisturbed gas is at the far end and below the threshold; it is a
threshold front, not a shock-capturing analysis.

## gif: animations without plotting libraries
`nativefoam gif CASE FIELD -o out.gif`: 1-D tubes (cells in one row) give a line plot, 2-D cases a colour map of
the cells (grey = outside the domain), 3-D cases a plane (`--slice z=0.01`, default mid z; axis-aligned planes).
Options: `--cmap viridis|inferno|jet|coolwarm|gray|hot`, `--log`, `--range min,max`, `--tmin/--tmax/--every/--max-frames`,
`--no-zero`, `--size` (width in px), `--fps`, `--hold` (seconds on the last frame), `--trace-first` (line plots),
`--stretch` (flat 2-D cases are stretched vertically and labelled). The scale is fixed over all frames. The GIF encoder
is checked against an independent decoder (and against Pillow during development). Large meshes (> 1e5 cells) are slow
because the rasteriser is pure Python.
