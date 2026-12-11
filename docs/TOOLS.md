# Calculators, post-processing and GIF tools

All three are subcommands of `nativefoam` (Python 3, standard library only):
`nativefoam calc ...`, `nativefoam post ...`, `nativefoam gif ...`; `nativefoam <case>` still generates a case.
`CASE` is a case directory with `case.py` (calc) or a generated/run case directory (post, gif; the directory
that contains `foam/` also works). Parallel runs must be reconstructed first (`reconstructPar`).

## calc: numbers you need before running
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
| `znd [--overdrive f] [--csv file]` | induction length (max d xi/dx), xi = 0.1/0.5/0.9 lengths and times; **cells per induction length of your mesh with a verdict**, and the h needed for 20 cells |
| `ignition --T 900,1000,1200` | constant-pressure autoignition delay (time of max dT/dt) |
| `budget` | estimated dt (Courant limit with the fastest signal speed), number of steps, cell-updates, outputs |
| `cellsize [--factor A] [--diameter D --length L]` | **detonation cell size** lambda = A x induction length (default A = 29, with A = 10 and 50 for the spread); tube criteria d_c ~ 13 lambda, single-head spin d ~ lambda/pi, DDT size L >= 7 lambda; mesh h for `--cells-per-induction` (default 20), cells per lambda, and the **cell count** of a channel/tube of the given size |
| `blast` | TNT equivalent of `--energy`, `--tnt-mass` or a burst vessel (`--vessel-p`, `--vessel-v`, Brode energy); distances for given overpressures (`--overpressure 5,10,..` kPa) or overpressure at `--distance`; with `--radius` (or a vessel) the **hot-sphere initial state** for a `blast3d`-style case (`--symmetry 8` for an octant) |
| `bleve` | superheat limit (0.895 Tc), flash fraction, superheat and blast energy, fireball size and duration, rupture temperature (Antoine), hydraulic pressure rise; `--fluid propane\|gasoline` or your own `--mass --Tb --Tc --cp --hfg --Trupt` |
| `mixing --length L [--x0 f]` | Gr, Sc, Sh, diffusion and convective mixing times of a gas release in a column; with `--x0` the diffusion profile at `--times`, the flammable span between `--lel` and `--uel`, and `--emit-regions T` prints layered `regions` (composition per box) for a stratified `case.py` |

`blast`, `bleve` and `mixing` need no case or mechanism; `cellsize` is `znd` plus the formulas of `nativefoam/hazard.py`.

Method notes: equilibrium by element-potential Newton iteration (T >= 400 K); CJ = minimum of the equilibrium
Hugoniot speed; ZND = steady 1-D conservation equations with the species ODEs integrated by a linearly implicit
step-doubling scheme (about 3 s for the 9-species H2 set); progress variable xi from the chemical energy
(enthalpy of formation) of the mixture. Rule of thumb used for the verdict: >= 20 cells per induction length for a
resolved structure, < 5 is demonstration quality. Reference check: stoichiometric H2-air, 1 atm, 300 K gives
D_CJ = 1977.6 m/s, p_CJ = 15.6 atm, T_CJ = 2967 K, T_flame = 2389 K (literature with NOx: ~1.97 km/s, 15.6 atm, ~2950 K);
the unit tests check these ranges and the internal consistency (detailed balance, element conservation,
Rankine-Hugoniot relations). They were not compared with CEA; for `GRI30` equilibrium temperatures and ignition delays were compared with Cantera (agreement within 2 K in equilibrium temperature and 1.2 % in ignition delay, `docs/GRI30.md`).

### Notes on cellsize, blast, bleve, mixing
These are closed-form engineering estimates (`nativefoam/hazard.py`), taken from the `massTransfer` and `RedFluid` notes
and from the open literature, **for planning a simulation, not for safety design**.
* **Cell size.** lambda = A Delta_i with the ZND induction length of `znd`; A is empirical and differs between mixtures
  (the output shows A = 10, your value, and 50). For stoichiometric H2-air at 1 atm the default gives about 6 mm, while measured
  cells are of the order of 10 mm: the estimate is good to a factor of two at best, so prefer a measured value when you have one.
  d_c ~ 13 lambda (Mitrofanov and Soloukhin; Lee) and L >= 7 lambda (the Dorofeev-type DDT criterion quoted in the RedFluid notes) are rules of thumb.
* **Blast.** Overpressure vs scaled distance Z = R / W^(1/3) is the Kinney-Graham fit for a TNT free-air burst
  (`--surface` multiplies W by 1.8); E_TNT defaults to 4.6 MJ/kg as in the `massTransfer` scripts (`--tnt-energy 4.184e6` for the other common value).
  The vessel burst energy is Brode's (p1 - p0) V / (gamma - 1). The scaled distances of the scripts (glass 14.5, eardrum 3.7, lung 2.8)
  give 6.3, 52.6 and 96 kPa with this fit. The hot sphere is a uniform-pressure kernel: it does not reproduce the near field of a real
  vessel burst, and a kernel above 6000 K is flagged because the thermodynamic data end there.
* **BLEVE.** Flash fraction cp dT / h_fg, fireball D = 5.8 m^(1/3) and the two published durations (Roberts 0.45 m^(1/3), and the script's 0.9 m^(1/4)) are shown side by side because they differ by up to a factor 2.
  The property values of `--fluid propane|gasoline` are the illustrative ones of the script.
* **Mixing.** The exact series solution of diffusion in a column with a closed bottom and an open top (it reproduces the finite-difference
  solution of the acetylene script to 3 digits, unit test `test_diffusion_series_matches_finite_differences`); Sh = 0.59 (Gr Sc)^(1/4) for a buoyant gas, Sh = 1 otherwise.
  Natural-convection correlations are order-of-magnitude.
* **Not used from RedFluid:** the README's critical expansion ratio sigma* = e^x with x ~ 25 giving 3.7 is inconsistent (e^25 is about 7e10),
  and the table of 49 stoichiometric fuel-air constants lists a lower heat release for propane than for methane; neither was turned into a tool.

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
