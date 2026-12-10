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

Method notes: equilibrium by element-potential Newton iteration (T >= 400 K); CJ = minimum of the equilibrium
Hugoniot speed; ZND = steady 1-D conservation equations with the species ODEs integrated by a linearly implicit
step-doubling scheme (about 3 s for the 9-species H2 set); progress variable xi from the chemical energy
(enthalpy of formation) of the mixture. Rule of thumb used for the verdict: >= 20 cells per induction length for a
resolved structure, < 5 is demonstration quality. Reference check: stoichiometric H2-air, 1 atm, 300 K gives
D_CJ = 1977.6 m/s, p_CJ = 15.6 atm, T_CJ = 2967 K, T_flame = 2389 K (literature with NOx: ~1.97 km/s, 15.6 atm, ~2950 K);
the unit tests check these ranges and the internal consistency (detailed balance, element conservation,
Rankine-Hugoniot relations). They were not compared with CEA; for `GRI30` equilibrium temperatures and ignition delays were compared with Cantera (agreement within 2 K in equilibrium temperature and 1.2 % in ignition delay, `docs/GRI30.md`).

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
