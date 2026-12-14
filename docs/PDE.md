# Pulsed detonation engine (PDE) examples

`examples/pde_*` are planar half-section models of a pulsed detonation engine with the usual fuels: `pde_h2_air` (hydrogen), `pde_ch4_air` (methane),
`pde_c2h4_air` (ethylene), `pde_c2h2_air` (acetylene), `pde_c3h8_air` (propane), and `pde_c2h4_air_partial_fill` (ethylene, 70 % fill with an air buffer).
All use the same geometry, the same ignition and the same output times, so that one pulse can be compared between fuels.

## The three parts
1. **Detonation chamber**: closed at the head; the charge burns here. The combustion wave starts at the head and develops into a detonation (if the chamber is large
   enough: see "Chamber size" below).
2. **Nozzle**: here a converging section from the 50 mm chamber to a 22 mm duct. A nozzle is not required in every PDE: a straight tube whose open end is the exhaust is
   an equally valid design (set `Lc = 0` and `R2 = R1` in `pde2d`).
3. **Exhaust**: a straight duct and a flared bell. The burnt gas leaves through it, the chamber pressure falls and the engine can be refilled.

## Geometry and how to change it
The mesh is written by `tools/make_example_mesh.py`, function `pde2d(h, L1, Lc, Ld, Lb, R1, R2, R3, ny)` (lengths in metres):

| parameter | meaning | default |
|---|---|---|
| `L1`, `R1` | chamber length, half-height | 75 mm, 25 mm |
| `Lc`, `R2` | converging section length, duct half-height | 43 mm, 11 mm |
| `Ld` | straight exhaust duct length | 90 mm |
| `Lb`, `R3` | flared bell length, exit half-height | 19 mm, 21.5 mm |
| `h`, `ny` | cell length, cells across the half-height | 1 mm, 25 |

A lattice of quads is sheared so that its upper edge follows the wall profile. Patches: `head`, `chamberWall`, `convWall`, `ductWall`, `bellWall`, `symAxis`
(symmetry by its name) and `outlet`. The walls have separate patches so that the pressure force on each segment can be integrated separately.
The dimensions are those of the PDE sketch these examples come from, scaled to a 50 mm chamber (227 mm in all).

## One pulse in the example
The whole engine is filled with the stoichiometric mixture at 1 atm / 300 K; a hot slab (30 bar, 2500 K, x < 6 mm) at the head plays the ignition; the run covers
the passage of the wave (about 125 us) and the start of the blow-down (`end_time = 4e-4`). The head pressure integrated over time is the impulse per unit depth of one pulse:

    I = H integral (p_head - p0) dt,   H = full chamber height (0.05 m; the half-model has 0.025 m)

(`nativefoam post probe CASE/foam --at 0.0005,0.0005,0 --fields p`). It does not include the forces on the converging and flared walls, which are on separate patches.

## Chamber size and the cell width
A detonation needs a chamber of about one cell width or more. With the cell widths of the Gavrikov correlation (`calc cellsize`, 1 atm, 300 K, stoichiometric):

| fuel | cell width (Gavrikov) | 50 mm chamber / cell | 22 mm duct / cell |
|---|---|---|---|
| hydrogen | 8.6 mm | 5.8 | 2.6 |
| acetylene | 28 mm | 1.8 | 0.8 |
| propane | 51.5 mm | 0.97 | 0.43 |
| ethylene | 149 mm | 0.34 | 0.15 |
| methane | 276 mm | 0.18 | 0.08 |

So the 50 mm engine of these examples can support a detonation of hydrogen-air, is marginal for acetylene and propane, and is too small for ethylene and methane in air
(for them use a larger engine, an oxygen-enriched oxidiser, or a sensitised mixture). The ethylene and acetylene cell widths come from GRI-Mech 3.0, outside its design range
(`KNOWN_ISSUES.md`), and are larger than usually measured. The examples are templates whose point is the setup and the comparison.

## Thrust per pulse and specific impulse
The wall patches are separate so that every segment's force can be taken: **`post thrust`** integrates the pressure force on the named patches,
per patch and in total, over the output times:

    python3 bin/nativefoam post thrust examples/pde_h2_air/foam --patches head,convWall,bellWall --scale 2 --fuel H2 --csv thrust.csv

* thrust of the engine = the force of the gas on the walls along the direction opposite to the exhaust (`--exhaust x`, `--reverse`), with the ambient pressure `--p0` subtracted;
  the head pushes the engine forward, the converging wall pushes it back, the flared bell pushes it forward again (a straight wall carries no axial force);
* the **impulse** is the time integral (trapezoid rule over the output times, so `write_every` sets the accuracy) and **Isp = I / (m g0)** uses the charge in the mesh at the
  first time (the whole engine is filled here); `--fuel H2` also gives the fuel-only Isp; `--scale 2` turns the half section into the symmetric engine;
* run until the thrust has died away: the command warns if the last output still carries more than 5 % of the peak thrust (the impulse is then a lower bound).

**`calc pde`** adds the planning side for a straight tube (diameter, length, fill fraction): charge mass, heat of combustion, D_CJ, detonation time, d / lambda against the 13 lambda rule
(round tube) or the 3-6 lambda channel width, L / lambda against 7 lambda, the cycle time and frequency from a fill velocity and a blow-down time, and, from the impulse of `post thrust`, the
Isp and the average thrust. **`calc nozzle`** gives the steady-flow counterpart for a rocket-type nozzle on the exhaust (c*, CF, Isp, optimum area ratio, throat and exit diameters, divergent length and half-angle trade-off).

## Impulse and thrust from equations (no CFD)
`calc pde --model` evaluates the analytical single-cycle model of a straight detonation tube (completely filled, directly initiated, open at one end):

    python3 bin/nativefoam calc pde examples/pde_h2_air --diameter 0.05 --length 0.5 --model --fuel H2 --fill-velocity 50 --dead-time 0.005

For stoichiometric H2-air at 1 bar and 300 K it gives P3 = 5.98 bar, c3 = 1029 m/s, alpha = 1.107, I/V = 1041 N s/m3, a mixture-based Isp of 125 s and a fuel-based Isp of 4380 s; the
CFD result of `post thrust` on the same tube can be compared with the model impulse (the model is ideal: no friction, ideal CJ front, direct initiation; the paper reports it 5 to 15 % below single-cycle experiments in unobstructed tubes and above experiments with obstacles). The output also lists
the detonation limits (13 lambda, 7 lambda) and, for a cycle model, the thrust against the tube length.

**Design search (trial and error on the equations).** `--optimize` repeats the model for a grid of diameters and lengths and reports the best tube for an objective:

    python3 bin/nativefoam calc pde examples/pde_h2_air --diameter 0.05 --length 0.5 --optimize --fill-velocity 50 --dead-time 0.005 --target-thrust 100 --min-ld 3

For a required average thrust of 100 N, H2-air, a fill velocity of 50 m/s and a dead time of 5 ms the exact smallest tube without a shape constraint is D = 0.132 m, L = 0.042 m (7 lambda, L/D = 0.32, 165 Hz, 5.8e-4 m3),
and with L/D >= 3 the grid gives D = 0.078 m (13 lambda), L = 0.243 m, 90 Hz, 1.2e-3 m3; the 50 mm x 0.5 m baseline reaches 58 N. The search needs the fill velocity because the cycle time, not the impulse,
decides the trade; the model's Isp and impulse per volume do not depend on the size. Compare the winning designs with `post thrust` on CFD cases of the same shapes.

**References for the equations**
* E. Wintenberger, J. M. Austin, M. Cooper, S. Jackson, J. E. Shepherd, "Analytical model for the impulse of single-cycle pulse detonation tube", Journal of Propulsion and Power 19(1), 22-38, 2003,
  doi:10.2514/2.6099 (preprint: https://www.shepherd.caltech.edu/EDL/publications/reprints/JPP3811.pdf; the long report with tables of predictions is GALCIT FM00-8, https://shepherd.caltech.edu/EDL/publications/reprints/FM00-8.pdf).
  Eqs. 8 (impulse), 12-13 and 29 (Taylor wave), 18-19 (alpha), 24 (quick formula, K about 4.3), 32-45 (effective energy and the Isp scaling) are implemented.
* The erratum, Journal of Propulsion and Power 20(4), 765-767, 2004 (https://www.shepherd.caltech.edu/EDL/publications/reprints/errata3811.pdf): the plateau state from the equilibrium isentrope, gamma_e at the CJ state, revised Table 2
  (used as the validation table). Related comments: Heiser and Pratt, J. Propulsion and Power 20(1), 189-191, 2004; Radulescu and Hanson, J. Propulsion and Power 20(5), 957-959, 2004.
* Cited by the paper for the other ingredients: Zitoun and Desbordes, Combustion Science and Technology 144, 93-114, 1999 (single-cycle impulse, beta); Endo and Fujiwara, Transactions of the Japan Society for Aeronautical and Space Sciences 44(146), 217-222, 2002;
  Heiser and Pratt, "Thermodynamic cycle analysis of pulse detonation engines", J. Propulsion and Power 18(1), 68-76, 2002 (cycle upper bounds); Dorofeev et al., Shock Waves 10, 2000 (L > 7 lambda).

## What is not done yet
The optimisation itself is left to the user: run the family of cases (chamber length and diameter, converging angle, bell length: `pde2d` parameters) and compare the `post thrust` impulses and Isp; the calculators
only bound the search space (cell size, 13 lambda, 7 lambda, divergence efficiency, and the thrust-against-length trade of `calc pde --model`). An axisymmetric model, a refill/purge cycle and an ambient plume outside the exit plane are still future work.
