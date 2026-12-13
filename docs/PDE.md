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

## What is not done yet
The optimisation itself is left to the user: run the family of cases (chamber length and diameter, converging angle, bell length: `pde2d` parameters) and compare the `post thrust` impulses and Isp; the calculators
only bound the search space (cell size, 13 lambda, 7 lambda, divergence efficiency). An axisymmetric model, a refill/purge cycle and an ambient plume outside the exit plane are still future work.
