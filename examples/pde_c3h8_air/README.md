# pde_c3h8_air: pulsed detonation engine with propane

A **pulsed detonation engine (PDE)** as a planar half-section, with propane-air, for studying the detonation, the blow-down and the pressure history at the thrust wall of one pulse. It is the base case of a family (one example per fuel: `pde_h2_air`, `pde_ch4_air`, `pde_c2h4_air`, `pde_c2h2_air`, `pde_c3h8_air`, and the partial-fill variant); see `docs/PDE.md`.

The three parts of a pulsed detonation engine, as in the sketch this example is built from:

1. **Detonation chamber** (x = 0-75 mm, 50 mm high): closed at the head, the stoichiometric charge burns here; a combustion wave starts at the head and becomes (or does not become) a detonation.
2. **Nozzle** (converging section, x = 75-118 mm, to a 22 mm throat-like duct): guides the burnt gas and shapes its expansion. In a PDE the nozzle is optional;
   the open end of a straight tube can serve as the exhaust.
3. **Exhaust** (duct x = 118-208 mm, 22 mm high, and a flared bell x = 208-227 mm, 43 mm at the exit): the burnt gas leaves here, the chamber pressure falls and the engine is ready for the next fill.

| | |
|---|---|
| geometry | half-section above the symmetry line, 227 mm long, **5675 quad cells** (227 x 25; 1 mm long, 1 mm high in the chamber, 0.44 mm high in the duct); `tools/make_example_mesh.py`, function `pde2d` |
| patches | `head` (closed thrust wall, 25 faces, `wall`), `chamberWall` (75), `convWall` (43), `ductWall` (90), `bellWall` (19) (all `slip`), `symAxis` (227, **symmetry by its name**), `outlet` (exit plane, 25, zeroGradient) |
| mixture | stoichiometric C3H8-air (`fuel = dict(C3H8=1)`), 101325 Pa, 300 K everywhere (the whole engine is filled) |
| mechanism | `GRI30`, 34-species sub-mechanism: the C/H/O set plus C3H7 and C3H8 (200 reactions) |
| ignition | `box` x < 6 mm: 3 MPa (30 bar), 2500 K (150 cells: a planar slab at the head, not a point source) |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 4e-4` (the wave needs about 126 us to cross 227 mm at D_CJ, then the blow-down), `write_every = 2e-5` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/pde_c3h8_air
cd examples/pde_c3h8_air/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```

**What the run shows.** At the closed head the pressure first rises to the detonation level (the CJ pressure is 18.25 x p0, and the pressure at a closed wall after the reflection is higher still) and then decays as the burnt gas leaves. The
pressure of the head cells, integrated over time, is the impulse of the pulse (see below). The geometry is a planar slab, not an axisymmetric engine (item 30 of `KNOWN_ISSUES.md`).

## Chamber size and cell size
The detonation cell width of the mixture (Gavrikov correlation of `calc cellsize`, 1 atm, 300 K, GRI-Mech 3.0/NH3-33 chemistry, `docs/TOOLS.md`) is about **51.5 mm**: the 50 mm chamber is 0.97 cells wide and the 22 mm duct 0.43 cells wide. Detonations need a tube of roughly one cell width or more (single-head spin limit d ~ lambda/pi = 16.4 mm; critical channel width 3-6 lambda = 154 mm-309 mm), so **this engine size is too small for a self-sustained detonation of this mixture**: the run is a study of an initiation slab in a chamber that cannot support the wave (decaying shock-flame complex), and the geometry has to be scaled up (or the mixture made more sensitive with oxygen) to detonate.

## Tools: before and after the run
All numbers by `nativefoam calc` for the stoichiometric mixture (the idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture density / sound speed | 1.197 kg/m3 / 340.22 m/s |
| Chapman-Jouguet speed D_CJ | 1808.11 m/s (Mach 5.31) |
| CJ pressure / temperature | 1.85 MPa (18.25 atm) / 2844.9 K |
| von Neumann spike | 3.41 MPa (33.69 atm), 1552.8 K |
| main CJ products (mole fractions) | N2 0.7119, H2O 0.1383, CO2 0.08425, CO 0.02934, O2 0.01488, OH 0.01089, H2 0.006811, H 0.001835, O 0.001833 |
| ZND induction length / xi = 0.9 at | 2.3 mm / 3.69 mm |
| ignition slab state | rho = 4.253 kg/m3, c = 930.2 m/s |

**Resolution.** `calc znd` counts the smallest cell (0.44 mm, in the duct): **5.22 cells per induction length** ("coarse: qualitative at best"). Along the flow the cells are 1 mm long: 2.3 cells per induction length in the chamber. `calc budget`: dt ~ 2.43e-08 s, about 1.64e+04 steps, 9.33e+07 cell-updates for 4e-4 s.

```bash
python3 bin/nativefoam calc cj      examples/pde_c3h8_air
python3 bin/nativefoam calc znd     examples/pde_c3h8_air          # about 1 min with 32 species
python3 bin/nativefoam calc budget  examples/pde_c3h8_air
python3 bin/nativefoam calc cellsize examples/pde_c3h8_air --diameter 0.05 --length 0.227   # cell size and tube criteria for the chamber
```

**Impulse of the pulse (thrust surrogate).** The pressure at the head wall gives the head-end impulse per unit depth, I = H integral of (p_head - p0) dt with H = 0.05 m (the full chamber height; the half-model has 0.025 m):
```bash
python3 bin/nativefoam post probe   examples/pde_c3h8_air/foam --at 0.0005,0.0005,0 --fields p,T     # the cell at the head wall next to the axis
python3 bin/nativefoam post history examples/pde_c3h8_air/foam                                        # p_max and its position versus time
python3 bin/nativefoam post profile examples/pde_c3h8_air/foam --from 0.0005,0.0005,0 --to 0.2265,0.0005,0 --fields p,T,Ux -n 227   # along the axis
python3 bin/nativefoam gif examples/pde_c3h8_air/foam p -o p.gif --trace-first --no-zero --stretch
python3 bin/nativefoam gif examples/pde_c3h8_air/foam T -o T.gif --cmap inferno --stretch
```
The head pressure alone ignores the forces on the converging and flared walls (they have their own patches, `convWall` and `bellWall`, so their forces can be added later). It is the number to compare
between fuels, not the engine's thrust. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
