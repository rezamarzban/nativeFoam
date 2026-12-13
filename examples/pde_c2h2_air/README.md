# pde_c2h2_air: pulsed detonation engine with acetylene

A **pulsed detonation engine (PDE)** as a planar half-section, with acetylene-air, for studying the detonation, the blow-down and the pressure history at the thrust wall of one pulse. It is the base case of a family (one example per fuel: `pde_h2_air`, `pde_ch4_air`, `pde_c2h4_air`, `pde_c2h2_air`, `pde_c3h8_air`, and the partial-fill variant); see `docs/PDE.md`.

The three parts of a pulsed detonation engine, as in the sketch this example is built from:

1. **Detonation chamber** (x = 0-75 mm, 50 mm high): closed at the head, the stoichiometric charge burns here; a combustion wave starts at the head and becomes (or does not become) a detonation.
2. **Nozzle** (converging section, x = 75-118 mm, to a 22 mm throat-like duct): guides the burnt gas and shapes its expansion. In a PDE the nozzle is optional;
   the open end of a straight tube can serve as the exhaust.
3. **Exhaust** (duct x = 118-208 mm, 22 mm high, and a flared bell x = 208-227 mm, 43 mm at the exit): the burnt gas leaves here, the chamber pressure falls and the engine is ready for the next fill.

| | |
|---|---|
| geometry | half-section above the symmetry line, 227 mm long, **5675 quad cells** (227 x 25; 1 mm long, 1 mm high in the chamber, 0.44 mm high in the duct); `tools/make_example_mesh.py`, function `pde2d` |
| patches | `head` (closed thrust wall, 25 faces, `wall`), `chamberWall` (75), `convWall` (43), `ductWall` (90), `bellWall` (19) (all `slip`), `symAxis` (227, **symmetry by its name**), `outlet` (exit plane, 25, zeroGradient) |
| mixture | stoichiometric C2H2-air (`fuel = dict(C2H2=1)`), 101325 Pa, 300 K everywhere (the whole engine is filled) |
| mechanism | `GRI30`, 32-species C/H/O sub-mechanism (186 reactions) |
| ignition | `box` x < 6 mm: 3 MPa (30 bar), 2500 K (150 cells: a planar slab at the head, not a point source) |
| solver | `Euler`, `HLLC`, DLB chemistry |
| time | `end_time = 4e-4` (the wave needs about 121 us to cross 227 mm at D_CJ, then the blow-down), `write_every = 2e-5` (20 output times), `n_procs = 4` |

```bash
python3 bin/nativefoam examples/pde_c2h2_air
cd examples/pde_c2h2_air/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```

**What the run shows.** At the closed head the pressure first rises to the detonation level (the CJ pressure is 19.20 x p0, and the pressure at a closed wall after the reflection is higher still) and then decays as the burnt gas leaves. The
pressure of the head cells, integrated over time, is the impulse of the pulse (see below). The geometry is a planar slab, not an axisymmetric engine (item 30 of `KNOWN_ISSUES.md`).

## Chamber size and cell size
The detonation cell width of the mixture (Gavrikov correlation of `calc cellsize`, 1 atm, 300 K, GRI-Mech 3.0/NH3-33 chemistry, `docs/TOOLS.md`) is about **28 mm**: the 50 mm chamber is 1.8 cells wide and the 22 mm duct 0.79 cells wide. This is only a few cells: the wave is marginal (d_min ~ lambda/pi = 8.91 mm; critical channel width 3-6 lambda = 84 mm-168 mm), so a reliable detonation needs a larger chamber or some oxygen enrichment.

## Tools: before and after the run
All numbers by `nativefoam calc` for the stoichiometric mixture (the idealised equilibrium CJ state and steady ZND structure):

| quantity | value |
|---|---|
| mixture density / sound speed | 1.1631 kg/m3 / 346.49 m/s |
| Chapman-Jouguet speed D_CJ | 1879.21 m/s (Mach 5.42) |
| CJ pressure / temperature | 1.95 MPa (19.20 atm) / 3148.7 K |
| von Neumann spike | 3.55 MPa (35.00 atm), 1693.2 K |
| main CJ products (mole fractions) | N2 0.7229, CO2 0.08841, CO 0.06539, H2O 0.06078, O2 0.02903, OH 0.0163, O 0.007112, H2 0.005841, H 0.004229 |
| ZND induction length / xi = 0.9 at | 1.06 mm / 2.19 mm |
| ignition slab state | rho = 4.132 kg/m3, c = 954.88 m/s |

**Resolution.** `calc znd` counts the smallest cell (0.44 mm, in the duct): **2.40 cells per induction length** ("very coarse: the reaction zone is not resolved (demonstration only)"). Along the flow the cells are 1 mm long: 1.06 cells per induction length in the chamber. `calc budget`: dt ~ 2.34e-08 s, about 1.71e+04 steps, 9.7e+07 cell-updates for 4e-4 s.

```bash
python3 bin/nativefoam calc cj      examples/pde_c2h2_air
python3 bin/nativefoam calc znd     examples/pde_c2h2_air          # about 1 min with 32 species
python3 bin/nativefoam calc budget  examples/pde_c2h2_air
python3 bin/nativefoam calc cellsize examples/pde_c2h2_air --diameter 0.05 --length 0.227   # cell size and tube criteria for the chamber
```

**Impulse of the pulse (thrust surrogate).** The pressure at the head wall gives the head-end impulse per unit depth, I = H integral of (p_head - p0) dt with H = 0.05 m (the full chamber height; the half-model has 0.025 m):
```bash
python3 bin/nativefoam post probe   examples/pde_c2h2_air/foam --at 0.0005,0.0005,0 --fields p,T     # the cell at the head wall next to the axis
python3 bin/nativefoam post history examples/pde_c2h2_air/foam                                        # p_max and its position versus time
python3 bin/nativefoam post profile examples/pde_c2h2_air/foam --from 0.0005,0.0005,0 --to 0.2265,0.0005,0 --fields p,T,Ux -n 227   # along the axis
python3 bin/nativefoam gif examples/pde_c2h2_air/foam p -o p.gif --trace-first --no-zero --stretch
python3 bin/nativefoam gif examples/pde_c2h2_air/foam T -o T.gif --cmap inferno --stretch
```
The head pressure alone ignores the forces on the converging and flared walls (they have their own patches, `convWall` and `bellWall`, so their forces can be added later). It is the number to compare
between fuels, not the engine's thrust. Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
