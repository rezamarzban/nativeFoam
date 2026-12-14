# nativeFoam

Generate the **OpenFOAM-8** input files of a reacting-flow case from **two simple files**:

```
mycase/
  case.py     # one page of parameters
  mesh.msh    # the Gmsh mesh of the case (ASCII, MSH 2.2 or 4.1)
```
```
python3 bin/nativefoam mycase          # -> mycase/foam/  (standard OpenFOAM case)
cd mycase/foam && detonationFoam_V2.0  # or decomposePar + mpirun ... -parallel
```
Pure Python 3 (>= 3.8), standard library only (including the GIF writer). OpenFOAM is **not** needed to generate a case.
nativeFoam only writes input files; running, post-processing and everything else is plain OpenFOAM.

Current profile: **detonationFoam** ([JieSun-pku/detonationFoam](https://github.com/JieSun-pku/detonationFoam), branch
`detonationFoam_V1.2_OF8`). The core (mesh, fields, thermo, chemistry) is solver independent; a solver is a small
profile in `casegen.py`, so reactingFoam, rhoCentralFoam, ... can be added without touching the rest.

## case.py
```python
mesh = "mesh.msh"
scale = 1                                  # mesh unit -> metres
pressure = 101325                          # Pa
temperature = 300                          # K
phi = 1.0; fuel = dict(H2=1); oxidizer = dict(O2=1, N2=3.76)     # or: composition = dict(H2=2, O2=1, N2=3.76)
species = ["N2","H","H2","O","OH","H2O","HO2","H2O2","O2"]      # optional sub-mechanism
regions = [dict(shape="box", min=(-1,-1,-1), max=(0.005,1,1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")
end_time = 3e-5
write_every = 1e-6
```
The file is parsed, never executed (literals, arithmetic, `dict(...)`, `_private` helpers only).

| parameter | meaning |
|---|---|
| `mesh, pressure, temperature, end_time, write_every` | required |
| `composition` (mole fractions) **or** `phi`+`fuel`+`oxidizer` | initial mixture (stoichiometry from the C/H/O content in the thermo file) |
| `mechanism` | built-in `"NH3-33"` (33 species, 251 reactions, from the detonationFoam tutorial) or `"GRI30"` (GRI-Mech 3.0: 53 species, 325 reactions, methane / acetylene / ethylene / ethane / propane / syngas, see [`docs/GRI30.md`](docs/GRI30.md)), or `dict(species=, reactions=, thermo=)` paths to OpenFOAM-format files of a custom mechanism |
| `species` | keep only these species; reactions involving others are dropped, third-body lists shortened |
| `inert` | inert species (default: the most abundant of AR, HE, N2 in the mixture) |
| `solver_type` | `NS_Sutherland` (default) or `Euler` (`NS_mixtureAverage` needs extra transport files: not generated) |
| `flux_scheme` | `Kurganov` (default), `HLL`, `HLLC`, `HLLCP`, `Tadmor`, `AUSMPlus`, `AUSMPlusUp` (the two AUSM schemes stopped the solver silently in CI: `KNOWN_ISSUES.md`, item 19; `Tadmor` has no example) |
| `reconstruction` | `Minmod` (default), `vanLeer`, `vanAlbada`, `linear` |
| `chemistry` | `DLB` (default, as in the tutorial), `standard`, `off` |
| `velocity` | initial velocity, default (0 0 0) |
| `regions` | list of `box` / `sphere` / `cylinder` regions with `p`, `T`, `U` and/or `composition` (SI metres, applied in order) |
| `boundaries` | per mesh patch: `wall`, `slip`, `symmetry`, `empty`, `inlet` (+`U`,`p`,`T`,`composition`), `outlet` (zeroGradient), `pressureOutlet` (+`p`); unnamed patches follow their type (`empty*`/`frontAndBack` -> empty, `sym*` -> symmetry, else wall) |
| `initial_dt, max_dt, max_co, max_acoustic_co` | time-step control (defaults: tutorial values) |
| `shock_stop_x` | stop when the leading shock passes this x (detonationFoam's `SW_position_limit`; default: never) |
| `n_procs`, `thickness` | decomposition (simple, along the longest axis); extrusion thickness of a 2-D mesh |

`nativefoam mycase --info` checks everything and writes nothing. Output goes to `mycase/foam` (`-o`, `--force`).

## What is generated
`0/` (`p T U`, the species of the mixture, `Ydefault`; nonuniform only where a region changes a value),
`constant/` (`polyMesh`, `thermophysicalProperties`, `chemistryProperties`, `combustionProperties`,
`momentumTransport`, `solverTypeProperties`, `foam/{species,reactions,thermo}.foam`),
`system/` (`controlDict`, `fvSchemes`, `fvSolution`, `decomposeParDict`). The dictionaries equal those of
`tutorials/1D_NH3_O2_cracking_0.3_detonation` when given the same parameters (unit test `TutorialRegression`).
The Gmsh mesh is converted to `constant/polyMesh` in Python (tets, hexes, prisms, pyramids; a pure 2-D mesh is
extruded to one cell with an `empty` front/back patch).

## Tools: calculators, post-processing, GIF
```bash
nativefoam calc cj mycase        # D_CJ, CJ/von Neumann states   (also: mixture equilibrium znd ignition budget)
nativefoam calc cellsize mycase  # detonation cell size estimate, d_c ~ 13 lambda, DDT size, mesh h and cell count
nativefoam calc blast --vessel-p 1e7 --vessel-v 1 --symmetry 8   # TNT equivalent, p_s(R), blast3d-style hot sphere
                                 # (also: calc bleve, calc mixing, calc vce: no mechanism needed)
nativefoam calc flammability mycase   # LEL / UEL of the case's mixture (Le Chatelier), T and p corrections; cellsize also gives the Gavrikov cell size
nativefoam calc nozzle mycase --pc 7e6 --eps 40 --p0 0 --At 0.01   # rocket nozzle: c*, CF, thrust, Isp (equilibrium / frozen / ideal), sizing, angle sweep
nativefoam calc rocket --isp 300 --dv 3000 --m0 10000              # Tsiolkovsky; also: calc oxfuel C3H8 (stoichiometric O/F), calc pde mycase --diameter D --length L [--model: PDE impulse, Isp, thrust]
nativefoam post thrust mycase --patches head,convWall,bellWall --scale 2   # thrust, impulse and Isp of a pulse from the wall pressure
nativefoam calc znd mycase       # reaction-zone length and 'cells per induction length' of the case's mesh
nativefoam post front mycase/foam --cj   # measured front speed / D_CJ   (also: info history probe profile integrals csv)
nativefoam gif mycase/foam p -o p.gif    # animated GIF (1-D line plot, 2-D map, 3-D slice)
```
See [docs/TOOLS.md](docs/TOOLS.md). Pure standard library; the calculators use the same thermo/reaction data as the solver.

## Examples
Fifty-two ready-to-run, documented examples in [`examples/`](examples/README.md) (table, and an index of which example shows which feature):
`tube1d` (1-D, with the full description of the solver's **output files** in [`examples/tube1d/OUTPUT.md`](examples/tube1d/OUTPUT.md)),
`shocktube_air` (non-reacting Sod tube with exact reference values), `channel2d` (2-D workflow), `diffraction2d` (mesh in mm,
sudden expansion), `blast3d` (3-D octant, sphere region, symmetry planes), `shocktube_heliumargon` (two gases, exact
reference script), `ignition_tube1d` (autoignition in a closed box), `nh3_tube1d` (full 33-species mechanism),
`stratified1d` (lean / stoichiometric / rich layers), `cylinder_driver3d` (`cylinder` region in 3-D), `blast2d` (circular
2-D blast), `step2d` (Mach 2 over a step: `inlet` and `pressureOutlet`), `tet_blast3d` (tetrahedral mesh), `h2_argon1d`
(argon-diluted detonation tube), `riemann2d` (four-quadrant Riemann problem), `flatplate2d` (viscous boundary layer on a graded mesh),
`shock_block2d` (triangle mesh -> prisms), `mixed_blast3d` (hexahedra + pyramids), `jet2d` (helium jet with its own inlet gas) and
`onestep_mechanism1d` (custom mechanism files), `reflected_shock1d` (reflected-shock ignition), `shock_bubble2d` (shock on a helium bubble),
`viscous_shocktube2d` (shock-induced boundary layer), `ramp2d` (oblique shock, sheared mesh), `wedge_shock2d` (shock reflection on a ramp),
`tadmor_sod1d` (the `Tadmor` flux), `standard_chem_tube1d` (`chemistry = "standard"`), `msh41_tube1d` (Gmsh MSH 4.1 mesh),
`nh3_air_phi1d` (NH3/H2 blend in air by `phi`), `baffles2d` (channel with baffles), `cube_shock3d` (shock on a cube, 3-D),
`colliding_blasts3d` (two blasts in a closed box), `timestep_control1d` (the time-step controls) and ten hydrocarbon examples with the new built-in
GRI-Mech 3.0 (`mechanism = "GRI30"`): methane-air (`ch4_air_tube1d`), acetylene (`c2h2_air_tube1d`, `c2h2_o2_ar_tube1d`), ethylene-oxygen (`c2h4_o2_tube1d`),
methane-oxygen-argon (`ch4_o2_ar_tube1d`), propane (`c3h8_air_tube1d`), ethane (`c2h6_air_tube1d`), syngas (`syngas_air_tube1d`), an H2/CH4 blend
(`h2_ch4_air_tube1d`) and methane autoignition (`ch4_ignition_tube1d`). Six **pulsed detonation engine** examples (`pde_h2_air`, `pde_ch4_air`, `pde_c2h4_air`,
`pde_c2h2_air`, `pde_c3h8_air`, `pde_c2h4_air_partial_fill`: chamber, converging nozzle, exhaust duct and bell) are described in [`docs/PDE.md`](docs/PDE.md).

## Run with a container image
Any image that provides OpenFOAM-8 and `detonationFoam_V2.0` works; the CI workflow pulls `ghcr.io/<owner>/detonationfoam:latest`, where `<owner>` is the
owner of the repository.
```
docker run -it --rm -v $PWD:/work ghcr.io/<owner>/detonationfoam:latest
cd /work/examples/tube1d/foam && detonationFoam_V2.0 | tee log.solver
```

## Tests
`python3 -m unittest discover -s tests`. The workflow `.github/workflows/tests.yml` also generates the examples and
runs them for a few steps inside the OpenFOAM-8 + detonationFoam image (`tube1d` and `shocktube_air` must pass; the
forty-seven newest examples are non-blocking smoke runs). See `KNOWN_ISSUES.md` and `NOTICE.md`.
