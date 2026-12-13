# Examples

Each folder contains `case.py` (the parameters), `mesh.msh` (Gmsh ASCII 2.2) and a `README.md`. Generate and run:
```bash
python3 bin/nativefoam examples/<name>          # -> examples/<name>/foam
cd examples/<name>/foam && detonationFoam_V2.0 | tee log.solver
```

| example | what it shows | cells | solver | stops at |
|---|---|---|---|---|
| [tube1d](tube1d/) | 1-D tube, hot driver in H2-air; **outputs documented here** ([OUTPUT.md](tube1d/OUTPUT.md)) | 400 | NS_Sutherland | 3e-5 s |
| [shocktube_air](shocktube_air/) | non-reacting Sod shock tube; `tools/shocktube_check.py` compares the result with the exact solution; `chemistry = "off"` | 500 | Euler | 6e-4 s |
| [channel2d](channel2d/) | 2-D planar workflow (automatic `empty` extrusion), symmetry walls, `shock_stop_x`, parallel | 16 000 | NS_Sutherland | 4e-5 s / x = 95 mm |
| [diffraction2d](diffraction2d/) | mesh in millimetres (`scale`), sudden expansion, slip walls | 8 800 | Euler | 5e-5 s / x = 59.5 mm |
| [blast3d](blast3d/) | 3-D hex mesh, `sphere` region, symmetry planes (octant) | 8 000 | Euler | 2e-5 s |
| [shocktube_heliumargon](shocktube_heliumargon/) | non-reacting He/Ar shock tube: two gases across a contact, region `composition`; exact reference in `exact.py` | 500 | Euler | 4e-4 s |
| [ignition_tube1d](ignition_tube1d/) | no regions: uniform H2-air at 1200 K ignites in a closed box; compare with `calc ignition` | 20 | Euler | 2e-4 s |
| [nh3_tube1d](nh3_tube1d/) | the **full 33-species / 251-reaction** `NH3-33` mechanism, cracked NH3 + O2, hot driver | 400 | NS_Sutherland | 3e-5 s |
| [stratified1d](stratified1d/) | stoichiometric / lean / rich layers through region `composition`, with their D_CJ values | 400 | NS_Sutherland | 4e-5 s |
| [cylinder_driver3d](cylinder_driver3d/) | the `cylinder` region as a hot core in a 3-D tube (no extrusion), parallel | 4 000 | Euler | 6e-5 s / x = 75 mm |
| [blast2d](blast2d/) | circular blast in 2-D, quadrant with symmetry lines, disc = `cylinder` along z | 2 500 | Euler | 2.5e-5 s |
| [step2d](step2d/) | Mach 2 over a forward-facing step: `inlet` with velocity and `pressureOutlet`, non-reacting air | 4 032 | Euler | 6e-4 s |
| [tet_blast3d](tet_blast3d/) | the blast of `blast3d` on a **tetrahedral** mesh | 10 368 | Euler | 2e-5 s |
| [h2_argon1d](h2_argon1d/) | argon-diluted 2H2+O2+7Ar tube at 20 kPa: `inert`, `HLL` + `vanLeer`, 1-D `shock_stop_x`; 4.7 cells per induction length | 1 000 | Euler | 6e-5 s / x = 90 mm |
| [riemann2d](riemann2d/) | four-quadrant 2-D Riemann problem: several `box` regions with `U`, four open patches, `HLLC` + `vanAlbada` | 6 400 | Euler | 5e-4 s |
| [flatplate2d](flatplate2d/) | viscous Mach 2 boundary layer: **graded mesh**, no-slip isothermal `wall`, patch `symLead` -> symmetry by its name | 2 400 | NS_Sutherland | 3.4e-4 s |
| [shock_block2d](shock_block2d/) | shock diffraction over a square block on a **triangle mesh** (-> prisms), `thickness`, `HLLCP`, post-shock `inlet` | 6 272 | Euler | 2.4e-4 s |
| [mixed_blast3d](mixed_blast3d/) | the blast of `blast3d` on a **mixed hexahedra + pyramids** mesh | 4 396 | Euler | 1.5e-5 s |
| [jet2d](jet2d/) | sonic helium jet into air: `inlet` with its own `composition`, `inlet` + `wall` on one side, `pressureOutlet`, `HLLC` | 7 200 | Euler | 1e-4 s |
| [onestep_mechanism1d](onestep_mechanism1d/) | **your own mechanism files** (`mechanism = dict(...)`): a one-step H2 reaction fitted to the ZND induction length | 400 | NS_Sutherland | 3e-5 s |
| [reflected_shock1d](reflected_shock1d/) | reflected-shock ignition of H2/O2/Ar: closed end (`slip`), post-shock `inlet`, `calc ignition` at the reflected state (1133 K, 2.87 bar) | 1 500 | Euler | 6e-4 s |
| [shock_bubble2d](shock_bubble2d/) | Mach 1.22 shock on a helium bubble: `sphere` region with `composition` in 2-D, `symAxis` named patch, post-shock `inlet` | 8 000 | Euler | 4e-4 s |
| [viscous_shocktube2d](viscous_shocktube2d/) | shock-induced boundary layer: mesh **graded towards the wall**, isothermal no-slip `wall`, symmetry axis | 3 000 | NS_Sutherland | 2e-4 s |
| [ramp2d](ramp2d/) | Mach 2 over a 15-degree ramp: **sheared quad mesh**, `slip` walls, oblique-shock theory as reference (45.3 deg, p2/p1 = 2.194) | 4 000 | Euler | 6e-4 s |
| [wedge_shock2d](wedge_shock2d/) | Mach 2.2 shock climbing a 30-degree ramp (shock reflection), same sheared mesh generator | 9 216 | Euler | 2.1e-4 s |
| [tadmor_sod1d](tadmor_sod1d/) | `shocktube_air` with the **`Tadmor`** flux (the only flux scheme no example had used); compare with `tools/shocktube_check.py` | 500 | Euler | 6e-4 s |
| [standard_chem_tube1d](standard_chem_tube1d/) | `tube1d` with **`chemistry = "standard"`** (no load-balanced chemistry libraries) | 400 | NS_Sutherland | 3e-5 s |
| [msh41_tube1d](msh41_tube1d/) | the mesh is **Gmsh MSH 4.1** ASCII (all others are 2.2); same polyMesh as the 2.2 file | 200 | Euler | 1.5e-5 s |
| [nh3_air_phi1d](nh3_air_phi1d/) | `phi` with a **fuel blend** (70 % NH3 + 30 % H2) in air, 17-species ammonia sub-mechanism, 24 cells per induction length | 400 | NS_Sutherland | 3e-5 s |
| [baffles2d](baffles2d/) | reacting channel with **baffles** (cells cut out of the mesh), half-channel, `symTop` symmetry by name | 3 880 | Euler | 5e-5 s |
| [cube_shock3d](cube_shock3d/) | Mach 2 shock on a **cube**: 3-D hex mesh with cells removed, quarter domain, `symY` / `symZ` by name, post-shock `inlet` | 4 672 | Euler | 1.2e-4 s |
| [colliding_blasts3d](colliding_blasts3d/) | **two** `sphere` regions of different strength in a closed box (`slip` walls + 2 symmetry planes) | 4 000 | Euler | 2e-5 s |
| [timestep_control1d](timestep_control1d/) | `initial_dt`, `max_dt`, `max_co`, `max_acoustic_co` written out (`tube1d` otherwise) | 400 | NS_Sutherland | 3e-5 s |
| [ch4_air_tube1d](ch4_air_tube1d/) | stoichiometric **methane**-air detonation tube, `GRI30` C/H/O sub-mechanism (14 mm induction length, 1 mm cells) | 400 | NS_Sutherland | 1.8e-4 s |
| [c2h2_air_tube1d](c2h2_air_tube1d/) | stoichiometric **acetylene**-air (1 mm induction length), 0.1 mm cells | 500 | Euler | 2e-5 s |
| [c2h2_o2_ar_tube1d](c2h2_o2_ar_tube1d/) | C2H2 + 2.5 O2 + 70 % Ar at 20 kPa (the classical stable-detonation mixture), 30 um cells | 800 | Euler | 1.1e-5 s |
| [c2h4_o2_tube1d](c2h4_o2_tube1d/) | **ethylene**-oxygen at 10 kPa, D_CJ 2264 m/s, T_CJ 3480 K (thermo to 6000 K), explicit `inert` | 500 | Euler | 3.5e-5 s |
| [ch4_o2_ar_tube1d](ch4_o2_ar_tube1d/) | CH4 + 2 O2 + 70 % Ar at 50 kPa | 800 | Euler | 3.6e-5 s |
| [c3h8_air_tube1d](c3h8_air_tube1d/) | stoichiometric **propane**-air, 34-species sub-mechanism with C3H7 / C3H8 | 600 | NS_Sutherland | 6.6e-5 s |
| [syngas_air_tube1d](syngas_air_tube1d/) | **syngas** (50 % CO + 50 % H2) in air by `phi`, 13 species / 41 reactions | 600 | Euler | 9e-6 s |
| [h2_ch4_air_tube1d](h2_ch4_air_tube1d/) | **H2/CH4 fuel blend** (50/50) in air by `phi` | 400 | NS_Sutherland | 4.3e-5 s |
| [c2h6_air_tube1d](c2h6_air_tube1d/) | stoichiometric **ethane**-air detonation tube | 600 | Euler | 6.6e-5 s |
| [ch4_ignition_tube1d](ch4_ignition_tube1d/) | methane-air autoignition in a closed box at 1500 K; delays 3.05 / 1.09 / 0.21 ms at 1400 / 1500 / 1700 K from `calc ignition` | 20 | Euler | 2.5e-3 s |
| [bursting_vessel3d](bursting_vessel3d/) | burst of a 1-litre, 100-bar air vessel: hot sphere, TNT equivalent and octant energy from **`calc blast`** | 13 824 | Euler | 1.2e-4 s |
| [h2_column1d](h2_column1d/) | hydrogen layers left by diffusion in a column (profile from **`calc mixing --emit-regions`**), ignited at the closed bottom | 400 | Euler | 3e-4 s / x = 470 mm |
| [narrow_channel2d](narrow_channel2d/) | detonation in a 2-D channel one cell wide, sized with **`calc cellsize`** (cell size, d_c, cell count); half-width driver | 22 400 | Euler | 6e-5 s / x = 90 mm |
| [pde_h2_air](pde_h2_air/) | **pulsed detonation engine** (PDE), hydrogen: chamber + converging nozzle + exhaust duct + bell, body-fitted half-section with per-wall patches | 5 675 | Euler | 4e-4 s |
| [pde_ch4_air](pde_ch4_air/) | PDE with **methane** (`GRI30`); the 50 mm chamber is far below the methane cell width | 5 675 | Euler | 4e-4 s |
| [pde_c2h4_air](pde_c2h4_air/) | PDE with **ethylene** | 5 675 | Euler | 4e-4 s |
| [pde_c2h2_air](pde_c2h2_air/) | PDE with **acetylene** | 5 675 | Euler | 4e-4 s |
| [pde_c3h8_air](pde_c3h8_air/) | PDE with **propane** (34 species) | 5 675 | Euler | 4e-4 s |
| [pde_c2h4_air_partial_fill](pde_c2h4_air_partial_fill/) | PDE with ethylene and **partial fill** (70 % mixture, air buffer at the exit) by a second region with `composition` | 5 675 | Euler | 4e-4 s |

Most use the 9-species H2/O2/N2 subset (30 reactions) of the built-in `NH3-33` mechanism. The exceptions: `shocktube_air`,
`step2d`, `riemann2d`, `flatplate2d`, `shock_block2d`, `viscous_shocktube2d`, `ramp2d`, `wedge_shock2d`, `tadmor_sod1d` and `cube_shock3d` (5-species air subset), `shocktube_heliumargon` (He, Ar and the five air
species, 7 in all), `jet2d` and `shock_bubble2d` (He and the five air species, 6), `h2_argon1d`, `reflected_shock1d` and `narrow_channel2d` (the H2/O2 subset with AR instead of N2), `bursting_vessel3d` (5-species air subset), `onestep_mechanism1d`
(7 species and one reaction from its own `mech/` files) `nh3_air_phi1d` (17 species of the ammonia chemistry), `nh3_tube1d` (all 33) and the `GRI30` examples below (the ten hydrocarbon tubes and five of the PDE examples) (`mechanism = "GRI30"`: 32 species for most, 34 for propane, 13 for syngas).
These are **demonstration** cases at deliberately small sizes; they show how to set a case up, not converged physics.
None of them has been run end to end in OpenFOAM by the author (see `KNOWN_ISSUES.md`). The CI job runs `tube1d` and
`shocktube_air` as required checks and the forty-seven newest examples (from `shocktube_heliumargon` on) as short,
non-blocking (experimental) smoke runs.

### Where to find a feature
| feature | examples |
|---|---|
| `box` region | `tube1d`, `shocktube_air`, `channel2d`, `diffraction2d`, `shocktube_heliumargon`, `nh3_tube1d`, `stratified1d`, `h2_argon1d`, `riemann2d` (three boxes with `U`), `shock_block2d`, `onestep_mechanism1d`, `reflected_shock1d`, `shock_bubble2d`, `viscous_shocktube2d`, `wedge_shock2d` |
| `sphere` region | `blast3d`, `tet_blast3d`, `mixed_blast3d`, `bursting_vessel3d` |
| `cylinder` region | `cylinder_driver3d` (axis along x), `blast2d` (axis along z: a disc) |
| region `composition` (other gases or mixtures in the same domain) | `stratified1d`, `shocktube_heliumargon`, `shock_bubble2d` (helium disc), `h2_column1d` (ten layers) |
| setup numbers from the new calculators (`calc blast`, `calc mixing`, `calc cellsize`) | `bursting_vessel3d`, `h2_column1d`, `narrow_channel2d` |
| driver that covers only part of the channel width | `narrow_channel2d` |
| boundary `inlet` with `U`, boundary `pressureOutlet` | `step2d`, `jet2d`, `flatplate2d`, `shock_block2d`, `shock_bubble2d`, `viscous_shocktube2d`, `ramp2d`, `wedge_shock2d`, `reflected_shock1d` (`inlet` only, with `outlet` or `pressureOutlet` where listed in the example) |
| boundary `symmetry` | `channel2d`, `blast3d`, `blast2d`, `tet_blast3d`, `colliding_blasts3d`, `bursting_vessel3d` |
| 2-D mesh, automatic `empty` extrusion | `channel2d`, `diffraction2d`, `blast2d`, `step2d`, `riemann2d`, `flatplate2d`, `shock_block2d` (triangles), `jet2d`, `shock_bubble2d`, `viscous_shocktube2d`, `ramp2d`, `wedge_shock2d` |
| full 33-species mechanism (no `species` line) | `nh3_tube1d` |
| `chemistry = "off"` | `bursting_vessel3d`, `shocktube_air`, `shocktube_heliumargon`, `step2d`, `riemann2d`, `flatplate2d`, `shock_block2d`, `jet2d`, `shock_bubble2d`, `viscous_shocktube2d`, `ramp2d`, `wedge_shock2d`, `tadmor_sod1d`, `cube_shock3d` |
| tetrahedral mesh / mesh in millimetres (`scale`) | `tet_blast3d` / `diffraction2d` |
| triangle 2-D mesh (prisms), `thickness` | `shock_block2d` |
| mixed cell types (hexahedra + pyramids) | `mixed_blast3d` |
| non-uniform (graded) mesh | `flatplate2d`, `viscous_shocktube2d` |
| sheared (non-rectangular) quad mesh | `ramp2d`, `wedge_shock2d` |
| closed end (`outlet="slip"`) / reflected shock | `reflected_shock1d` |
| viscous solver with no-slip isothermal `wall` | `flatplate2d`, `viscous_shocktube2d` |
| patch type taken from its name (`sym...` -> symmetry) | `flatplate2d` (`symLead`), `shock_bubble2d`, `viscous_shocktube2d` (`symAxis`), `baffles2d` (`symTop`), `cube_shock3d` (`symY`, `symZ`) |
| `inlet` with its own `composition` | `jet2d` |
| your own `mechanism` files | `onestep_mechanism1d` |
| explicit `inert` (argon) | `h2_argon1d`, `shocktube_heliumargon` |
| every `flux_scheme` / `reconstruction` shown | `Kurganov`: `tube1d`, `flatplate2d`; `HLL` + `vanLeer`: `h2_argon1d`; `HLLC`: many (`jet2d`, `riemann2d` with `vanAlbada`, `wedge_shock2d`); `HLLCP` + `vanAlbada`: `shock_block2d`. **Not recommended:** `AUSMPlus` and `AUSMPlusUp` (the solver stopped silently in CI, `KNOWN_ISSUES.md` item 19) |
| exact or analytical reference values | `shocktube_air`, `tadmor_sod1d` (`shocktube_check.py`), `shocktube_heliumargon` (`exact.py`), `step2d`, `shock_block2d`, `shock_bubble2d`, `viscous_shocktube2d`, `wedge_shock2d`, `reflected_shock1d` (shock relations), `ramp2d` (oblique-shock theory), `riemann2d` (published states, rescaled) |
| `calc ignition` / `calc cj` / `calc znd` comparisons | `ignition_tube1d`, `onestep_mechanism1d`, `reflected_shock1d`, `nh3_air_phi1d` / `stratified1d`, `h2_argon1d`, `nh3_tube1d`, `nh3_air_phi1d` / every reacting case |
| flux scheme `Tadmor` | `tadmor_sod1d` |
| `chemistry = "standard"` | `standard_chem_tube1d` |
| Gmsh format MSH 4.1 | `msh41_tube1d` |
| `phi` with a fuel mixture (non-hydrogen fuel), ammonia sub-mechanism | `nh3_air_phi1d` |
| obstacles made by cutting cells out of the mesh | `baffles2d`, `cube_shock3d` (3-D), `step2d`, `diffraction2d`, `shock_block2d` |
| several regions of the same shape | `colliding_blasts3d` (two spheres), `riemann2d` (boxes) |
| time-step controls (`initial_dt`, `max_dt`, `max_co`, `max_acoustic_co`) | `timestep_control1d` (all four), `shocktube_air` and others (`initial_dt`) |
| quarter-domain 3-D with two symmetry planes | `cube_shock3d`, `colliding_blasts3d` |
| built-in mechanism `GRI30` (GRI-Mech 3.0; methane, acetylene, ethylene, ethane, propane, syngas) | `ch4_air_tube1d`, `c2h2_air_tube1d`, `c2h2_o2_ar_tube1d`, `c2h4_o2_tube1d`, `ch4_o2_ar_tube1d`, `c3h8_air_tube1d`, `c2h6_air_tube1d`, `syngas_air_tube1d`, `h2_ch4_air_tube1d`, `ch4_ignition_tube1d` |
| argon-diluted fuel-oxygen mixtures (inert `AR`) | `c2h2_o2_ar_tube1d`, `ch4_o2_ar_tube1d`, `h2_argon1d`, `narrow_channel2d` |
| `phi` with fuel mixtures (several fuel species) | `h2_ch4_air_tube1d`, `syngas_air_tube1d`, `nh3_air_phi1d` |
| explicit `inert` species with zero mass fraction | `c2h4_o2_tube1d` |
| pulsed detonation engine geometry (chamber, converging nozzle, exhaust duct, bell) with a body-fitted sheared mesh and one patch per wall segment | `pde_h2_air`, `pde_ch4_air`, `pde_c2h4_air`, `pde_c2h2_air`, `pde_c3h8_air`, `pde_c2h4_air_partial_fill` (`pde2d` in `tools/make_example_mesh.py`, `docs/PDE.md`) |
| partial fill (a region replacing the composition by air) | `pde_c2h4_air_partial_fill` |

Meshes were written without Gmsh by `tools/make_example_mesh.py` (re-run it to regenerate them; the registry
`EXAMPLE_MESHES` in that file lists the mesh of every example). For your own
geometry, in Gmsh: make **physical groups** for every boundary patch (the group name becomes the patch name) and for the
volume (2-D: the surface), and export *Mesh > Save as... > MSH version 2 ASCII* (4.1 ASCII also works).

## Writing a new case from an example
1. Copy a folder, replace `mesh.msh`, edit `case.py`.
2. `python3 bin/nativefoam <folder> --info` checks mesh and parameters and prints the patches (their names are what
   `boundaries` refers to) without writing anything.
3. Generate, then `checkMesh` in the OpenFOAM environment before running the solver.

## Tools used with the examples
Every example README ends with a "Tools" section holding the commands and the numbers computed for that case.

| command | what it does |
|---|---|
| `nativefoam calc mixture\|equilibrium\|cj\|znd\|ignition\|budget\|cellsize CASE` | initial-state properties, flame temperature, Chapman-Jouguet speed/state, ZND reaction-zone lengths with a mesh-resolution verdict, autoignition delay, time step and size of the run, detonation cell size with tube criteria and cell count |
| `nativefoam calc blast\|bleve\|mixing ...` | no case needed: TNT equivalent and hot-sphere state, BLEVE energy and fireball, gas-release mixing profile and layered `regions` |
| `nativefoam post info\|history\|front\|probe\|profile\|integrals\|csv CASE/foam` | extrema, front position and speed (with `--cj` the ratio to D_CJ), time series at a point, line profiles, mass/species/momentum/energy totals, CSV export |
| `nativefoam gif CASE/foam FIELD -o out.gif` | animated GIF: line plot for 1-D tubes, colour map for 2-D cases, `--slice z=...` for 3-D; log scale, colormaps, fixed scale |

Details: [../docs/TOOLS.md](../docs/TOOLS.md).

