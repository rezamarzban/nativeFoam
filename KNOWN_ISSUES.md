# Known issues and limits

1. **Not yet run end to end by the author.** The unit tests compare the generated dictionaries with the shipped
   detonationFoam tutorial and check the mesh; the container smoke test in `tests.yml` (checkMesh + a few solver
   steps) is what confirms that OpenFOAM-8 accepts a generated case. Treat the first CI result as the real test.
2. **Boundary conditions.** The only shipped tutorial is 1-D with zeroGradient walls. `wall` writes the usual no-slip
   `U` (fixedValue 0, adiabatic T); `slip` and `outlet` (= zeroGradient) reproduce the tutorial's behaviour.
   Whether detonationFoam's density-based fluxes behave well with `inlet`/`pressureOutlet` on every case is the
   user's call; cyclic patches are not generated.
3. **`chemistry = "standard"`** (no load balancing) writes `chemistryType { solver ode; }` from memory of OpenFOAM-8;
   the DLB variant is copied from the tutorial. Use `DLB` unless `standard` has been checked.
4. **Sub-mechanisms.** `species=[...]` only filters the shipped reactions. A 9-species H2/O2/N2 subset of the
   NH3 mechanism is a sub-mechanism, not a validated H2 mechanism; check ignition delay / flame speed for the intended use.
   Custom `reactions/thermo/species` files can be given for a different mechanism. `tools/cantera_to_foam.py` converts a Cantera YAML mechanism (that is how
   `GRI30` was made); a CHEMKIN converter does not exist.
5. **Only the built-in `NH3-33` and `GRI30` mechanisms are shipped**, and `NS_mixtureAverage` (needs `binaryDiff`, species mu/lambda
   files) is not generated. `momentumTransport` is always `laminar`; no dynamic mesh, no ROUNDSchemes options.
6. `SW_position_limit` / "Leading shock location": detonationFoam stops when cells with `p > 101425 Pa` (fixed
   threshold) reach this x; its own default is 1.0 m. nativeFoam writes 1e30 unless `shock_stop_x` is given, and
   refuses `shock_stop_x` when the ambient pressure is above 101425 Pa (the solver would stop at step 1). If the
   pressures in the case never exceed 101425 Pa the logged "Leading shock location" stays 0 (as in `shocktube_air`);
   measure shock positions from the field files instead.
7. `initialChemicalTimeStep 1`, ODE tolerances, `Prt/Sct` are copied from the tutorial and not exposed.
8. Mesh: ASCII Gmsh only; no Fluent/other formats; hex/tet/prism/pyramid cells.
9. **The examples are demonstrations.** They are small on purpose, use coarse meshes, and none has been run in
   OpenFOAM yet except through the CI job (`tube1d` and `shocktube_air` as required checks, the forty-seven newest examples as
   short non-blocking smoke runs; their first CI results are the real test). `chemistry = "off"` (used by `shocktube_air`,
   `shocktube_heliumargon`, `step2d`, `riemann2d`, `flatplate2d`, `shock_block2d`, `jet2d`, `shock_bubble2d`, `viscous_shocktube2d`, `ramp2d`, `wedge_shock2d`, `tadmor_sod1d` and `cube_shock3d`) drops the DLB libraries from `controlDict`; that combination is untested. The
   file listing in `examples/tube1d/OUTPUT.md` comes from reading the solver source, not from a run. The reference numbers
   in the READMEs come from `nativefoam calc` or from the exact solutions named there, not from solver output.
10. The meshes in `examples/` are written by `tools/make_example_mesh.py`, not by Gmsh; a test checks that the
    committed files equal the generator's output. The tetrahedral mesh of `tet_blast3d` is a Kuhn split of a hex lattice,
    so its cells are poorer than a real Gmsh tet mesh (higher non-orthogonality).
11. **Tools (`calc`, `post`, `gif`) limits.** The calculators support the reaction types of the shipped mechanism
    (Arrhenius, third-body, Lindemann/Troe; other OpenFOAM types give an error). Equilibrium needs T >= 400 K.
    ZND uses a first/second-order linearly implicit scheme; very stiff mechanisms (full 33 species) are slower. Results were
    checked for internal consistency and against literature ranges for H2-air, not against Cantera/CEA.
    `post`/`gif` read ASCII results of serial (or reconstructed) runs only; the GIF rasteriser is pure Python (slow above ~1e5
    cells) and slices are axis-aligned. The front detector is a threshold on `p`, see docs/TOOLS.md.
12. **Sub-mechanisms need a reaction.** `species=[...]` is rejected when no reaction of the mechanism involves only the
    chosen species (e.g. `["AR", "HE"]`). `shocktube_heliumargon` therefore keeps the five air species as inactive
    bystanders.
13. **`calc budget` ignores inflow velocity.** Its signal speed is the sound speed, the region states and the CJ speed;
    an `inlet` velocity (see `step2d`) or an initial `velocity` is not added, so the estimated dt is too large and the
    step count too small for such cases (`step2d`: estimate 830 steps, with |U| + c about 2.5e3).
14. `tools/shocktube_check.py` assumes one gas (one gas constant) on both sides; for two gases use
    `examples/shocktube_heliumargon/exact.py`.
15. **`calc equilibrium` / `calc cj` need radicals in the species list.** With a user mechanism that has only `N2, H2, O2, H2O`
    the element-potential iteration does not converge ("equilibrium did not converge for any starting temperature"), for
    stoichiometric and lean mixtures alike. `examples/onestep_mechanism1d` therefore lists `H, O, OH` as well; they take part in
    no reaction (so the solver never produces them) and exist only so that the calculators see dissociation. Its
    one-step reaction has no dissociation: the solver's burnt gas is hotter than the equilibrium state (`calc ignition`
    ends at about 3000 K against 2389 K), and the constants were fitted to the ZND induction length, not to 1-atm ignition delays (the
    1-atm delay is 50 to 60 times too long).
16. **Mixed and triangle meshes are demonstrations of the converter, not of good cells.** `mixed_blast3d` (360 pyramids, apex at
    the hexahedron centre) and `shock_block2d` (every square cut along the same diagonal) are generated by
    `tools/make_example_mesh.py`; expect higher non-orthogonality and skewness in `checkMesh` than for the hexahedral or
    quadrilateral cases, and a slight directional bias in the solution. The first CI results are the real test of how
    OpenFOAM-8 and detonationFoam treat these cells.
17. **`flatplate2d` is the most expensive example per cell** (aspect ratio 50 at the wall, dt ~ 4e-9 s, about 9e4 steps for the full
    time, see item 13 for why `calc budget` shows 3e4). `riemann2d` is the 2-D Riemann configuration 3 of Lax and Liu rescaled to
    SI with the solver's real gas (gamma ~ 1.32 at 1200 K, not 1.4): the wave pattern, not the published numbers, is to be compared.
    `jet2d` and `flatplate2d` combine `inlet` with `pressureOutlet` / `outlet` and, for the jet, a different gas at the inlet
    (item 2 applies: the first run decides whether the density-based fluxes accept them).
18. `post probe` / `post profile` find the nearest cell centre by a ring search on a grid over the live directions; a query point
    that lies far from every centre in a *collapsed* direction (e.g. y = 0.5 mm in a 1-D tube whose centres are at y = 5 mm)
    makes it slow (seconds for 1000 cells). Give points on the cell centres' line (see the `post` commands in the example
    READMEs).
19. **`AUSMPlus` and `AUSMPlusUp` stop `detonationFoam_V2.0` silently.** In the CI smoke runs of `jet2d` (AUSMPlus) and `riemann2d`
    (AUSMPlusUp) the solver log ends right after "Selecting fluxScheme: ..." (no error message, no time loop), while `checkMesh` was
    fine and the other 18 examples, using `Kurganov`, `HLL`, `HLLC` or `HLLCP`, passed. The cause is not known (the solver source is not
    part of this repository); an AUSM scheme may need extra entries that nativeFoam does not write. Both examples now use `HLLC`, and
    nativeFoam prints a `warning` line when an AUSM scheme is selected. `Tadmor` had not been run by any example until `tadmor_sod1d`; if that run stops the same way, treat it like the AUSM schemes.
20. **`chemistry = "standard"` is now exercised by `examples/standard_chem_tube1d`** (item 3). The generated case differs from `tube1d` in exactly two files:
    `chemistryProperties` (no `refmapping`, `loadbalancing`, `loadBalanced`) and `controlDict` (no `libs` entry). The first run decides whether
    OpenFOAM-8 accepts the written `chemistryType { solver ode; }`; `DLB` stays the tested choice until then.
21. **MSH 4.1 is verified for the single-entity layout only.** `examples/msh41_tube1d` and the unit test use the 4.1 files written by `tests/meshgen.py`
    (one entity per physical group); they convert to exactly the same polyMesh as the 2.2 files. A file written by Gmsh itself (one entity per
    curve / surface / volume of the geometry) is handled by the same reader but is not among the checked files.
22. **`nh3_air_phi1d` uses a hand-picked 17-species / 95-reaction subset** of the ammonia chemistry (item 4): it is a sub-mechanism, not a validated
    ammonia mechanism. `calc equilibrium` and `calc cj` converge for it (item 15 is not triggered because radicals are in the list). NH3-air at
    1 atm and 300 K is hard to detonate in practice, so the CJ/ZND numbers in its README are idealised values.
23. **`GRI30` was checked against Cantera, not against the solver.** Equilibrium temperature and ignition delays of the converted mechanism agree with Cantera
    (within 2 K in equilibrium temperature, 1.2 % in ignition delay; `docs/GRI30.md`), but no hydrocarbon example has been run in OpenFOAM: the format (reaction types, 53-species efficiency lists, the transport fits
    for `NS_Sutherland`, thermo to 6000 K, the species name `CH2S`) is the one of `NH3-33`, so the first CI run decides.
24. **Inert species of zero mass fraction.** `c2h4_o2_tube1d` has no N2/AR/HE in the mixture and sets `inert = "N2"` with mass fraction 0; untested in the solver.
25. **The GRI-Mech 3.0 sub-mechanisms are not validated for the examples' conditions.** The mechanism was optimised for natural gas; acetylene/ethylene/propane and
    the oxygen mixtures lie outside that range, and the nitrogen chemistry is dropped (`docs/GRI30.md`).
26. **Detonation formation is not shown.** The drivers of the hydrocarbon examples (20 cells at 90 atm / 2000 K) are the ones of the hydrogen examples; for methane-air, with a
    14 mm induction length, they may produce a decaying shock-flame complex instead of a detonation. The CJ/ZND numbers in the READMEs are idealised values.
27. **Slow calculators with many species.** `calc ignition` with the 53-species set takes about 4 minutes per temperature (pure Python); use `species=[...]`.
28. **The Gavrikov cell size is an estimate, with the mechanism's weaknesses.** `calc cellsize` follows the published correlation but takes the induction times from the ZND
   structure and the CJ state from `calc cj`; it follows measured cells of H2-, CH4- and C3H8-air, and is a factor 2-5 off for the acetylene and ethylene mixtures of `GRI30`
   (table in `docs/TOOLS.md`). It adds the ZND of an overdriven wave (2-3 minutes with 32 species); `--no-gavrikov` skips it.
29. **Flammability limits are handbook values with linear corrections.** `calc flammability` knows nine fuels; the temperature rule is linear (moderate changes), the UEL pressure
   rule is a hydrocarbon correlation, and mixtures with an oxidiser other than air are only flagged, not computed.
30. **The PDE examples are planar, filled-engine, head-pressure studies.** `pde_*` model a planar half-section (not an axisymmetric engine), with the whole engine pre-filled and an
    ignition slab, no inlet valve, no purge and no refill, and a zeroGradient exit plane instead of the ambient plume. Their 1 mm cells do not resolve the reaction zone of the
    sensitive fuels (hydrogen: 0.2 cells per induction length along the flow), and the 50 mm chamber is smaller than one cell width of ethylene and methane in air, so no
    self-sustained detonation is expected for those two (`docs/PDE.md`). The head-wall pressure impulse is a comparison number, not the engine's thrust.
31. **The propulsion calculators are first-order design estimates.** `calc nozzle` is a one-dimensional steady expansion (isentropic, no friction, no heat loss, no boundary layer, no
    divergence beyond lambda = (1 + cos a)/2, no two-phase flow); the equilibrium mode re-solves the composition at every step but not the kinetics of recombination, so reality lies between
    `--expansion frozen` and `equilibrium`. Below 400 K the equilibrium solver is not used (composition frozen from the 400 K state), and the thermodynamic data end at 200 K, which limits very large area ratios in vacuum.
    The chamber is adiabatic equilibrium at the given pressure: injector, combustion efficiency and heat loss are not modelled. `--optimum` and the angle table do not know the mass of the nozzle: the "optimum" angle
    needs a length or efficiency limit as input. None of this has been compared with an engine test or with NASA CEA beyond the order of magnitude (H2/O2: c* 2363 m/s, Isp vacuum 466 s at A_e/A* = 40).
32. **`post thrust` uses the pressure of the cell next to each wall face** (first order) and only the listed wall patches, so it sees the pressure force of a closed pulse but not the momentum
    of a steady jet leaving through an open plane; planar half-section meshes need `--scale`.
33. **`calc pde --model` is the published ideal model, not a prediction of a real engine.** It assumes a completely filled tube, direct initiation of an ideal CJ detonation, no friction or heat loss and an expansion wave
    reflected at the open end; the authors report about +-15 % agreement with single-cycle experiments and lower impulse when DDT is needed or the tube is near the detonation limit. beta = 0.53 is an
    empirical constant (0.53 to 0.66). The thrust against length uses a simple cycle time (detonation plus exhaust of about 10 L/U_CJ, fill L/u_fill, a fixed dead time) whose terms the user supplies;
    the model itself has no optimum diameter or length. The reflected-shock warning uses the shock adiabat of air with gamma 1.4: it matches the paper for H2-air (phi 2.2) but flags H2/O2 from phi about 0.55 instead of 0.8.
    The equilibrium isentrope needs the equilibrium solver (T >= 400 K); a nozzle, a partly filled tube and multi-tube engines are outside the model.
34. **`calc pde --optimize` optimises only what the model contains.** The search trades size, area and cycle time using the user's fill velocity, dead time and exhaust factor; the unconstrained smallest tube for a target thrust is
    a short, wide tube (L/D < 1), outside the geometry the single-cycle model was fitted to, so `--min-ld` (and `--d-range`, `--l-range`) must come from the application. Weight, valves, purge, heat load and the dependence of the dead time on size are not modelled.
    The result is a starting design for CFD cases (`post thrust`) and for tests, not an optimum of a real engine.
