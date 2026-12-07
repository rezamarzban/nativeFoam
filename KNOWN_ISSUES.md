# Known issues and limits

1. **Not yet run end to end by the author.** The unit tests compare the generated dictionaries with the shipped
   detonationFoam tutorial and check the mesh; the container smoke test in `tests.yml` (checkMesh + a few solver
   steps) is what confirms that OpenFOAM-8 accepts a generated case. Treat the first CI result as the real test.
2. **Boundary conditions.** The only shipped tutorial is 1-D with zeroGradient walls. `wall` writes the usual no-slip
   `U` (fixedValue 0, adiabatic T); `slip` and `outlet` (= zeroGradient) reproduce the tutorial's behaviour.
   Whether detonationFoam's density-based fluxes behave well with `inlet`/`pressureOutlet` on every case is the
   user's call; cyclic patches are not generated.
3. **`chemistry = "standard"`** (no load balancing) writes `chemistryType { solver ode; }` from memory of OpenFOAM-8;
   the DLB variant is copied from the tutorial. Use `DLB` unless you have checked `standard`.
4. **Sub-mechanisms.** `species=[...]` only filters the shipped reactions. A 9-species H2/O2/N2 subset of the
   NH3 mechanism is a sub-mechanism, not a validated H2 mechanism; check ignition delay / flame speed for your use.
   Give your own `reactions/thermo/species` files for a different mechanism (a CHEMKIN converter is planned).
5. **Only the built-in `NH3-33` mechanism is shipped**, and `NS_mixtureAverage` (needs `binaryDiff`, species mu/lambda
   files) is not generated. `momentumTransport` is always `laminar`; no dynamic mesh, no ROUNDSchemes options.
6. `SW_position_limit` / "Leading shock location": detonationFoam stops when cells with `p > 101425 Pa` (fixed
   threshold) reach this x; its own default is 1.0 m. nativeFoam writes 1e30 unless `shock_stop_x` is given, and
   refuses `shock_stop_x` when the ambient pressure is above 101425 Pa (the solver would stop at step 1). If the
   pressures in your case never exceed 101425 Pa the logged "Leading shock location" stays 0 (as in `shocktube_air`);
   measure shock positions from the field files instead.
7. `initialChemicalTimeStep 1`, ODE tolerances, `Prt/Sct` are copied from the tutorial and not exposed.
8. Mesh: ASCII Gmsh only; no Fluent/other formats; hex/tet/prism/pyramid cells.
9. **The examples are demonstrations.** They are small on purpose, use coarse meshes, and none has been run in
   OpenFOAM yet except through the CI job (`tube1d` and `shocktube_air` as required checks, the eight newest examples as
   short non-blocking smoke runs; their first CI results are the real test). `chemistry = "off"` (used by `shocktube_air`,
   `shocktube_heliumargon` and `step2d`) drops the DLB libraries from `controlDict`; that combination is untested. The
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
