# onestep_mechanism1d: your own mechanism files

How to feed nativeFoam a **mechanism of your own**: `mechanism = dict(species=..., reactions=..., thermo=...)` points at three
OpenFOAM-format files (here in `mech/`), instead of the built-in `NH3-33`. The mechanism is a **one-step global reaction**
`2 H2 + O2 = 2 H2O`; the case is the `tube1d` set-up (stoichiometric H2-air, hot driver) so the two can be compared.

| | |
|---|---|
| files | `mech/species.foam` (7 species), `mech/reactions.foam` (1 reaction), `mech/thermo.foam` (NASA-7 blocks copied from NH3-33) |
| species | `N2 H H2 O OH H2O O2`; **H, O, OH are present only for the equilibrium and CJ calculators** and the product state: no reaction produces them |
| reaction | `irreversibleArrhenius`, `A = 1.05e11`, `beta = 0`, `Ta = 12000 K` (second order in H2, first in O2, as written) |
| everything else | as `tube1d` (400 cells, 90 atm / 2000 K driver, `NS_Sutherland`, `Kurganov`) |

```bash
python3 bin/nativefoam examples/onestep_mechanism1d --info      # "mechanism user: 7 species, 1 reactions"
python3 bin/nativefoam examples/onestep_mechanism1d
cd examples/onestep_mechanism1d/foam && detonationFoam_V2.0 | tee log.solver
```
The three files are copied unchanged into `constant/foam/`. Format rules: `species.foam` is `species N ( names ) ;`;
`reactions.foam` holds one `reactions { ... }` block with reaction sub-dictionaries (`type`, `reaction`, `A`, `beta`, `Ta`); every species
needs a block in `thermo.foam` with `specie`, `thermodynamics` (NASA-7: `lowCpCoeffs`, `highCpCoeffs`), `transport` (the Sutherland
`As`, `Ts` of `NS_Sutherland`) and `elements` (used to find the stoichiometry). The calculators accept
`reversible`/`irreversible` Arrhenius, third-body and fall-off reactions.

**How the constants were chosen.** `A` and `Ta` were fitted so that the **ZND induction length** at the Chapman-Jouguet speed matches that of the
full mechanism (`tube1d`); not the 1-atm ignition delay:

| quantity (stoichiometric H2-air, 1 atm, 300 K) | `tube1d` (9 species, 30 reactions) | this one-step |
|---|---|---|
| D_CJ, p_CJ, T_CJ (equilibrium, same thermo) | 1977.6 m/s, 15.6 atm, 2967 K | the same |
| induction length at D_CJ | 0.208 mm (0.55 us) | 0.223 mm (0.56 us) |
| half-reaction length (xi = 0.5) | 0.235 mm | 0.865 mm |
| xi = 0.9 length | 0.85 mm | 5.5 mm |
| ignition delay, 1000 K / 1200 K / 1500 K, 1 atm | 0.26 / 0.051 / 0.014 ms | 9.1 / 2.9 / 0.81 ms |

The one-step rule reproduces the induction zone behind the shock but is **50 to 60 times too slow at 1 atm**, and its heat release is spread over
a zone about 4 times longer. Chain-branching chemistry cannot be mimicked by one Arrhenius step over a wide pressure range; the table is
the reason to calibrate a global step to the condition you simulate.

**What to expect, and what not.** The reaction converts everything to H2O with no dissociation: `calc ignition` ends at 2985 to 3458 K,
far above the equilibrium flame temperature (2389 K, `calc equilibrium`). Temperatures behind a detonation front in the solver will therefore be too high
and the front faster than D_CJ. This is the usual price of a one-step model. The 400 cells of 0.25 mm give 0.9 cells per induction
length (`calc znd`; 20 cells need h <= 11 um): demonstration quality, as in the other 1-D examples.

## Tools
```bash
python3 bin/nativefoam calc znd      examples/onestep_mechanism1d
python3 bin/nativefoam calc ignition examples/onestep_mechanism1d --T 1000,1200,1500 --tmax 0.05
python3 bin/nativefoam calc budget   examples/onestep_mechanism1d     # dt ~ 1.3e-8 s, about 2400 steps
python3 bin/nativefoam post front examples/onestep_mechanism1d/foam --cj
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`). The OpenFOAM reaction string `"2H2 + O2 = 2H2O"` (stoichiometric number in front of the
species name, no space) is the form OpenFOAM reaction files use; the generated case only copies it.
