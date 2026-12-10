# GRI30: GRI-Mech 3.0 as a built-in mechanism

`mechanism = "GRI30"` selects GRI-Mech 3.0: **53 species, 325 reactions** (carbon chemistry up to C3, plus nitrogen/NOx), in
the same OpenFOAM format as the built-in `NH3-33`. It is what the hydrocarbon examples use (`ch4_air_tube1d`, `c2h2_air_tube1d`,
`c2h2_o2_ar_tube1d`, `c2h4_o2_tube1d`, `ch4_o2_ar_tube1d`, `c3h8_air_tube1d`, `c2h6_air_tube1d`, `syngas_air_tube1d`,
`h2_ch4_air_tube1d`, `ch4_ignition_tube1d`).

## Origin and conversion
* Kinetics and transport data: GRI-Mech 3.0, G. P. Smith, D. M. Golden, M. Frenklach, N. W. Moriarty, B. Eiteneer, M. Goldenberg,
  C. T. Bowman, R. K. Hanson, S. Song, W. C. Gardiner Jr., V. V. Lissianski, Z. Qin, http://combustion.berkeley.edu/gri-mech/version30/text30.html
* The file used is `gri30_highT.yaml` of Cantera (BSD-3-Clause): the same 325 reactions with the same rate constants, but the NASA-7 thermodynamic
  data extended to **6000 K** for 43 species and to 5000 K for the other 10 (including N2, AR, C3H7, C3H8 and HCCOH); the original `gri30.yaml` stops at 3500 K for all,
  below the CJ temperatures of the acetylene and ethylene mixtures. `Tlow` is 200 K (41 species) or 300 K (12 species).
* `tools/cantera_to_foam.py` (needs `pip install cantera`; nothing else does) wrote `species.foam`, `thermo.foam` and `reactions.foam`:
  rate constants in kmol-m3-s, `Ta = Ea/R`, Troe / Lindemann fall-off and third-body reactions with complete efficiency lists, 15 irreversible
  Arrhenius reactions and one irreversible third-body reaction. The command was
  `python3 tools/cantera_to_foam.py gri30_highT.yaml nativefoam/data/mechanisms/GRI30 --rename "CH2(S)=CH2S"`.
* **`CH2(S)` is called `CH2S`**: nativeFoam's dictionary parser does not accept parentheses in species names.
* **Transport** (needed by `NS_Sutherland`): Sutherland constants `As`, `Ts` of every species were fitted to the Cantera (Lennard-Jones) viscosity of the pure
  species over 300-3000 K, `mu = As sqrt(T)/(1 + Ts/T)`; the four degree-3 polynomial fits written by chemkinToFoam (`muLogCoeffs`, `muCoeffs`,
  `kappaLogCoeffs`, `kappaCoeffs`) come from the same data. The Euler solvers do not use them.

## Check against Cantera
The conversion was checked by running nativeFoam's calculators and Cantera 3.2 on the same mechanism and mixtures (the 32-species C/H/O and 13-species syngas
sub-mechanisms were built in Cantera by the same species filter; stoichiometric mixtures, 101325 Pa):

| quantity | Cantera | nativeFoam `calc` |
|---|---|---|
| equilibrium HP temperature, CH4-air from 300 K, all 53 species | 2225.58 K | 2225.88 K |
| equilibrium HP temperature, C2H2-air from 300 K, all 53 species | 2540.21 K | 2540.88 K |
| equilibrium HP temperature, C2H4 + 3 O2 from 300 K, all 53 species | 3173.40 K | 3175.24 K |
| constant-pressure ignition delay, CH4-air, 1500 K, 32 species | 1.0851e-3 s | 1.0849e-3 s |
| constant-pressure ignition delay, C2H2-air, 1200 K, 32 species | 4.339e-3 s | 4.392e-3 s |
| constant-pressure ignition delay, CO/H2-air (1:1 fuel), 1200 K, 13 species | 5.3538e-5 s | 5.3522e-5 s |

This checks thermodynamics (equilibrium), forward and reverse rates, third-body and fall-off reactions and the species filter. It does **not** check the solver:
the hydrocarbon cases have not been run in OpenFOAM yet (`KNOWN_ISSUES.md`).

## Sub-mechanisms for `species = [...]`
The full set is slow in the pure-Python calculators (one 53-species ignition delay takes about 4 minutes). The examples use sub-mechanisms without nitrogen chemistry
(N2 stays as the inert diluent, AR for the diluted mixtures):

| name | species | reactions kept |
|---|---|---|
| C/H/O | H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH C2H C2H2 C2H3 C2H4 C2H5 C2H6 HCCO CH2CO HCCOH N2 AR (32) | 186 |
| C/H/O + C3 | the 32 above + C3H7 C3H8 (34) | 200 |
| C1 only | H2 H O O2 OH H2O HO2 H2O2 C CH CH2 CH2S CH3 CH4 CO CO2 HCO CH2O CH2OH CH3O CH3OH N2 AR (23) | 126 |
| syngas | H2 H O O2 OH H2O HO2 H2O2 CO CO2 HCO N2 AR (13) | 41 |

Dropping the nitrogen chemistry removes NOx formation (irrelevant for ignition and detonation structure at these temperatures to first order, but not
negligible for emissions) and the C1-only list drops the C2 recombination routes that matter for methane at high temperature. Always check a sub-mechanism against the
full one (`calc ignition`, `calc cj`) before relying on it.

## Limits
* GRI-Mech 3.0 was optimised for natural gas (methane with small amounts of ethane and propane) at 1000-2500 K, 0.01-10 atm, phi 0.1-5; its C2 and C3 parts and
  acetylene/ethylene/oxygen mixtures are used here outside that design range.
* The calculators' CJ and ZND numbers are idealised (equilibrium CJ, one-dimensional steady ZND structure); whether a given driver starts a detonation is a
  question for the solver.
