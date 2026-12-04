# tube1d: 1-D tube, hot high-pressure driver in H2-air

The smallest example and the one the CI job runs in the OpenFOAM-8 container.

| | |
|---|---|
| geometry | tube 0.1 m long, one row of 400 hex cells (`y` 10 mm, `z` 20 mm, one cell each), patches `inlet` `outlet` `walls` `frontAndBack` |
| mixture | stoichiometric H2-air (`phi = 1`), 101325 Pa, 300 K; 9-species H2/O2/N2 subset of the built-in mechanism (30 reactions) |
| driver | `box` region x < 5 mm: 9119250 Pa (90 atm), 2000 K, as in the detonationFoam tutorial |
| solver | `NS_Sutherland`, `Kurganov`, DLB chemistry |
| boundaries | `inlet = wall` (no-slip), `outlet` = zeroGradient, `walls = slip` (a 1-D tube has no wall friction); `frontAndBack` becomes `empty` automatically |
| time | `end_time = 3e-5`, `write_every = 1e-6` (30 output times) |

```bash
python3 bin/nativefoam examples/tube1d      # -> examples/tube1d/foam
```
What to expect: the driver launches a shock into the cold mixture; if it is strong enough the mixture ignites
behind it and a reaction front couples to the shock. At 250 um cells this is a coarse demonstration, not a
resolved detonation structure. Look at `p`, `T`, `maxp` and `Qdot`.

Output files, run commands, post-processing and log tips for **all** examples: [OUTPUT.md](OUTPUT.md).
