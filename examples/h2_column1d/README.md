# h2_column1d: ignition of a hydrogen layer left by diffusion in a column

Hydrogen released in a closed-bottom column mixes with air from the open top and leaves a **stratified, partly flammable layer**. The
layer composition is not guessed: it is the exact diffusion solution printed by `nativefoam calc mixing --emit-regions`, pasted into `case.py`.
The example for **mixing -> regions -> ignition**, the same chain as `stratified1d` but with a physically computed profile.

| | |
|---|---|
| geometry | tube 0.5 m (axis x = height z, bottom closed at x = 0), **400 hex cells of 1.25 mm**, cross-section 10 mm square |
| mixture | 10 layers of 50 mm, each a `box` region with its own `composition` (H2, O2, N2): 27.1 vol% H2 at the bottom to 3.1 vol% in the top layer; background air |
| driver | `box` x < 5 mm (**4 cells**): 9.119 MPa, 2000 K, applied last |
| solver | `Euler`, `Kurganov`, DLB chemistry, 9-species H2 subset; `shock_stop_x = 0.47` |
| time | `end_time = 3e-4`, `write_every = 1.5e-5` (20 outputs) |

```bash
python3 bin/nativefoam calc mixing --length 0.5 --diffusivity 6.1e-5 --d-rho 1.1 --x0 0.30 --times 0,300,1200 --lel 4 --uel 75 --emit-regions 600 --gas H2
python3 bin/nativefoam examples/h2_column1d
cd examples/h2_column1d/foam && detonationFoam_V2.0 | tee log.solver
```
**The mixing numbers** (`calc mixing`, H2 diffusivity 6.1e-5 m2/s, density difference 1.1 kg/m3, 30 vol% initially): Gr = 4.7e9, Sc = 0.256, Sh = 110, convective time
L/h_m = 37 s against a diffusion time L^2/D = 4100 s. The diffusion profile (bottom closed, top open) is 29.6 vol% at the bottom after 300 s and 20.9 vol% after 1200 s;
the flammable span between LEL 4 and UEL 75 vol% shrinks from the whole 0.5 m to 0.40 m after 1200 s. The profile of the case is the one at **600 s**.
The 0.59 (Gr Sc)^(1/4) convective correlation is an order-of-magnitude estimate for a buoyant gas; the case uses only the diffusion profile.
Real H2 releases in a closed bottom mix by convection long before diffusion matters; this is an illustration of the tool chain, not a release scenario.

**What to expect.** The bottom layer (27 vol% H2, near stoichiometric: 29.6 vol%) has D_CJ of about 1924 m/s, p_CJ 15.2 atm, T_CJ 2886 K (`calc cj` for that composition); the front
crosses 0.47 m in about 2.5e-4 s if it stays a detonation; higher layers are leaner and slower, and the top layer (3 vol%) is below the LEL, so the front should weaken
and be unable to propagate there. The 1.25 mm cells are about 6 induction lengths of the stoichiometric mixture (0.2 mm): **coarse**; look at the layer in which the front
speed (`post front`) drops, not at the exact numbers.
`calc budget`: dt ~ 1.45e-7 s (the driver region sets it), about 2000 steps, 8e5 cell-updates.
```bash
python3 bin/nativefoam post front examples/h2_column1d/foam --cj
python3 bin/nativefoam gif examples/h2_column1d/foam H2 -o h2.gif --range 0,1
python3 bin/nativefoam gif examples/h2_column1d/foam T -o T.gif
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
