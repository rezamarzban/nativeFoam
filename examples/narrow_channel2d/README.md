# narrow_channel2d: a detonation in a channel about one cell wide

The planning question `calc cellsize` is made for: **how wide must the channel be?** For this mixture the tool gives a cell size of the order
of 14 mm; the channel is 14 mm wide, so the detonation is near (probably below) the propagation limit and may fail, gallop or run unsteadily. It is
the example for **sizing a 2-D detonation channel with the calculator** and for a **driver that fills only half the channel width**.

| | |
|---|---|
| geometry | channel 100 x 14 mm, 400 x 56 = **22 400 cells of 0.25 mm**; `inlet` (56 faces), `outlet` (56), `walls` (800, `slip`) |
| mixture | `2 H2 + O2 + 7 Ar`, 20 kPa, 300 K, 9-species subset with AR (as `h2_argon1d`) |
| driver | `box` x < 5 mm **and y < 7 mm**: 560 cells, 400 kPa, 1500 K (only the lower half of the channel width) |
| solver | `Euler`, `HLLC`, `vanLeer`, DLB chemistry, `shock_stop_x = 0.09` |
| time | `end_time = 6e-5`, `write_every = 2e-6` (30 outputs), `n_procs = 4` |

```bash
python3 bin/nativefoam calc cellsize examples/narrow_channel2d --diameter 0.014 --length 0.1
python3 bin/nativefoam examples/narrow_channel2d
cd examples/narrow_channel2d/foam && decomposePar && mpirun -np 4 detonationFoam_V2.0 -parallel | tee log.solver
```
**What `calc cellsize` reports** (ZND at D_CJ = 1648.0 m/s):

| quantity | value |
|---|---|
| induction length / half-reaction length | 0.471 mm / 1.77 mm |
| lambda = A x induction length (A = 10 / 29 / 50) | 4.7 / **13.7** / 23.6 mm |
| d_c ~ 13 lambda, single-head spin d ~ lambda / pi, DDT size 7 lambda | 178 mm, 4.4 mm, 95.7 mm |
| this mesh | 1.89 cells per induction length (very coarse), 54.7 cells per lambda |
| 20 cells per induction length | h <= 23.6 um: 2.5e6 cells in this 14 x 100 mm channel |
| width / lambda | 1.0, "below d_c: the detonation may fail" |

d_c is the critical diameter of a **round** tube; a 2-D slot has its own limit, so the verdict is a warning rather than a prediction. What the run can show is whether the front speed
(`post front --cj`) stays near D_CJ, drops, or oscillates, and whether transverse waves appear in the pressure/temperature maps. With 1.9 cells per induction length the
front is numerically thick; judge the **trend**, and compare with a wider channel (change `ny` and `ly` in `tools/make_example_mesh.py`, keep the cell size).
`calc budget`: dt ~ 1.5e-8 s (the CJ speed sets it), about 4000 steps, 8.9e7 cell-updates.
```bash
python3 bin/nativefoam post front examples/narrow_channel2d/foam --cj
python3 bin/nativefoam gif examples/narrow_channel2d/foam T -o T.gif
python3 bin/nativefoam gif examples/narrow_channel2d/foam p -o p.gif --no-zero
```
Not yet run in OpenFOAM (see `KNOWN_ISSUES.md`).
