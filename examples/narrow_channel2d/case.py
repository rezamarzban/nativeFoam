# 2-D channel only about ONE detonation cell wide, near the propagation limit: argon-diluted H2/O2 (2 H2 + O2 + 7 Ar, 20 kPa, 300 K),
# 100 x 14 mm, 400 x 56 cells of 0.25 mm.  `nativefoam calc cellsize examples/narrow_channel2d --diameter 0.014 --length 0.1` gives
# an induction length of 0.47 mm and lambda ~ 29 x 0.47 = 13.7 mm (order of magnitude), so width / lambda = 1.0, far below the
# d_c ~ 13 lambda (178 mm) of a round tube (the 2-D slot limit is not the same number, but the tool's warning is the point:
# the detonation may fail or propagate unsteadily).  The hot driver fills only the LOWER half (y < 7 mm), which breaks the symmetry.
mesh = "mesh.msh"
scale = 1

pressure = 20000
temperature = 300
composition = dict(H2=2, O2=1, AR=7)
species = ["AR", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]
inert = "AR"

solver_type = "Euler"
flux_scheme = "HLLC"
reconstruction = "vanLeer"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 0.007, 1), p=4e5, T=1500)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

shock_stop_x = 0.09
n_procs = 4
end_time = 6e-5
write_every = 2e-6
