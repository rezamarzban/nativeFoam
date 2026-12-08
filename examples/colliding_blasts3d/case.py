# Two spherical blasts of different strength in a CLOSED box: they expand, meet, and reflect from the end walls.
# Quadrant of a 60 x 30 x 30 mm box (40 x 10 x 10 hexes of 1.5 mm): ymin and zmin are symmetry planes, the other four
# faces are closed (`walls`, slip).  Both kernels sit on the x axis; each is a `sphere` region, listed separately.
# Stoichiometric H2-air at 1 atm / 300 K.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [
    dict(shape="sphere", center=(0.015, 0, 0), radius=0.005, p=5e6, T=2500),      # strong kernel, x = 15 mm
    dict(shape="sphere", center=(0.045, 0, 0), radius=0.005, p=2e6, T=2000),      # weaker kernel, x = 45 mm
]
boundaries = dict(ymin="symmetry", zmin="symmetry", walls="slip")

end_time = 2e-5
write_every = 1e-6
n_procs = 4
