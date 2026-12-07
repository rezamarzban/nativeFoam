# Spherical blast in stoichiometric H2-air on a TETRAHEDRAL mesh: one octant of a 50 mm cube,
# 12^3 lattice, every hex split into six tets (10 368 cells).  Same physics as examples/blast3d.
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

regions = [dict(shape="sphere", center=(0, 0, 0), radius=0.012, p=5e6, T=2500)]
boundaries = dict(xmin="symmetry", ymin="symmetry", zmin="symmetry", outlet="outlet")

end_time = 2e-5
write_every = 1e-6
n_procs = 4
