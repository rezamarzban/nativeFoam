# Spherical blast in stoichiometric H2-air on a MIXED mesh: octant of a 40 mm cube, 16^3 lattice (2.5 mm).
# Hexahedra everywhere except around the origin: the 60 hexahedra within 12 mm of the corner are each replaced by
# six PYRAMIDS (4036 hexahedra + 360 pyramids = 4396 cells).  Same physics as `blast3d`.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "HLLC"

regions = [dict(shape="sphere", center=(0, 0, 0), radius=0.008, p=5e6, T=2500)]    # inside the pyramid core
boundaries = dict(xmin="symmetry", ymin="symmetry", zmin="symmetry", outlet="outlet")

n_procs = 4
end_time = 1.5e-5
write_every = 1e-6
