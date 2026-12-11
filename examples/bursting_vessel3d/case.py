# Burst of a 1-litre vessel holding air at 100 bar / 300 K: octant of a 144 mm cube, 24^3 cells of 6 mm, Euler, no chemistry.
# Initial state from `nativefoam calc blast --vessel-p 1e7 --vessel-v 1e-3 --symmetry 8`:
#   Brode energy (p1 - p0) V / (gamma - 1) = 24.75 kJ (TNT equivalent 5.4 g), vessel radius 62.035 mm.
# The vessel gas itself is the hot sphere (p = 10 MPa, T = 300 K); the three planes through the origin are symmetry planes.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

regions = [dict(shape="sphere", center=(0, 0, 0), radius=0.062035, p=1e7, T=300)]
boundaries = dict(xmin="symmetry", ymin="symmetry", zmin="symmetry", outlet="outlet")

initial_dt = 1e-9
n_procs = 4
end_time = 1.2e-4
write_every = 6e-6
