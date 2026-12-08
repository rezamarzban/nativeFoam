# Shock/flame channel with BAFFLES (obstacles) on the floor: half of a 100 x 20 mm channel, 200 x 20 cells of 0.5 mm.
# Three baffles, 2 mm thick, 5 mm high (50 % blockage of the full channel), at x = 30, 50 and 70 mm.
# The top line (patch `symTop`) is a symmetry line, so the picture mirrors into the full channel.
# Stoichiometric H2-air, a hot driver at the closed left end starts the shock.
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

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.004, 1, 1), p=5e6, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")      # symTop -> symmetry by its name

end_time = 5e-5
write_every = 2.5e-6
n_procs = 4
