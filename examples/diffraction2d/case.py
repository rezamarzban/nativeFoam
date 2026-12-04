# Detonation diffraction: a 10 mm channel opens into a 40 x 50 mm chamber (inviscid, Euler).
# The mesh is written in MILLIMETRES, so scale = 0.001.  All other lengths below are metres.
mesh = "mesh.msh"
scale = 0.001

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "Euler"
flux_scheme = "HLLC"

# hot driver in the first 3 mm of the channel (metres)
regions = [dict(shape="box", min=(-1, -1, -1), max=(0.003, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

shock_stop_x = 0.0595
end_time = 5e-5
write_every = 2e-6
n_procs = 8
