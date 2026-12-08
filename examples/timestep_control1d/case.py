# tube1d with the time-step controls written out: initial_dt, max_dt, max_co, max_acoustic_co.
# Defaults are initial_dt = 1e-11, max_dt = 1e-6, max_co = 0.1, max_acoustic_co = 0.1; here the Courant limits are halved
# and the step is capped, as one does to make a run robust or to resolve a fast event in time.
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(H2=1)
oxidizer = dict(O2=1, N2=3.76)
species = ["N2", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.005, 1, 1), p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

initial_dt = 1e-10                         # first step [s]
max_dt = 5e-8                              # upper limit of the step [s]
max_co = 0.05                              # flow Courant number limit
max_acoustic_co = 0.05                     # acoustic Courant number limit

end_time = 3e-5
write_every = 1e-6
