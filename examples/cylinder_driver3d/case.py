# 3-D square tube (80 x 20 x 20 mm, 40 x 10 x 10 hex cells) with a cylindrical hot driver on the axis.
# Shows the `cylinder` region: axis from p1 to p2, radius in metres (here: axis along x at y = z = 10 mm).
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

# hot core: radius 6 mm, from the inlet wall to x = 12 mm
regions = [dict(shape="cylinder", p1=(0, 0.01, 0.01), p2=(0.012, 0.01, 0.01), radius=0.006, p=9119250, T=2000)]
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

shock_stop_x = 0.075                       # stop when the leading shock reaches x = 75 mm
end_time = 6e-5
write_every = 3e-6
n_procs = 4
