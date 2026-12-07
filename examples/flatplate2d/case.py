# Laminar Mach 2 boundary layer on a flat plate (viscous: NS_Sutherland), non-reacting air at 5 kPa, 300 K.
# 120 x 12 mm, 60 x 40 cells: x spacing 2 mm, y spacing GRADED from 0.04 mm at the wall (ratio 1.085).
# The plate starts at x = 20 mm; upstream of it the bottom boundary is a symmetry line.
mesh = "mesh.msh"
scale = 1

pressure = 5e3                             # free stream and initial state everywhere
temperature = 300
composition = dict(O2=0.21, N2=0.79)
velocity = (695, 0, 0)                     # Mach 2 (c = 347.8 m/s); the plate then starts an impulsive boundary layer
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "NS_Sutherland"              # viscous and conducting, laminar
flux_scheme = "Kurganov"
reconstruction = "vanLeer"
chemistry = "off"

boundaries = dict(
    inlet=dict(type="inlet", U=(695, 0, 0), p=5e3, T=300),
    outlet="outlet",
    top="outlet",                          # waves leave through the top: zeroGradient
    plate=dict(type="wall", T=300),        # no slip, isothermal 300 K (the recovery temperature is about 500 K)
    # `symLead` is not listed: a patch whose name starts with "sym" becomes a symmetry plane automatically
)

initial_dt = 1e-9
n_procs = 4
end_time = 3.4e-4                          # two flow-through times (0.12 m at 695 m/s = 1.7e-4 s)
write_every = 1.7e-5
