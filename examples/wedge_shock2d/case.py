# A Mach 2.2 shock climbing a 30-degree ramp: shock reflection (expected: a Mach reflection with a Mach stem).
# Non-reacting air, Euler, HLLC.  Channel 180 x 120 mm, 144 x 64 cells, ramp from x = 50 mm (sheared quad lattice, the
# cell height shrinks from 1.9 mm to 0.7 mm along the ramp).  Quiescent air 101325 Pa / 300 K for x > 30 mm; post-shock
# state for x < 30 mm and at the `inlet` (Rankine-Hugoniot, gamma = 1.3995):
#   p2/p1 = 5.4793 (555 200 Pa), T2/T1 = 1.8559 (556.8 K), u2 = 506.05 m/s, shock speed 765.2 m/s
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "HLLC"
reconstruction = "vanAlbada"
chemistry = "off"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.03, 1, 1), p=555200, T=556.8, U=(506.05, 0, 0))]
boundaries = dict(
    inlet=dict(type="inlet", U=(506.05, 0, 0), p=555200, T=556.8),
    outlet="outlet",
    top="slip",
    floor="slip",
    ramp="slip",
)

initial_dt = 1e-9
n_procs = 4
end_time = 2.1e-4                           # the shock reaches the corner (x = 50 mm) after 2.6e-5 s and x = 180 mm after 2.0e-4 s
write_every = 1.05e-5
