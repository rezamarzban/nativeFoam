# Mach 2 flow over a 15-degree compression ramp: a steady oblique shock.  Non-reacting air, Euler, HLLC.
# Channel 200 x 80 mm, 100 x 40 cells; the floor turns up at x = 50 mm and the quad lattice follows it (sheared cells).
# Free stream 101325 Pa, 300 K, 695.7 m/s (Mach 2.00).  Oblique-shock theory (gamma = 1.3995):
#   shock angle 45.3 deg, p2/p1 = 2.194 (222 300 Pa), T2/T1 = 1.269 (380.7 K), flow turned by 15 deg
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
velocity = (695.7, 0, 0)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

boundaries = dict(
    inlet=dict(type="inlet", U=(695.7, 0, 0), p=101325, T=300),
    outlet="outlet",
    top="outlet",                           # the oblique shock leaves through the top at x = 129 mm
    floor="slip",
    ramp="slip",
)

initial_dt = 1e-9
n_procs = 4
end_time = 6e-4                             # two flow-through times (0.2 m / 695.7 m/s = 2.9e-4 s)
write_every = 3e-5
