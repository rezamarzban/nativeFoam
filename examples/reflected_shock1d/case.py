# Reflected-shock ignition in a 1-D tube (0.3 m, 1500 cells of 0.2 mm): the classic shock-tube ignition experiment.
# An incident Mach 1.7 shock runs through 2 H2 + O2 + 7 Ar (10 kPa, 300 K) towards the closed right end, reflects,
# and the gas that the REFLECTED shock leaves at rest ignites near the end wall.
# Instead of a driver section the left side feeds the post-shock gas (Rankine-Hugoniot, gamma = 1.556, a1 = 350.7 m/s):
#   p2 = 33013 Pa, T2 = 483.7 K, u2 = 305.0 m/s, shock speed 596.2 m/s;
#   after reflection (gas at rest): T5 = 1133 K, p5 = 2.87e5 Pa
mesh = "mesh.msh"
scale = 1

pressure = 10000
temperature = 300
composition = dict(H2=2, O2=1, AR=7)
species = ["AR", "H", "H2", "O", "OH", "H2O", "HO2", "H2O2", "O2"]
inert = "AR"

solver_type = "Euler"
flux_scheme = "HLLC"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.01, 1, 1), p=33013, T=483.7, U=(305.0, 0, 0))]
boundaries = dict(
    inlet=dict(type="inlet", U=(305.0, 0, 0), p=33013, T=483.7),
    outlet="slip",                          # the closed end: no flow through it, the shock reflects
    walls="slip",
)

end_time = 6e-4                             # incident shock arrives at 4.9e-4 s, ignition about 5e-5 s after the reflection
write_every = 2e-5
