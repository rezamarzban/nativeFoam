# A Mach 2 shock hits a square block (20 x 20 mm) in a 200 x 100 mm channel: TRIANGLE mesh.
# The mesh has 6272 triangles (2.5 mm squares cut in half); the 2-D mesh is extruded to one layer of
# triangular PRISMS (thickness 2.5 mm = the smallest edge, set with `thickness`), front/back = `empty`.
# Non-reacting air, Euler, HLLCP fluxes.  The pre-shock gas is at 101325 Pa / 300 K at rest; the region x < 30 mm
# and the `inlet` carry the post-shock state of a Mach 2 shock (Rankine-Hugoniot, gamma = 1.3995):
#   p2/p1 = 4.4995,  T2/T1 = 1.6866,  u2 = 434.9 m/s,  shock speed = 695.7 m/s
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "HLLCP"
reconstruction = "vanAlbada"
chemistry = "off"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.03, 1, 1), p=455900, T=506.0, U=(434.9, 0, 0))]
boundaries = dict(
    inlet=dict(type="inlet", U=(434.9, 0, 0), p=455900, T=506.0),     # keeps feeding the post-shock gas
    outlet="outlet",
    walls="slip",
    block="slip",
)
thickness = 0.0025

initial_dt = 1e-8
n_procs = 4
end_time = 2.4e-4                          # the shock needs 0.16 m / 695.7 m/s = 2.3e-4 s to reach x = 190 mm
write_every = 1.2e-5
