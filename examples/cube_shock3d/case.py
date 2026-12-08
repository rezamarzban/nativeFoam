# A Mach 2 shock hits a CUBE (20 mm) in a 50 x 50 mm channel: 3-D shock diffraction. Non-reacting air, Euler, HLLC.
# Quarter of the channel (x 0..120 mm, y, z 0..25 mm, 48 x 10 x 10 hexes of 2.5 mm minus the cube cells): the planes
# y = 0 and z = 0 are symmetry planes (patches symY and symZ, symmetry by their names).  The cube spans x = 60..80 mm
# and |y|, |z| < 10 mm.  Pre-shock gas 101325 Pa / 300 K at rest; the region x < 30 mm and the `inlet` carry the
# post-shock state of a Mach 2 shock (the same numbers as examples/shock_block2d, gamma = 1.3995):
#   p2/p1 = 4.4995,  T2/T1 = 1.6866,  u2 = 434.9 m/s,  shock speed = 695.7 m/s
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.03, 1, 1), p=455900, T=506.0, U=(434.9, 0, 0))]
boundaries = dict(
    inlet=dict(type="inlet", U=(434.9, 0, 0), p=455900, T=506.0),     # keeps feeding the post-shock gas
    outlet="outlet",
    walls="slip",
    cube="slip",
)

initial_dt = 1e-8
n_procs = 4
end_time = 1.2e-4                          # the shock needs (0.12 - 0.03) m / 695.7 m/s = 1.3e-4 s to reach the outlet
write_every = 6e-6
