# A Mach 2.2 shock in a viscous air flow along a no-slip isothermal wall (shock-induced boundary layer), NS_Sutherland.
# Half of a tube (symmetry axis at the bottom, wall at the top), 0.2 m long, 100 x 30 cells; x cells 2 mm, y cells GRADED
# from 0.05 mm at the wall (ratio 1.12) to 1.3 mm at the axis: total half height 12.1 mm.
# Quiescent air 10 kPa, 300 K for x > 10 mm; post-shock state for x < 10 mm and at the `inlet`
# (Rankine-Hugoniot, gamma = 1.3995): p2 = 54793 Pa, T2 = 556.8 K, u2 = 506.05 m/s, shock speed 765.2 m/s
mesh = "mesh.msh"
scale = 1

pressure = 1e4
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["N2", "O2", "O", "N", "NO"]

solver_type = "NS_Sutherland"
flux_scheme = "HLLC"
chemistry = "off"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.01, 1, 1), p=54793, T=556.8, U=(506.05, 0, 0))]
boundaries = dict(
    inlet=dict(type="inlet", U=(506.05, 0, 0), p=54793, T=556.8),
    outlet="outlet",
    tubewall=dict(type="wall", T=300),      # no slip, isothermal 300 K: the gas behind the shock is 557 K
)

initial_dt = 1e-9
n_procs = 4
end_time = 2e-4
write_every = 1e-5
