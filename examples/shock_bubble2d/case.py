# Mach 1.22 shock hitting a helium bubble in air (shock-bubble interaction), non-reacting, Euler.
# Half domain 200 x 40 mm (symmetry axis y = 0), 200 x 40 cells of 1 mm; the bubble is a `sphere` region: in a
# one-cell-thick 2-D mesh it is a disc (radius 20 mm, centre x = 80 mm).
# Post-shock air for x < 30 mm and at the `inlet` (Rankine-Hugoniot, gamma = 1.3995):
#   p2/p1 = 1.5697, T2/T1 = 1.1404, u2 = 116.07 m/s, shock speed 424.4 m/s
mesh = "mesh.msh"
scale = 1

pressure = 101325
temperature = 300
composition = dict(O2=0.21, N2=0.79)
species = ["HE", "N2", "O2", "O", "N", "NO"]       # helium only inside the bubble

solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

regions = [
    dict(shape="box", min=(-1, -1, -1), max=(0.03, 1, 1), p=159050, T=342.1, U=(116.07, 0, 0)),
    dict(shape="sphere", center=(0.08, 0, 0), radius=0.02, p=101325, T=300, composition=dict(HE=1)),
]
boundaries = dict(
    inlet=dict(type="inlet", U=(116.07, 0, 0), p=159050, T=342.1),
    outlet="outlet",
    walls="slip",
    # `symAxis` is not listed: the name starts with "sym" -> symmetry plane
)

initial_dt = 1e-8
n_procs = 4
end_time = 4e-4
write_every = 2e-5
