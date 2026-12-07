# Sonic helium jet into air (planar, half domain with a symmetry axis), non-reacting, Euler.
# Domain 60 x 30 mm, 120 x 60 cells of 0.5 mm.  Nozzle exit: left side, y < 2.5 mm (5 cells), the rest of that side
# is the nozzle wall.  The `inlet` boundary carries its OWN gas (helium), the domain is filled with air.
mesh = "mesh.msh"
scale = 1

pressure = 101325                          # ambient air at rest
temperature = 300
composition = dict(O2=0.21, N2=0.79)
# helium is only needed by the inlet; chemistry is off, the species list has no active reaction
species = ["HE", "N2", "O2", "O", "N", "NO"]

solver_type = "Euler"
flux_scheme = "AUSMPlus"
chemistry = "off"

# sonic exit: c(He, 300 K) = 1019 m/s;  p = 3 bar static, 3 bar / 1.013 bar = 2.96 (under-expanded)
boundaries = dict(
    inlet=dict(type="inlet", U=(1019, 0, 0), p=3e5, T=300, composition=dict(HE=1)),
    nozzlewall="wall",
    axis="symmetry",
    ambient=dict(type="pressureOutlet", p=101325),
)

initial_dt = 1e-9
n_procs = 4
end_time = 1e-4
write_every = 5e-6
