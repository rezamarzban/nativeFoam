# Mach 2 flow in air over a forward-facing step (Woodward-Colella type problem), non-reacting, Euler.
# Channel 300 x 100 mm, step 20 mm high from x = 60 mm; 2.5 mm cells (120 x 40 minus the step).
# Shows an `inlet` with a prescribed velocity and a `pressureOutlet`.
mesh = "mesh.msh"
scale = 1

pressure = 101325                          # free stream, also the initial state everywhere
temperature = 300
composition = dict(O2=0.21, N2=0.79)
velocity = (695, 0, 0)                     # about Mach 2 (see README.md: calc mixture)

species = ["N2", "O2", "O", "N", "NO"]
solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

boundaries = dict(
    inlet=dict(type="inlet", U=(695, 0, 0), p=101325, T=300),
    outlet=dict(type="pressureOutlet", p=101325),      # for a fully supersonic exit try "outlet" (zeroGradient)
    walls="slip",
)

initial_dt = 1e-8
end_time = 6e-4
write_every = 3e-5
n_procs = 4
