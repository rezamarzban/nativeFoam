# Helium-driven argon shock tube: non-reacting, inviscid (Euler), HLLC.
# Left half: helium at 10 bar, right half: argon at 1 bar, both 300 K.  Both gases are monatomic
# (gamma = 5/3), so the exact Riemann solution of a single ideal gas applies (see README.md).
mesh = "mesh.msh"
scale = 1                                  # tube is 1 m long, 500 cells

pressure = 1e5                             # Pa  (right state, argon)
temperature = 300                          # K
composition = dict(AR=1)                   # mole fractions of the gas outside the regions

# nativeFoam needs a sub-mechanism with at least one reaction, and the noble gases have none of their own:
# the five air species stay in the files as bystanders (all zero here); chemistry is switched off below
species = ["AR", "HE", "N2", "O2", "O", "N", "NO"]
inert = "AR"

solver_type = "Euler"
flux_scheme = "HLLC"
chemistry = "off"

# driver: helium, 10 bar (the region overrides p, T and the composition of the cells it covers)
regions = [dict(shape="box", min=(-1, -1, -1), max=(0.5, 1, 1), p=1e6, T=300, composition=dict(HE=1))]
boundaries = dict(inlet="slip", outlet="slip", walls="slip")      # frontAndBack -> empty automatically

initial_dt = 1e-8
end_time = 4e-4
write_every = 5e-5
