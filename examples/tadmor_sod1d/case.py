# The Sod-type air shock tube of examples/shocktube_air with ONE change: flux_scheme = "Tadmor".
# Same states, mesh and times, so the two runs can be compared with tools/shocktube_check.py.
# Left half 1e5 Pa / 348.4 K (rho = 1 kg/m3), right half 1e4 Pa / 278.7 K (rho = 0.125 kg/m3).
mesh = "mesh.msh"
scale = 1                                  # tube is 1 m long, 500 cells

pressure = 1e4                             # Pa  (right state; the region below sets the left state)
temperature = 278.7                        # K
composition = dict(O2=0.21, N2=0.79)       # mole fractions of air
species = ["N2", "O2", "O", "N", "NO"]     # 5-species air subset, reactions switched off below

solver_type = "Euler"
flux_scheme = "Tadmor"                     # the only change with respect to shocktube_air (HLLC)
chemistry = "off"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.5, 1, 1), p=1e5, T=348.4)]
boundaries = dict(inlet="slip", outlet="slip", walls="slip")

initial_dt = 1e-8
end_time = 6e-4
write_every = 1e-4
