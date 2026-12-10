# Syngas-air: fuel = 50 % CO + 50 % H2 (mole fractions), phi = 1, in air at 1 atm / 300 K.  20 mm tube, 600 cells of 33 um.
# Only the 13 species of the CO/H2 chemistry are kept (41 reactions of GRI-Mech 3.0).  Hot driver in the first 0.67 mm.
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 101325
temperature = 300
phi = 1.0
fuel = dict(CO=0.5, H2=0.5)
oxidizer = dict(O2=1, N2=3.76)
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "CO", "CO2", "HCO", "N2", "AR"]

solver_type = "Euler"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.000666667, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 9e-6
write_every = 3e-7
