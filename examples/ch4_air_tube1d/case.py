# Methane-air detonation tube: stoichiometric CH4 + 2 (O2 + 3.76 N2) at 1 atm / 300 K, 0.4 m long, 400 cells of 1 mm.
# Hot driver (90 atm / 2000 K) in the first 20 mm.  32-species C/H/O sub-mechanism (186 reactions) of GRI-Mech 3.0, no NOx.
mesh = "mesh.msh"
scale = 1
mechanism = "GRI30"                       # GRI-Mech 3.0 (53 species, 325 reactions), built in; a sub-mechanism is used

pressure = 101325
temperature = 300
phi = 1.0                                  # equivalence ratio of ...
fuel = dict(CH4=1)                         # ... this fuel in ...
oxidizer = dict(O2=1, N2=3.76)                  # ... this oxidizer
species = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "C", "CH", "CH2", "CH2S", "CH3", "CH4", "CO", "CO2",
           "HCO", "CH2O", "CH2OH", "CH3O", "CH3OH", "C2H", "C2H2", "C2H3", "C2H4", "C2H5", "C2H6", "HCCO", "CH2CO",
           "HCCOH", "N2", "AR"]

solver_type = "NS_Sutherland"
flux_scheme = "Kurganov"

regions = [dict(shape="box", min=(-1, -1, -1), max=(0.02, 1, 1), p=9119250, T=2000)]      # hot driver: the first 20 cells
boundaries = dict(inlet="wall", outlet="outlet", walls="slip")

end_time = 1.8e-4
write_every = 6e-6
